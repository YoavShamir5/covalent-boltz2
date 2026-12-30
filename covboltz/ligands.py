"""Step 2: SMILES -> covalent CCD component that Boltz can use.

Boltz bond constraints are supported for `ccd:` ligands, not `smiles:` ligands, so
each compound is written as a custom CCD component: a pickled RDKit Mol in
<components>/<ID>.pkl, referenced from the yaml as `ccd: <ID>`.

Boltz requires every heavy atom of that Mol to carry a `name` property (<= 4 chars)
and the Mol to have a conformer. Both are enforced here, and a round-trip check runs
before the pickle is accepted -- a component that loads but lacks names fails much
later, inside a GPU job, with a bare KeyError: 'name'.

Input is a list of SMILES; see prepare_many(). Two input encodings are supported,
differing only in how the attachment point is established -- see _site().
"""

import csv
import pickle
from dataclasses import dataclass, asdict
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from . import dockovalent
from .warheads import CALPHA_NAME, CBETA_NAME, LigandError, find_site, make_adduct

# RDKit drops atom properties when pickling unless this is set, and Boltz reads the
# per-atom "name" out of the pickle. Without it the component loads but prediction
# dies with KeyError: 'name'.
Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

RDLogger.DisableLog("rdApp.*")  # RDKit warns copiously on real-world SMILES


@dataclass
class Component:
    """One prepared ligand."""

    id: str
    smiles: str
    warhead: str
    site_kind: str          # terminal | b_methyl | b_aminomethyl
    adduct_smiles: str
    heavy_atoms: int
    energy: float           # kcal/mol of the kept conformer
    force_field: str
    # Stereocentres the input SMILES left unspecified; see count_unassigned_stereo.
    unassigned_stereocentres: int = 0
    status: str = "built"   # built | cached | failed
    reason: str = ""        # failure code when status == failed
    message: str = ""


def count_unassigned_stereo(mol):
    """How many stereocentres the input left unspecified.

    ETKDG has to pick a configuration for these, so the screen silently scores ONE
    diastereomer of what is really a mixture. The choice is reproducible under a
    fixed seed but it is arbitrary, and it is not recoverable from the stored
    component, so it is recorded here: a hit resting on an unspecified centre can
    then be found and re-run with the stereochemistry spelled out.

    Counted on the molecule as given, before embedding -- afterwards the conformer
    exists and the question no longer has an answer.
    """
    centres = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    return sum(1 for _, tag in centres if tag == "?")


def _name_atoms(mol, fixed):
    """Give every heavy atom a unique name of at most 4 characters.

    `fixed` maps atom index -> literal name, used for CB and CA. Everything else is
    element symbol + a per-element counter, which cannot collide with CA/CB because
    those suffixes are always digits.
    """
    counts, names = {}, {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        idx = atom.GetIdx()
        if idx in fixed:
            name = fixed[idx]
        else:
            symbol = atom.GetSymbol().upper()
            counts[symbol] = counts.get(symbol, 0) + 1
            name = f"{symbol}{counts[symbol]}"
        if len(name) > 4:
            raise LigandError("name_too_long", f"atom name {name!r} exceeds 4 characters")
        atom.SetProp("name", name)
        names[idx] = name
    if len(set(names.values())) != len(names):
        raise LigandError("name_collision", "atom names are not unique")
    return names


def _site(smiles, warhead, encoding):
    """One input SMILES -> (adduct, cbeta, calpha, site kind).

    This is the only place the two encodings differ:

      "smiles"      a plain acrylamide. The attachment point is UNKNOWN, so it is
                    found by SMARTS and the Cbeta=Calpha double bond is reduced.
      "dockovalent" the adduct already, with [SiH3] where the cysteine sulfur goes.
                    The attachment point is GIVEN by the placeholder, so it is read
                    off and only the placeholder is removed.

    Everything after this point -- embedding, naming, pickling -- is shared.
    """
    if encoding == "dockovalent":
        return dockovalent.strip_silyl(smiles, warhead)
    if encoding != "smiles":
        raise LigandError(
            "unknown_encoding",
            f"encoding {encoding!r} is not supported; use 'smiles' or 'dockovalent'",
        )
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise LigandError("bad_smiles", f"could not parse SMILES {smiles!r}")
    cbeta, calpha, kind = find_site(mol, warhead)
    return make_adduct(mol, cbeta, calpha), cbeta, calpha, kind


def _embed(mol, num_confs, seed, max_iters):
    """Embed conformers with ETKDGv3 and keep the lowest-energy MMFF94s minimum."""
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    conf_ids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=num_confs, params=params))
    if not conf_ids:
        raise LigandError("embed_failed", "ETKDGv3 produced no conformers")

    if AllChem.MMFFHasAllMoleculeParams(mol_h):
        results = AllChem.MMFFOptimizeMoleculeConfs(
            mol_h, mmffVariant="MMFF94s", maxIters=max_iters
        )
        field = "MMFF94s"
    else:
        results = AllChem.UFFOptimizeMoleculeConfs(mol_h, maxIters=max_iters)
        field = "UFF"

    # results[i] is (not_converged, energy); prefer converged conformers.
    scored = [(e, cid) for cid, (nc, e) in zip(conf_ids, results) if nc == 0]
    if not scored:
        scored = [(e, cid) for cid, (_, e) in zip(conf_ids, results)]
    energy, best = min(scored)

    keep = Chem.Conformer(mol_h.GetConformer(best))
    mol_h.RemoveAllConformers()
    mol_h.AddConformer(keep, assignId=True)
    return mol_h, energy, field


def prepare_one(
    smiles,
    ligand_id,
    out_dir,
    warhead="acrylamide",
    encoding="smiles",
    num_confs=20,
    seed=42,
    max_iters=2000,
    overwrite=False,
):
    """Build one component and write <out_dir>/<ligand_id>.pkl. Returns a Component.

    Raises LigandError; callers that process many compounds should use prepare_many,
    which records the failure and carries on.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{ligand_id}.pkl"

    if path.exists() and not overwrite:
        mol = Chem.RemoveHs(pickle.loads(path.read_bytes()))
        return Component(
            id=ligand_id, smiles=smiles, warhead=warhead, site_kind="",
            adduct_smiles=Chem.MolToSmiles(mol), heavy_atoms=mol.GetNumAtoms(),
            energy=float("nan"), force_field="", status="cached",
            # Embedding does not set chiral tags, so the stored molecule still
            # reports the centres the input left open -- checked on 10/10.
            unassigned_stereocentres=count_unassigned_stereo(mol),
        )

    adduct, cbeta, calpha, kind = _site(smiles, warhead, encoding)
    unassigned = count_unassigned_stereo(adduct)
    mol_h, energy, field = _embed(adduct, num_confs, seed, max_iters)

    # Strip the hydrogens before storing. Boltz builds
    #     {atom.GetProp("name"): atom for atom in mol.GetAtoms()}
    # over EVERY atom (featurizerv2.py:1191), so an unnamed hydrogen raises a bare
    # KeyError: 'name' inside a GPU job. Naming only heavy atoms and keeping the
    # hydrogens is therefore not an option -- and Boltz discards hydrogens anyway.
    # AddHs appends hydrogens after the heavy atoms, so cbeta/calpha indices survive.
    final = Chem.RemoveHs(mol_h)
    _name_atoms(final, {cbeta: CBETA_NAME, calpha: CALPHA_NAME})

    blob = pickle.dumps(final)
    check = pickle.loads(blob)
    missing = [a.GetIdx() for a in check.GetAtoms() if not a.HasProp("name")]
    if missing:
        raise LigandError(
            "names_lost",
            f"{len(missing)} atom(s) have no name after pickling; Boltz would fail "
            "with KeyError: 'name'. Every atom must be named, hydrogens included -- "
            "which is why they are stripped.",
        )
    if check.GetNumConformers() == 0:
        raise LigandError("no_conformer", "component has no conformer after pickling")
    path.write_bytes(blob)

    return Component(
        id=ligand_id, smiles=smiles, warhead=warhead, site_kind=kind,
        adduct_smiles=Chem.MolToSmiles(final), heavy_atoms=final.GetNumAtoms(),
        energy=float(energy), force_field=field, status="built",
        unassigned_stereocentres=unassigned,
    )


def prepare_many(smiles_list, out_dir, ids=None, warhead="acrylamide",
                 manifest=None, **kwargs):
    """Build components for a list of SMILES. Never raises for a bad compound.

    `ids` defaults to lig_00001, lig_00002, ... Pass your own to keep the ids stable
    across runs, which matters because the id is how every later step refers to the
    compound.

    `encoding` is passed through to prepare_one: "smiles" for plain acrylamides,
    "dockovalent" for a [SiH3]-encoded library.

    Returns the list of Components, failures included (status == "failed"). If
    `manifest` is given, writes them there as CSV.
    """
    ids = ids or [f"lig_{i:05d}" for i in range(1, len(smiles_list) + 1)]
    if len(ids) != len(smiles_list):
        raise ValueError(f"{len(ids)} ids for {len(smiles_list)} SMILES")

    out = []
    for ligand_id, smiles in zip(ids, smiles_list):
        try:
            out.append(prepare_one(smiles, ligand_id, out_dir, warhead=warhead, **kwargs))
        except LigandError as exc:
            out.append(Component(
                id=ligand_id, smiles=smiles, warhead=warhead, site_kind="",
                adduct_smiles="", heavy_atoms=0, energy=float("nan"), force_field="",
                status="failed", reason=exc.reason, message=exc.message,
            ))

    if manifest:
        write_manifest(out, manifest)
    return out


def export_components(components_dir, out, ids=None, fmt="sdf"):
    """Write prepared components to something a viewer can open. Returns the path.

    A component is a pickled RDKit Mol, which PyMOL cannot read, so inspecting a
    prepared library means converting it first. Two formats, because neither one
    carries everything:

      sdf  one file holding every molecule, bond orders intact. Best for looking
           at the library. Atom names are NOT part of the format, so CB and CA are
           recorded as the `cbeta_idx`/`calpha_idx` data fields instead (0-based,
           in file order).
      pdb  one file per ligand. PDB keeps the atom NAMES, so `select name CB` works
           directly in PyMOL -- at the cost of bond orders, which PDB does not store.

    `ids` defaults to every component in the directory.
    """
    components_dir, out = Path(components_dir), Path(out)
    ids = ids if ids is not None else sorted(p.stem for p in components_dir.glob("*.pkl"))
    mols = []
    for ligand_id in ids:
        path = components_dir / f"{ligand_id}.pkl"
        if not path.exists():
            raise FileNotFoundError(f"no component for {ligand_id!r} at {path}")
        mol = pickle.loads(path.read_bytes())
        mol.SetProp("_Name", ligand_id)
        named = {a.GetProp("name"): a.GetIdx() for a in mol.GetAtoms() if a.HasProp("name")}
        mol.SetProp("cbeta_idx", str(named.get(CBETA_NAME, -1)))
        mol.SetProp("calpha_idx", str(named.get(CALPHA_NAME, -1)))
        mols.append(mol)

    if fmt == "sdf":
        out.parent.mkdir(parents=True, exist_ok=True)
        writer = Chem.SDWriter(str(out))
        for mol in mols:
            writer.write(mol)
        writer.close()
        return out

    if fmt != "pdb":
        raise ValueError(f"format {fmt!r} is not supported; use 'sdf' or 'pdb'")

    out.mkdir(parents=True, exist_ok=True)
    for mol in mols:
        mol = Chem.Mol(mol)
        for atom in mol.GetAtoms():
            info = Chem.AtomPDBResidueInfo()
            # PDB puts the atom name in columns 13-16; a leading space is what keeps
            # a one-letter element in column 14, where viewers expect it.
            info.SetName(f" {atom.GetProp('name'):<3}")
            info.SetResidueName("LIG")
            info.SetResidueNumber(1)
            info.SetChainId("B")
            info.SetIsHeteroAtom(True)
            atom.SetMonomerInfo(info)
        (out / f"{mol.GetProp('_Name')}.pdb").write_text(Chem.MolToPDBBlock(mol))
    return out


def write_manifest(components, path):
    """Write components to CSV. This is the link from a ligand id back to a molecule."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(asdict(components[0])))
        writer.writeheader()
        writer.writerows(asdict(c) for c in components)
    return path


def read_manifest(path):
    """Read a manifest CSV back into Components."""
    with Path(path).open() as fh:
        rows = list(csv.DictReader(fh))
    out = []
    for r in rows:
        r["heavy_atoms"] = int(r["heavy_atoms"] or 0)
        r["unassigned_stereocentres"] = int(r.get("unassigned_stereocentres") or 0)
        r["energy"] = float(r["energy"]) if r["energy"] not in ("", "nan") else float("nan")
        out.append(Component(**r))
    return out
