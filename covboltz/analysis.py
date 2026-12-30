"""Step 4: measure the covalent bond, after the screen.

Deliberately separate from inference. Measuring costs 4.4 ms against ~25 s of GPU
time, so this is not about speed -- it is about being able to change the cutoff, or
fix a bug here, without re-predicting anything. Inference stores structures;
analysis decides what counts as bonded.

Reads cifs straight out of each batch's structures.zip. gemmi parses the extracted
text, so nothing is unpacked to disk.
"""

import csv
import io
import zipfile
from pathlib import Path

#: An ideal C-S single bond is ~1.81 A. The window allows for prediction error
#: without admitting a ligand that is merely nearby (too long) or a structure
#: where the two atoms have been driven through each other (too short).
#:
#: The floor is not hypothetical. On a 1072-residue target with --use_potentials,
#: 67% of predictions came back under 1.5 A and one at 0.766 A -- shorter than a
#: C-H bond. ConnectionsPotential penalises the bond being too long and has no
#: term stopping it being too short, so a hard pose gets crushed rather than
#: solved. With only a ceiling every one of those counted as bonded.
DEFAULT_MIN_DIST = 1.5
DEFAULT_MAX_DIST = 2.2

ANALYSIS_FIELDS = ["sg_cb_dist", "bond_ok", "bond_status", "bond_atoms",
                   "min_bond_dist", "max_bond_dist"]


def classify(distance, min_dist=DEFAULT_MIN_DIST, max_dist=DEFAULT_MAX_DIST):
    """Where a measured distance falls relative to the accepted window.

    Returns one of "ok", "too_short", "too_long", or "" when nothing was measured.
    Only "ok" sets bond_ok.
    """
    if distance is None:
        return ""
    if distance < min_dist:
        return "too_short"
    if distance > max_dist:
        return "too_long"
    return "ok"


def measure_bond(cif_text, cys_resnum, prot_chain="A", lig_chain="B",
                 prot_atom="SG", lig_atom="CB"):
    """Distance in A between the cysteine SG and the ligand's warhead carbon.

    Returns None if either atom is absent, which means the structure is not what we
    think it is -- a different construct, or a component whose warhead carbon was
    not named CB.
    """
    import gemmi

    # gemmi has no read_structure_from_string; parse the cif text then build.
    structure = gemmi.make_structure_from_block(gemmi.cif.read_string(cif_text).sole_block())
    structure.setup_entities()
    model = structure[0]

    def find(chain_name, residue_match, atom_name):
        chain = model.find_chain(chain_name)
        if chain is None:
            return None
        for residue in chain:
            if residue_match(residue):
                for atom in residue:
                    if atom.name == atom_name:
                        return atom
        return None

    sg = find(prot_chain, lambda r: r.seqid.num == cys_resnum, prot_atom)
    cb = find(lig_chain, lambda r: True, lig_atom)
    if sg is None or cb is None:
        return None
    return sg.pos.dist(cb.pos)


def analyse_batch(batch_dir, cys_resnum, max_dist=DEFAULT_MAX_DIST,
                  min_dist=DEFAULT_MIN_DIST, prot_chain="A", lig_chain="B"):
    """Measure every structure in one batch and add the columns to its results.csv.

    Idempotent: re-running with a different cutoff just rewrites the columns.
    """
    batch_dir = Path(batch_dir)
    results_csv = batch_dir / "results.csv"
    archive_path = batch_dir / "structures.zip"
    if not results_csv.exists():
        raise FileNotFoundError(f"{results_csv} does not exist; was this batch predicted?")

    rows = list(csv.DictReader(results_csv.open()))
    bond_atoms = f"{prot_chain}:{cys_resnum}:SG-{lig_chain}:1:CB"

    with zipfile.ZipFile(archive_path) as archive:
        members = set(archive.namelist())
        for row in rows:
            name = f"{row['ligand_id']}.cif"
            distance = None
            if name in members:
                distance = measure_bond(
                    archive.read(name).decode(), cys_resnum, prot_chain, lig_chain
                )
            status = classify(distance, min_dist, max_dist)
            row["sg_cb_dist"] = "" if distance is None else round(distance, 3)
            row["bond_ok"] = "" if status == "" else int(status == "ok")
            row["bond_status"] = status
            row["bond_atoms"] = bond_atoms
            row["min_bond_dist"] = min_dist
            row["max_bond_dist"] = max_dist

    fieldnames = list(rows[0]) if rows else []
    with results_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def analyse_run(cys_resnum, run_dir=".", batches_dir="batches",
                max_dist=DEFAULT_MAX_DIST, min_dist=DEFAULT_MIN_DIST,
                quiet=False, **kwargs):
    """Analyse every batch in a run. Returns (batches done, ligands measured)."""
    batches = sorted(p for p in (Path(run_dir) / batches_dir).glob("*")
                     if (p / "results.csv").exists())
    measured = short = long_ = 0
    for batch in batches:
        rows = analyse_batch(batch, cys_resnum, max_dist, min_dist, **kwargs)
        measured += sum(1 for r in rows if r.get("bond_status") != "")
        counts = {s: sum(1 for r in rows if r.get("bond_status") == s)
                  for s in ("ok", "too_short", "too_long")}
        short += counts["too_short"]
        long_ += counts["too_long"]
        if not quiet:
            extra = ", ".join(f"{counts[s]} {s}" for s in ("too_short", "too_long")
                              if counts[s])
            print(f"  {batch.name}: {counts['ok']}/{len(rows)} bonded"
                  + (f"  ({extra})" if extra else ""))
    if not quiet:
        print(f"analysed {len(batches)} batch(es), {measured} structure(s) measured"
              f"  [window {min_dist}-{max_dist} A]")
        if short:
            print(f"  WARNING: {short} structure(s) under {min_dist} A -- the two "
                  f"atoms are too close to be a bond, not a near miss.")
            print(f"           A C-S bond is ~1.81 A; a C-H bond is 1.09 A.")
            print(f"           Suspect the pose, not the cutoff. If most of a run "
                  f"looks like this, check it against a potentials-off control.")
    return len(batches), measured
