# 2. Ligand preparation

Input is a list of SMILES and a warhead name. Output is one pickled RDKit molecule
per compound in `components/`, plus a manifest linking each ligand id back to its
SMILES.

```python
cb.ligands.prepare_many(smiles_list, "components", ids=my_ids,
                        warhead="acrylamide", manifest="ligands.csv")
```

~4 s per ligand, embarrassingly parallel; `bin/02_ligands.sh` is a CPU array.

## What happens to a molecule

1. **Find the warhead.** Substructure search for an allowed acrylamide. Exactly one
   match is required: no match or several is a recorded failure, never a guess.
2. **Make the adduct.** The Cβ=Cα double bond becomes a single bond.
3. **Embed.** ETKDGv3 conformers (20 by default), minimised with MMFF94s, lowest
   energy kept.
4. **Strip hydrogens.** Required — see below.
5. **Name every atom.** Cβ → `CB`, Cα → `CA`, everything else element + counter.
6. **Pickle, then verify** by reading it back.

## Three things that will bite

**Hydrogens must be removed.** Boltz builds `{atom.GetProp("name"): atom for atom in
mol.GetAtoms()}` over *every* atom (`featurizerv2.py:1191`). An unnamed hydrogen
raises a bare `KeyError: 'name'` inside a GPU job. Boltz discards hydrogens anyway.

**CCD codes are capped at five characters.** Boltz stores residue names in a numpy
`<U5` field (`data/types.py`). A longer code is silently truncated and then not
found — reported as `CCD component XXXXX not found!` followed by a `RecursionError`,
because the dataset retries item 0 on any failure. Your ligand ids can be any
length: the inference step assigns short batch-local codes (`L0000`…) and maps back.

**RDKit drops atom properties when pickling** unless
`Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)` is set.
`ligands.py` sets it at import. Without it the component loads fine and prediction
fails later with the same `KeyError: 'name'`.

## Which acrylamides count

A permissive pattern finds anything acrylamide-like. A narrower set decides what is
an actual attachment point, from COValid figure S1: Cβ unsubstituted, or carrying a
methyl, or carrying a CH₂ bonded to a tertiary amine.

That narrowness is what resolves compounds with two Michael acceptors — 12 of the
3,420 ITK decoys match twice, and in every one exactly one site is in the allowed
set. The benchmark's own definition picks the site, not a tiebreak of ours.

Failures are recorded, not raised: `no_warhead`, `warhead_not_allowed`,
`multi_warhead`, `bad_smiles`, `embed_failed`. They stay in the manifest with
`status=failed` so you can count and inspect them.

## Adding a warhead

Add one entry to `WARHEADS` in `warheads.py`:

```python
"chloroacetamide": {
    "sites": (("terminal", "<SMARTS>", <Cbeta index>, <Calpha index>),),
    "any": "<permissive SMARTS>",
    "description": "...",
},
```

The two indices say which atoms of the match are the attacked carbon and its
neighbour. Nothing else changes — `make_adduct` reduces whatever bond joins them,
and the rest of the pipeline is warhead-agnostic.

## DOCKovalent libraries (`ENCODING=dockovalent`)

A dockovalent library ships the **product** — the adduct already formed — with a
`[SiH3]` group standing in for the cysteine sulfur:

```
R2N-C(=O)-CH2-CH2-[SiH3]      encodes      R2N-C(=O)-CH2-CH2-S-Cys
```

Drop the placeholder and what remains is exactly the adduct this pipeline stores,
with the carbon that carried it as `CB`.

So the two encodings differ in one thing only — how the attachment point is
established:

| | `smiles` | `dockovalent` |
|---|---|---|
| input | a plain acrylamide | the adduct, `[SiH3]`-marked |
| attachment point | **found** by SMARTS | **given** by the placeholder |
| double bond | reduced by `make_adduct` | never there to begin with |

The attachment point is read off the placeholder rather than re-derived, because
re-deriving it would discard information the input already carries, and would
disagree with it on any molecule holding a second Michael acceptor.

Everything after that point — embedding, atom naming, the pickle — is shared, so a
dockovalent compound and the equivalent acrylamide produce the **identical** stored
component. That was checked on 300 compounds: same molecule, `CB`/`CA` on the same
atoms, 300/300.

Only the acrylamide adduct is accepted (`CB` and `CA` both CH2, then the amide
carbonyl). A chloroacetamide library — one carbon, not two — fails with
`not_acrylamide_adduct` rather than being prepared as the wrong chemistry.

```
LIGAND_INPUT=/path/to/library.csv     # may be absolute; not copied into the run dir
ID_COLUMN=product_id
SMILES_COLUMN=product_smiles
ENCODING=dockovalent
```

Preparation runs at **~0.93 s per compound** on one core (`NUM_CONFS=20`), so it
parallelises linearly: 168k compounds is 43 core-hours, or 13 minutes a task across
200 tasks.

### `unassigned_stereocentres`

The manifest records how many stereocentres the input SMILES left unspecified.
ETKDG has to pick a configuration for those, so the screen scores **one
diastereomer** of what is really a mixture — reproducible under a fixed seed, but
arbitrary, and not recoverable from the stored component afterwards.

It is recorded rather than acted on, so hits that rest on an unspecified centre can
be found and re-run with the stereochemistry spelled out:

```python
import pandas as pd
ligs = pd.read_csv("ligands.csv")
ligs[ligs.unassigned_stereocentres > 0]
```

In the AiFChem VAST library this is **44% of compounds** (0.63 unspecified per
compound, against 0.41 specified), so it is worth checking before trusting a
ranking.
