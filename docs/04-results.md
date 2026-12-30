# 4. Results

## Layout

```
batches/b000000/structures.zip    predicted poses, deflate-compressed
batches/b000000/results.csv       one row per ligand -- the durable record
results.db                        SQLite index, rebuildable from the CSVs
```

Two files per 100 ligands rather than six per ligand: ~20,000 files per million
instead of six million. Each task writes its own `results.csv`, so there is no
shared file and no locking.

Zip, not tar.gz: the same size to within 0.1%, but 44× faster to pull one member
(0.6 ms vs 26 ms), because a zip has a central directory. That is what makes
`results.structure(id)` instant at any scale.

## Columns

Written by inference: `ligand_id`, `target`, `batch_id`, `seconds`, `status`, the
six affinity fields, and the confidence fields (`confidence_score`, `ptm`, `iptm`,
`ligand_iptm`, `protein_iptm`, `complex_plddt`, `complex_iplddt`, `complex_pde`,
`complex_ipde`).

Added by analysis: `sg_cb_dist`, `bond_ok`, `bond_status`, `bond_atoms`,
`min_bond_dist`, `max_bond_dist`.

**`bond_ok` is the gate.** An affinity value for a ligand that did not bond is
meaningless — the model scored a pose that is merely nearby. Filter on it always.

### The bond window has two ends

`bond_ok` requires `min_bond_dist <= sg_cb_dist <= max_bond_dist`, by default
**1.5–2.2 Å**. An ideal C–S single bond is ~1.81 Å. `bond_status` says which way a
rejection went:

| `bond_status` | meaning |
|---|---|
| `ok` | inside the window; the only value that sets `bond_ok` |
| `too_long` | the ligand is near the cysteine but not attached |
| `too_short` | the two atoms are inside each other — a clash, not a bond |
| *(empty)* | nothing measured: SG or CB absent from the structure |

The floor is not a formality. On a 1,072-residue PI3Kα target with
`--use_potentials`, **67% of predictions came back under 1.5 Å, one at 0.766 Å** —
shorter than a C–H bond (1.09 Å). Boltz's `ConnectionsPotential` penalises the bond
being *too long* and has no term stopping it being too short, so on a pose it
cannot solve it crushes the two atoms together instead. With only a ceiling, every
one of those scored as a perfect bond and the affinities on top of them looked
ordinary.

A `too_short` result means **suspect the pose, not the cutoff**. Raising the floor
hides it; it does not fix it. If a large fraction of a run is `too_short`, compare
against a potentials-off control on the same ligands before trusting any score from
that run — on a 266-residue target the same settings gave only 1% under 1.5 Å, so
this is target-dependent, not a property of the flag.

Both ends are re-runnable without predicting again:

```bash
covboltz analyse --min-dist 1.6 --max-dist 2.1
```

## Reading results back

```python
cb.results.get("lig_004217")                 # one row, as a dict
cb.results.structure("lig_004217")           # gemmi Structure, straight from the zip
cb.results.extract("lig_004217", "pose.cif") # write it out for PyMOL
cb.results.hits(max_affinity=-2.0)           # bonded, strongest first
cb.results.query("bond_ok = '1' AND CAST(affinity_pred_value AS REAL) < -2")
cb.results.summary()
```

SQLite stores everything as text, so cast when comparing numbers — `hits()` does it
for you.

## What is not kept

Boltz writes four `.npz` files per ligand. All are dropped:

| | size | why |
|---|---|---|
| `pae`, `pde` | 623 KB | per-residue error matrices; the scalars are already columns |
| `pre_affinity` | 58 KB | the pose in Boltz's internal format, redundant with the cif |
| `plddt` | 1.2 KB | per-atom confidence — also in the cif's B-factor column |

That takes a ligand from 871 KB to 52 KB: **50 GB per million** instead of 830 GB.
If you need a PAE matrix for a hit, re-running that one ligand costs ~25 s.

## Which affinity score to rank on

Boltz reports two, and they are not interchangeable.

| | `affinity_probability_binary` | `affinity_pred_value` |
|---|---|---|
| what it is | probability the ligand is a binder, 0–1 | `log10(IC50)`, IC50 in **µM** |
| direction | higher is better | **lower** is stronger |
| scale | — | −3 strong, 0 moderate, +2 weak |
| docs say use it for | "detect binders from decoys ... hit-discovery" | "only ... comparing different **active** molecules, not inactives" |

A library screen is hit discovery, so the documented choice is the **probability**.
`hits()` defaults to it.

One caveat, recorded because it cuts the other way. On the only labelled set here —
COValid ITK, 10 actives and 10 decoys — the *value* head discriminated better:

```
AUC                            probability 0.910   value 0.980
decoys admitted by the cutoff  prob >= 0.5 : 4     value <= -1.5 : 0
actives kept                   9/10                9/10
```

Twenty compounds is far too few to overturn the model authors' guidance, so both are
exposed and neither is hidden:

```python
results.hits(rank="probability")                                   # the default
results.hits(rank="value", min_probability=None, max_affinity=-1.5)
```

Decide with your own actives once you have them. Neither threshold comes from the
docs, which give none; 0.5 is the natural probability default and −1.5 is where the
ITK actives sat.

### Ligand size

The affinity module takes ligands up to 128 atoms and the docs do not recommend going
"significantly larger than 56". Worth checking a new library against: the AiFChem VAST
set runs 18–41 heavy atoms, median 27, so it is comfortably inside.
