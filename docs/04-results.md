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

Added by analysis: `sg_cb_dist`, `bond_ok`, `bond_atoms`, `max_bond_dist`.

**`bond_ok` is the gate.** An affinity value for a ligand that did not bond is
meaningless — the model scored a pose that is merely nearby. Filter on it always.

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
