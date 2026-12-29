# 3. Inference

```python
cb.inference.predict_batch(ligand_ids, target, config, "b000000")
```

One `boltz predict` process handles the whole batch, writing two files:
`structures.zip` and `results.csv`.

## Why batching matters

Measured on ITK (269 residues, ~34-atom ligands):

| | |
|---|---|
| structure prediction | 9 s |
| affinity prediction | 13 s |
| **real GPU work** | **22 s** |
| process start, model load, MSA parse | **~39 s** |
| **one process per ligand** | **61 s** |
| **one process per batch** | **~25 s** |

The fixed cost is 64% of a per-ligand run. Batching pays it once. For a million
ligands that is the difference between ~17,000 and ~7,000 GPU-hours.

The cost of batching is coarser resume: a job killed mid-batch loses that batch. At
100 ligands a batch runs ~40 minutes against a 12 h limit, so this is cheap
insurance.

## Sampling parameters

All exposed on `RunConfig`, at Boltz's own defaults. Every number this pipeline was
validated against used these, so changing them invalidates that comparison.

| | default | effect |
|---|---|---|
| `diffusion_samples` | 1 | structures generated per ligand — and that many cifs |
| `sampling_steps` | 200 | denoising steps for the structure |
| `recycling_steps` | 3 | trunk recycles |
| `diffusion_samples_affinity` | 5 | affinity re-samples of the chosen pose |
| `sampling_steps_affinity` | 200 | affinity runs its own diffusion, not a forward pass |
| `step_scale` | 1.638 | lower is more diverse |
| `seed` | 42 | |

Raising `diffusion_samples` is the knob for better poses: Boltz keeps the
highest-confidence sample as `model_0`. It also multiplies storage, so only
`model_0` is archived.

## `--use_potentials`: off by default

`use_potentials=False`. The bond is formed by the **constraint**, not by the flag.

Measured on the same 20 ligands both ways:

| | potentials off | potentials on |
|---|---|---|
| bonded | 20/20 | 20/20 |
| per ligand | 61 s | 74 s (**+22%**) |
| actives/decoys separation | **+1.523** | +1.222 |

An earlier run saw one decoy fail to bond without the flag (2.647 Å) and bond with
it (1.597 Å) — but that failure did not reproduce, so it was sampling variance
rather than a systematic weakness. Deleting the constraint entirely gives 4.394 Å,
which is what an unbonded pose actually looks like.

The upstream docs agree: `bond` is the only constraint type with no `force:` field,
unlike `pocket`, `contact` and `templates`, each documented as "a potential will be
used to enforce the constraint". Bond is treated as topology, not as an optional
restraint.

Set `use_potentials=True` to turn it on. It adds `ConnectionsPotential`, a 2.0 Å
flat-bottom ceiling on the bond, plus general pose-plausibility potentials. It does
not improve discrimination.

## Affinity

`affinity=True` by default, because a screen needs the number. `affinity=False`
roughly halves the time, useful for checking a construct or a warhead before
committing to a full screen.

It cannot be deferred. Boltz computes affinity inside the same process from the
pose in memory, picking the highest-ipTM sample. There is no supported way to score
affinity from a saved structure.

Two models run on that one pose and are averaged: `affinity_pred_value` is the mean
of `affinity_pred_value1` and `affinity_pred_value2`. Their spread is model
disagreement on a fixed pose — a wide spread means the compound is unresolved, and
it says nothing about whether the pose itself is right.
