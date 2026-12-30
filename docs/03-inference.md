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

## `--use_potentials`: on by default

`use_potentials=True`. It costs 1.6x and it is worth it on a real library.

Measured on 500 library compounds, byte-identical components, same target and MSA,
all on L40S GPUs, the flag the only variable:

| | potentials off | potentials on |
|---|---|---|
| **bonded (<=2.2 A)** | **460/500 (92%)** | **500/500 (100%)** |
| seconds per ligand | 21.4 | 34.2 (**1.6x**) |
| SG-CB p95 | 2.383 A | 1.974 A |
| SG-CB max | **17.797 A** | 1.991 A |
| binding probability, median | 0.270 | 0.271 |

All 40 failures were rescued by the flag and none regressed. They were not all
near-misses either:

```
marginal    2.2-2.5 A    24      recoverable by loosening the cutoff
near-miss   2.5-3.5 A    12      not recoverable
displaced   3.5-6 A       3      not recoverable
elsewhere   >6 A          1      17.8 A -- not in the site at all
```

The flag does **not** improve scoring. For ligands that bonded either way, binding
probability agrees at Spearman rho 0.967 and affinity at 0.970. What it buys is a
valid pose to score in the first place.

### Why this contradicts the earlier reading

An earlier measurement on 20 COValid ITK ligands found 20/20 bonded either way and
concluded the flag was not worth +22%. That was true of those 20 and wrong as a
general claim: a curated benchmark set contains no hard cases, and a library does.
The cost is also higher than +22% once measured over 500 rather than 20.

Deleting the constraint entirely gives 4.394 A, which is what a genuinely unbonded
pose looks like -- the constraint is still what forms the bond. The flag adds
`ConnectionsPotential`, a 2.0 A flat-bottom ceiling on it, plus general
pose-plausibility potentials, and that is what rescues the hard cases.

Set `use_potentials=False` to turn it off. At 92%, a 168k screen silently discards
~13,500 compounds, and you cannot tell afterwards which of them were real.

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
