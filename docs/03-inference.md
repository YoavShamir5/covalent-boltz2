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

`use_potentials=False`. It costs 1.6x, and on the target this pipeline was built
for it buys almost nothing. Turn it on for the one failure mode it does fix.

### What it is

The bond is formed by the `bond` constraint, not by the flag. Deleting the
constraint entirely gives SG-CB 4.394 A, which is what a genuinely unbonded pose
looks like. The flag adds `ConnectionsPotential` on top, plus general
pose-plausibility potentials, and steers the diffusion during sampling.

`ConnectionsPotential` is a **2.0 A flat-bottom ceiling**. There is no lower
bound anywhere in the pipeline. That one fact predicts everything below: the
flag can pull a ligand in, and can never push one out.

### PI3Ka, 500 library compounds at cys99

Same ligands, same MSA, same target, L40S throughout, the flag the only variable:

| | potentials off | potentials on |
|---|---|---|
| bonded | 433 | 438 |
| **too_short (<1.5 A)** | **62** | **62** |
| too_long (>2.2 A) | 5 | 0 |
| median SG-CB | 1.751 A | 1.767 A |
| max SG-CB | 6.26 A | 1.97 A |
| **seconds per ligand** | **19.9** | **32.8 (1.6x)** |

38 ligands were rescued by turning it off and 43 were broken: a wash. Scores
agree at Spearman 0.924 on binding probability and 0.942 on affinity value.

The `too_short` column is the point. Short bonds -- atoms driven through each
other -- are the dominant failure on this target, and the flag does not move
them by a single compound. A ceiling cannot. Repeated at cys95 on 200 paired
ligands: 104/200 short either way, median 1.491 vs 1.486, 35 rescued and 35
broken.

So on PI3Ka the flag costs 65% more GPU time to fix 5 compounds in 500 while
leaving 62 untouched.

### When it IS worth it

On ITK, an easier target, 500 compounds went **460/500 bonded to 500/500** --
all 40 failures rescued, none regressed. Those were not all near-misses: 12 were
2.5-3.5 A, 3 were 3.5-6 A, and one sat 17.8 A away, not in the site at all.

The two results do not contradict each other. ITK's failures were `too_long`,
which is exactly what a ceiling fixes. PI3Ka's are `too_short`, which nothing in
Boltz constrains.

**Rule of thumb:** run the analyse step first. If it reports many `too_long` or
unbonded ligands, turn potentials on and the 1.6x is well spent. If the failures
are `too_short`, the flag will not help and you are paying for nothing -- the
problem is in the pose or the adduct.

Neither setting improves scoring. For ligands that bond either way, the scores
agree at rho 0.92-0.97 on both targets. What the flag buys is a valid pose to
score at all.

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
