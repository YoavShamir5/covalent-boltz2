# covboltz

Covalent docking and binding-affinity prediction with [Boltz-2](https://github.com/jwohlwend/boltz),
on a Slurm cluster. Built for screens of millions of covalent ligands against a
protein, and usable one ligand at a time from a notebook.

A covalent inhibitor reacts with the protein and stays attached. Boltz-2 can model
that, given a `bond` constraint joining a cysteine's sulfur to the ligand's warhead
carbon — but only if the ligand is supplied as a CCD component, not as SMILES. This
package handles that: warhead chemistry, the component, the constraint, the cluster,
and the results.

Currently supports **one protein chain, one ligand, acrylamide warheads**.

## The four steps

Each is independent, resumable, and callable from Python or from Slurm.

| | step | where | per ligand |
|---|---|---|---|
| 1 | **MSA** — sequence → alignment | CPU, once per protein | — |
| 2 | **Ligands** — SMILES → covalent CCD component | CPU array | ~4 s |
| 3 | **Inference** — structure + affinity | GPU array | ~25 s |
| 4 | **Analysis** — measure the bond, index results | CPU, after the screen | ~4 ms |

Analysis is deliberately separate from inference, so the bond cutoff can be changed,
or a bug fixed, without re-predicting anything.

## Quickstart: one ligand

```python
import covboltz as cb

cb.targets.add("ITK", sequence, cys_resnum=91)          # checks residue 91 IS a cysteine
cb.targets.set_msa("ITK", cb.msa.compute(sequence))     # cached by sequence hash

cb.ligands.prepare_one("C=CC(=O)Nc1cc(...)ccc1F", "lig_1", "components")

target = cb.targets.load_target("ITK")
cb.inference.predict_batch(["lig_1"], target, cb.RunConfig(), "b000000")

cb.analysis.analyse_run(cys_resnum=91)
cb.results.build()

cb.results.get("lig_1")          # every score
cb.results.structure("lig_1")    # the pose, as a gemmi Structure
```

`notebooks/screen.ipynb` is the same thing with explanation around it.

## Quickstart: a screen

A run directory holds three inputs:

```
smiles.csv        id,smiles        -- the library
targets.json      written by cb.targets.add()
pipeline.params   written by cb.RunConfig().write()
```

Then:

```bash
export REPO=/path/to/this/repo
cd <run dir>
$REPO/bin/run_screen.sh
```

That submits all four stages with dependencies and returns. Re-running it resumes:
finished batches are skipped. Progress with `python -m covboltz.cli status`.

## Results

Two files per batch of 100 ligands, rather than six files per ligand — ~20,000 files
per million instead of six million:

```
batches/b000042/structures.zip    the predicted poses
batches/b000042/results.csv       one row per ligand, the durable record
results.db                        index: look anything up by ligand id
```

```python
cb.results.get("lig_004217")
cb.results.hits(max_affinity=-2.0)
cb.results.query("bond_ok = '1' AND CAST(affinity_pred_value AS REAL) < -2")
cb.results.extract("lig_004217", "pose.cif")      # for PyMOL
```

**`bond_ok` is the gate.** An affinity value for a ligand that did not bond is
meaningless: the model scored a pose that is merely nearby. Filter on it always.

## Installation

Needs a conda environment with Boltz-2:

```bash
conda create -y -n boltz -c conda-forge python=3.12 pip
conda activate boltz
pip install torch --index-url https://download.pytorch.org/whl/cu126
pip install "boltz[cuda]"
```

Then point `env.sh` at it (`CONDA_ENV`, default `boltz`). Nothing else to install —
`covboltz` is pure Python and uses what Boltz already brings: RDKit, gemmi, numpy.

## Documentation

| | |
|---|---|
| [01-overview.md](docs/01-overview.md) | how the pieces fit, and why |
| [02-ligands.md](docs/02-ligands.md) | warhead chemistry, CCD components, adding a warhead |
| [03-inference.md](docs/03-inference.md) | batching, sampling parameters, `--use_potentials` |
| [04-results.md](docs/04-results.md) | the schema, and reading results back |
| [05-golem.md](docs/05-golem.md) | running on Slurm, and two cluster quirks that will bite |
| [06-validation.md](docs/06-validation.md) | what was measured, and what it means |
