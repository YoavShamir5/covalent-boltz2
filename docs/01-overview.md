# 1. Overview

## What problem this solves

Boltz-2 predicts a protein–ligand complex and its binding affinity. For a *covalent*
inhibitor it also needs to be told that the ligand is chemically bonded to the
protein, which is a `bond` constraint in the input yaml:

```yaml
constraints:
  - bond:
      atom1: [A, 91, SG]     # the cysteine's sulfur
      atom2: [B, 1, CB]      # the ligand's warhead carbon
```

Three things make that awkward at scale, and they are what this package is for.

**Bond constraints need a CCD ligand, not SMILES.** Upstream documents `bond` as
"currently only supported for CCD ligands and canonical residues". So each compound
has to become a CCD component: a pickled RDKit molecule that Boltz loads by code.

**The ligand must be the adduct, not the reactant.** The warhead's C=C is already
broken once the cysteine has added across it, so the stored molecule is the Michael
adduct with that bond reduced to a single bond.

**The atom names must be fixed.** The constraint names atoms, so the warhead carbon
is always `CB` and its neighbour `CA`. That way one yaml template serves a whole
library and nothing is looked up per compound.

## The four steps

```
        sequence                    SMILES list
            |                            |
      1. msa.compute              2. ligands.prepare_many
            |                            |
            |  MSA (cached)              |  components/<id>.pkl
            +--------------+-------------+
                           |
                  3. inference.predict_batch        GPU, one process per batch
                           |
                           |  batches/<id>/structures.zip + results.csv
                           |
                  4. analysis.analyse_run           CPU, after the screen
                           |
                           |  bond_ok, sg_cb_dist
                           |
                     results.build()  ->  results.db
```

Each step reads what the one before it wrote and nothing else, so each can be run,
re-run, or replaced on its own.

## Why analysis is separate from inference

Measuring the bond costs 4.4 ms against ~25 s of GPU time, so this is not about
speed. It is about two other things:

- **The cutoff is a judgement call.** 2.2 Å is a default, not a law. Separated, you
  can re-gate a finished screen at 2.0 or 2.5 Å in minutes.
- **Scoring bugs are cheap.** While porting this pipeline, three bugs in a row were
  in scoring, not prediction — and each wasted a GPU job because the two were
  coupled.

Affinity cannot be separated this way: Boltz computes it inside the same process,
from the pose in memory (`boltz2.py`, `coords_affinity`). There is no supported way
to score affinity from a saved structure.

## Design rules

**Bash contains no logic.** Every script in `bin/` loads the environment and calls
one `covboltz.cli` entry point. The notebook imports the same functions. Nothing is
implemented twice.

**The batch is the unit** of work, of storage and of resume. A ligand's batch follows
from its position in the library, so the same input always yields the same batches.

**Resume is by output.** A batch whose `results.csv` covers its ligands is skipped.
Re-running a screen after a failure costs nothing, which makes `run_screen.sh` both
"start" and "resume".


## Targets from a PDB FASTA

`from_fasta` takes ONE record, and refuses to guess when a file holds several:

```python
cb.targets.from_fasta("rcsb_pdb_8V8U.fasta", record="Chains A", name="PI3Ka")
```

The FASTA of a complex holds one record per distinct chain. Joining them would
produce a chimeric sequence that still folds, still aligns and still returns an
MSA -- all of it meaningless -- so a multi-record file without `record` is an error.

`cys_resnum` may be omitted. An MSA depends only on the sequence, so a target can
be set up and aligned before the attachment point is settled; `predict` refuses a
target whose cysteine is still unset.
