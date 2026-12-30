# 5. Running on Slurm

## A run directory

```
smiles.csv        id,smiles
targets.json      cb.targets.add(...)
pipeline.params   cb.RunConfig(...).write()
```

Then:

```bash
export REPO=/path/to/this/repo
cd <run dir>
$REPO/bin/run_screen.sh
```

Four stages, chained with `--dependency=afterok`:

| stage | partition | shape |
|---|---|---|
| 1 `01_msa.sh` | cpu | one job |
| 2 `02_ligands.sh` | cpu | array, `LIGANDS_PER_TASK` each |
| 3 `03_predict.sh` | gpu | array, `BATCH_SIZE` each, `%GPU_CONCURRENCY` at a time |
| 4 `04_analyse.sh` | cpu | one job: measure bonds, build the index |

Re-running `run_screen.sh` resumes — finished batches are skipped — so it is both
"start" and "restart".

## GPU requests

`--gres=gpu:1` with **no GPU type pinned**, so a task runs on whatever is free.
Arrays are throttled with `%N` (default 25) rather than left uncapped, which keeps
a screen from monopolising the partition.

Arrays, not a submit-and-poll loop: a screen survives you logging out, one `scancel`
stops everything, and `MaxArraySize` here is 4,000,001.

## Two cluster quirks that will bite

**1. Environment variables do not reach jobs.** A probe job printed an empty value
for a variable exported in the submitting shell, despite sbatch's documented
`--export=ALL` default. Worse, the explicit `--export=ALL,K=V` form makes Slurm
requeue and *hold* the job:

```
JobState=PENDING Reason=JobHeldUser ... user env retrieval failed requeued held
```

`PrologFlags=Contain` is set, which is the usual cause.

So settings travel in **`pipeline.params`**, and jobs are pointed at their run
directory with **`--chdir`**. Every script in `bin/` sources `./pipeline.params`
first — that file also carries `REPO`, which is how a job finds the code at all.

**2. Slurm copies the batch script** to `/var/spool/slurmd/<job>/slurm_script`, so
anything sourced relative to `${BASH_SOURCE[0]}` is not there at runtime. That is
why `REPO` is an absolute path from `pipeline.params`, never derived from the
script's own location.

Both of these cost a day to diagnose the first time. The symptom of the first is a
job that dies in two seconds with an unset-variable error; of the second, a job
that dies with `No such file or directory` on a path that plainly exists.

## Sizing

At ~25 s per ligand with `BATCH_SIZE=100`, a batch is ~40 minutes against a 12 h
limit. Room for `BATCH_SIZE` up to ~1,500 before the wall clock is a concern, but
larger batches mean more lost work when a job dies.

Ligand preparation is ~4 s per ligand on one core and parallelises linearly, so a
million ligands is ~4.3 h on one 256-core node, or ~26 minutes across ten.

## Checking on a screen

```bash
python -m covboltz.cli status      # batches done / total
squeue -u $USER
sacct -j <array id> -X             # what failed, and how
```

## Provenance in every log

Each job prints a banner before it does any work, so a log can be audited long after
the run:

```
================ covboltz run provenance ================
when        : 2026-12-30T12:04:11+02:00
host        : r13g06   user: syoav
slurm job   : 87501  array task 3
run dir     : /home/.../runs/screen01
repo        : /home/.../Boltz2_repo
code commit : 06ada3527fb0
code digest : 88d97f55dba2   (sha256 of the source files)
---- software ----
python 3.12.16 | boltz 2.2.1 | torch 2.14.1+cu126 | rdkit 2026.09.3 | gemmi 0.6.5
---- hardware ----
gpu         : NVIDIA L40S, 46068 MiB, 570.86.15
---- environment ----
PYTHONPATH=... PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=0 ...
---- parameters (pipeline.params, every value in force) ----
AFFINITY=1
BATCH_SIZE=100
USE_POTENTIALS=1
... every setting, sorted
=========================================================
```

**Two code identifiers, because one is not enough.**

`code commit` comes from `git describe --dirty`. git is an environment module here
and is almost never on PATH, so the binary is also looked for on the shared `/apps`
path, where it is executable without loading anything. That matters: only git can
tell a clean tree from a modified one, and **a commit recorded without a `-dirty`
check may be lying** — it names the last commit, not necessarily the code that ran.
When no git binary can be found at all, the commit is read straight out of `.git`
and marked `-unverified` rather than presented as the whole truth.

`code digest` is a sha256 over `covboltz/*.py`, `bin/*.sh` and `env.sh`. It cannot
lie: **two runs with the same digest ran identical code**, committed or not.

### Tracing a digest back to a commit

```bash
python -m covboltz.cli trace --digest 88d97f55dba2
```

It rebuilds each recent commit's tree, digests it the same way, and reports:

```
MATCH  a968e90  Turn potentials on by default, ...
  this run used exactly the code at that commit.
```

or, when the run used an edited working tree:

```
NO MATCH in the last 50 commits.
  That run used code that was never committed -- an edited working tree.
```

An honest "no" is the point. A provenance record that always produces an answer is
worse than one that tells you when the answer does not exist.

## What a `.out` file tells you

Beyond the provenance banner, every step prints the files it read and the files it
wrote, as absolute paths, with the settings that shaped them:

```
---- msa: inputs ----
  targets      /home/.../prot_data/targets.json
  params       /home/.../prot_data/pipeline.params
---- msa: settings ----
  target       PI3Ka
  chain        A
  residues     1072
  cys_resnum   not set
  server       ColabFold (public)
---- msa: outputs ----
  msa          /home/.../prot_data/b9c7325b48c6fe87.a3m
```

A missing input is marked `(MISSING)` rather than left to fail later. Paths are
absolute because a relative one means nothing once you are reading the log from
somewhere else.


## Concurrency, batch size and the time limit

Measured on GOLEM, 2026-12-30 (see PI3K/optimization/RESULTS.md):

- **No array cap.** `gpu_concurrency = 0` submits every task and lets fair-share
  decide. There is no `MaxJobs`, `MaxSubmitJobs`, `MaxTRESPU` or `GrpTRES` on the
  account or the `normal` QOS, so a self-imposed cap only leaves GPUs idle when
  nobody else wants them. The previous default of 25 was arbitrary and held a
  screen to 15% of the 168 available GPUs.
- **batch_size 50, not 100.** Fixed cost is ~48 s per task, so 50 wastes 2.8%
  against 100's 1.4% -- but the job halves to ~29 min and backfills far more
  easily. A 12 h declaration was observed sitting behind 5 jobs while a 30 min
  one started in 2 minutes.
- **`--time` is derived, not guessed.** `RunConfig.predict_time_limit()` returns
  measured rate x batch x 2 + 10 min. Slurm backfills a job only into a gap its
  declared limit fits, so an oversized limit keeps a short task out of gaps it
  would otherwise take.
- **Do not pin a GPU type.** L40S 34.5 s/ligand, H200 31.6 s/ligand on a
  244-residue target: 9%, not worth queueing for 24 cards instead of 168.
- **One process per GPU.** Two Boltz processes on one card measured 0.71x the
  single-process throughput, four 0.46x. VRAM is not the limit (12 GB of 46) but
  utilisation is already 78%, and each process pays its own model load.

### Boltz is not deterministic

Two runs of the same 20 ligands, same seed, same GPU type agreed bit-for-bit on
2 of 20, with a maximum affinity-value difference of 0.262 -- larger than the
difference between L40S and H200 (0.195). Mixing GPU types therefore introduces
no hardware confound, but **treat affinity differences below ~0.3 as noise**
unless they are replicated.
