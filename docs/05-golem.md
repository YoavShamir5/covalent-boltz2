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
