#!/bin/bash
#SBATCH --job-name=cb_pred
#SBATCH --output=logs/pred-%A_%a.out
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#
# Step 3: predict one batch per array task. No GPU type is pinned, so a task runs
# on whichever GPU is free.
#   sbatch --chdir=$PWD --array=0-$N%25 <repo>/bin/03_predict.sh
set -euo pipefail

# pipeline.params is in the working directory because the job was submitted with
# --chdir. Read it FIRST: it carries REPO, because environment variables do not
# reach jobs on this cluster. See docs/05-golem.md.
[[ -f pipeline.params ]] || { echo "no pipeline.params in $PWD -- submit with --chdir=<run dir>" >&2; exit 1; }
set -a; source ./pipeline.params; set +a
source "${REPO:?pipeline.params does not set REPO}/env.sh"
covboltz_provenance
"$PY" -m covboltz.cli predict --task "${SLURM_ARRAY_TASK_ID:-0}"
