#!/bin/bash
#SBATCH --job-name=cb_lig
#SBATCH --output=logs/lig-%A_%a.out
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#
# Step 2: build ligand components. CPU array, one slice per task.
#   N=$(( (ligands + LIGANDS_PER_TASK - 1) / LIGANDS_PER_TASK - 1 ))
#   sbatch --chdir=$PWD --array=0-$N%50 <repo>/bin/02_ligands.sh
set -euo pipefail

# pipeline.params is in the working directory because the job was submitted with
# --chdir. Read it FIRST: it carries REPO, because environment variables do not
# reach jobs on this cluster. See docs/05-golem.md.
[[ -f pipeline.params ]] || { echo "no pipeline.params in $PWD -- submit with --chdir=<run dir>" >&2; exit 1; }
set -a; source ./pipeline.params; set +a
source "${REPO:?pipeline.params does not set REPO}/env.sh"
covboltz_provenance
"$PY" -m covboltz.cli ligands --task "${SLURM_ARRAY_TASK_ID:-0}"
