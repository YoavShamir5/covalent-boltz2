#!/bin/bash
#SBATCH --job-name=cb_analyse
#SBATCH --output=logs/analyse-%j.out
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#
# Step 4: measure the covalent bond, then build the lookup index. CPU only, and
# re-runnable with a different cutoff without touching the predictions.
set -euo pipefail

# pipeline.params is in the working directory because the job was submitted with
# --chdir. Read it FIRST: it carries REPO, because environment variables do not
# reach jobs on this cluster. See docs/05-golem.md.
[[ -f pipeline.params ]] || { echo "no pipeline.params in $PWD -- submit with --chdir=<run dir>" >&2; exit 1; }
set -a; source ./pipeline.params; set +a
source "${REPO:?pipeline.params does not set REPO}/env.sh"
covboltz_provenance
"$PY" -m covboltz.cli analyse
"$PY" -m covboltz.cli index
