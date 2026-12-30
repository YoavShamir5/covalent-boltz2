#!/bin/bash
#SBATCH --job-name=cb_msa
#SBATCH --output=logs/msa-%j.out
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#
# Step 1: compute the MSA for one target. Minutes, once per protein.
#   sbatch --chdir=$PWD <repo>/bin/01_msa.sh
set -euo pipefail

# pipeline.params is in the working directory because the job was submitted with
# --chdir. Read it FIRST: it carries REPO, because environment variables do not
# reach jobs on this cluster. See docs/05-golem.md.
[[ -f pipeline.params ]] || { echo "no pipeline.params in $PWD -- submit with --chdir=<run dir>" >&2; exit 1; }
set -a; source ./pipeline.params; set +a
source "${REPO:?pipeline.params does not set REPO}/env.sh"
covboltz_provenance
"$PY" -m covboltz.cli msa
