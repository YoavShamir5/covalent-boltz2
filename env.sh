#!/bin/bash
# Activate the environment. Sourced by every script in bin/ and safe to source by hand.
#
# Two Golem facts shape this file:
#
#   1. Environment variables do NOT reach jobs. A probe job printed an empty value
#      despite sbatch's documented --export=ALL default, and spelling it out as
#      --export=ALL,K=V makes Slurm requeue and HOLD the job
#      ("user env retrieval failed requeued held"). PrologFlags=Contain is set.
#      So settings travel in pipeline.params, sourced below, and jobs are pointed at
#      their run directory with --chdir.
#
#   2. Slurm COPIES a batch script to /var/spool/slurmd/<job>/slurm_script, so
#      anything sourced relative to ${BASH_SOURCE[0]} is not there at runtime.
#      REPO is therefore an absolute path, overridable before sourcing.

REPO="${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export REPO
export PYTHONPATH="$REPO:${PYTHONPATH:-}"
export PYTHONNOUSERSITE=1   # keep ~/.local out of the conda env

CONDA_ENV="${CONDA_ENV:-boltz}"
CONDA_MODULE="${CONDA_MODULE:-Miniconda3/4.9.2}"

module load "$CONDA_MODULE" 2>/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

PY="$(command -v python)"
BOLTZ="$(command -v boltz)"
export PY BOLTZ

# Settings for this run. Everything the pipeline reads comes from here.
if [[ -f "${PWD}/pipeline.params" ]]; then
    set -a
    # shellcheck disable=SC1091
    source "${PWD}/pipeline.params"
    set +a
fi

covboltz_versions() {
    "$PY" - <<'EOF'
import boltz, gemmi, rdkit, sys, torch
print(f"python {sys.version.split()[0]} | boltz {boltz.__version__} | "
      f"torch {torch.__version__} | rdkit {rdkit.__version__} | gemmi {gemmi.__version__}")
EOF
}
