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

# Everything needed to reproduce a run, printed at the top of every job log: the
# code version, the software versions, the hardware, and every parameter in force.
# A log that records only its results cannot be audited later.
covboltz_provenance() {
    echo "================ covboltz run provenance ================"
    echo "when        : $(date -Is)"
    echo "host        : $(hostname)   user: ${USER:-?}"
    echo "slurm job   : ${SLURM_JOB_ID:-none}${SLURM_ARRAY_TASK_ID:+  array task ${SLURM_ARRAY_TASK_ID}}"
    echo "run dir     : $PWD"
    echo "repo        : ${REPO:-unset}"
    # REPO_COMMIT is recorded in pipeline.params at submit time, because git is a
    # module here and is not on PATH inside a job. Re-read it live when it is.
    local live=""
    command -v git >/dev/null 2>&1 &&         live=$(git -C "${REPO:-.}" describe --always --dirty --abbrev=12 2>/dev/null || true)
    echo "code commit : ${REPO_COMMIT:-unrecorded}${live:+   (live: $live)}"
    echo "code digest : ${REPO_DIGEST:-unrecorded}   (sha256 of the source files)"
    case "${REPO_COMMIT:-}" in
        *-dirty) echo "              WARNING: submitted from a MODIFIED working tree;"
                 echo "                       the commit alone does not identify this code." ;;
    esac
    echo "---- software ----"
    echo "$(covboltz_versions)"
    echo "conda env   : ${CONDA_PREFIX:-unset}"
    echo "---- hardware ----"
    if command -v nvidia-smi >/dev/null 2>&1; then
        echo "gpu         : $(nvidia-smi --query-gpu=name,memory.total,driver_version                               --format=csv,noheader 2>/dev/null | paste -sd'; ')"
    else
        echo "gpu         : none visible (CPU job)"
    fi
    echo "cpus        : ${SLURM_CPUS_PER_TASK:-$(nproc)}   mem: ${SLURM_MEM_PER_NODE:-?}M"
    echo "---- environment ----"
    for v in PYTHONPATH PYTHONNOUSERSITE CUDA_VISIBLE_DEVICES OMP_NUM_THREADS              SLURM_ARRAY_JOB_ID SLURM_ARRAY_TASK_COUNT SLURM_SUBMIT_DIR; do
        echo "$v=${!v:-}"
    done
    echo "---- parameters (pipeline.params, every value in force) ----"
    if [[ -f "${PWD}/pipeline.params" ]]; then
        grep -v '^[[:space:]]*#' "${PWD}/pipeline.params" | grep -v '^[[:space:]]*$' | sort
    else
        echo "(no pipeline.params in $PWD)"
    fi
    echo "========================================================="
}

covboltz_versions() {
    "$PY" - <<'EOF'
import boltz, gemmi, rdkit, sys, torch
print(f"python {sys.version.split()[0]} | boltz {boltz.__version__} | "
      f"torch {torch.__version__} | rdkit {rdkit.__version__} | gemmi {gemmi.__version__}")
EOF
}
