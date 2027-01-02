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
# Guarded, because this file can be sourced more than once in a job and a
# PYTHONPATH with the repo in it twice is a reliable sign that it was.
case ":${PYTHONPATH:-}:" in
    *":$REPO:"*) ;;
    *) export PYTHONPATH="$REPO:${PYTHONPATH:-}" ;;
esac
export PYTHONNOUSERSITE=1   # keep ~/.local out of the conda env

CONDA_ENV="${CONDA_ENV:-boltz}"
CONDA_MODULE="${CONDA_MODULE:-Miniconda3/4.9.2}"

module load "$CONDA_MODULE" 2>/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

# Take the interpreter from CONDA_PREFIX, not from PATH.
#
# `conda activate` into an env that conda already believes is active emits a
# REACTIVATION: it re-exports CONDA_PREFIX but does not prepend the env to
# PATH, on the assumption that PATH is already right. If anything has since put
# another python ahead -- a second `module load Miniconda3` being the obvious
# way -- then PATH lies and CONDA_PREFIX does not.
#
# This cost a 59-task array twice. Every task ran the base Miniconda python 3.8
# with CONDA_PREFIX pointing at the boltz env, and died on `No module named
# rdkit` after the provenance header had already claimed the env was active.
if [[ -n "${CONDA_PREFIX:-}" && -x "$CONDA_PREFIX/bin/python" ]]; then
    PY="$CONDA_PREFIX/bin/python"
    BOLTZ="$CONDA_PREFIX/bin/boltz"
else
    PY="$(command -v python)"
    BOLTZ="$(command -v boltz)"
fi
export PY BOLTZ

# Fail here, loudly, or fail later somewhere confusing. A job that cannot import
# its own dependencies has nothing useful left to do, and the one thing worth
# having is a first line that says why.
if ! "$PY" -c "import rdkit" >/dev/null 2>&1; then
    echo "covboltz: FATAL -- '$PY' cannot import rdkit." >&2
    echo "  CONDA_PREFIX   = ${CONDA_PREFIX:-unset}" >&2
    echo "  CONDA_DEFAULT_ENV = ${CONDA_DEFAULT_ENV:-unset}" >&2
    echo "  which python   = $(command -v python 2>/dev/null || echo none)" >&2
    echo "  PATH           = $PATH" >&2
    echo "  The conda env did not activate. Usually a reactivation that left" >&2
    echo "  another python ahead on PATH; see the comment above this check." >&2
    return 1 2>/dev/null || exit 1
fi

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
    # Logging must NEVER kill a job. Callers run under `set -e`, where a failed
    # command substitution in an assignment aborts the script -- and the probes
    # below shell out to python and git on shared storage, which is exactly what
    # hiccups when a whole array cold-starts at once. A 59-task array once died
    # here in 3 seconds, every task, having printed half a header and nothing
    # else, because one of these assignments returned non-zero. errexit is off
    # for the body and restored on the way out.
    local _covboltz_errexit=0
    case $- in *e*) _covboltz_errexit=1; set +e ;; esac

    echo "================ covboltz run provenance ================"
    echo "when        : $(date -Is)"
    echo "host        : $(hostname)   user: ${USER:-?}"
    echo "slurm job   : ${SLURM_JOB_ID:-none}${SLURM_ARRAY_TASK_ID:+  array task ${SLURM_ARRAY_TASK_ID}}"
    echo "run dir     : $PWD"
    echo "repo        : ${REPO:-unset}"
    # Computed HERE, from the repository as it is at this instant -- not read from
    # pipeline.params. That file records what the code was when the run directory
    # was configured, which can be long before the job runs. The job runs whatever
    # is in REPO now, and that is what a log has to say.
    local live_commit live_digest
    live_commit=$("$PY" -c "from covboltz.config import git_version; print(git_version('${REPO}'))" 2>/dev/null)
    live_digest=$("$PY" -c "from covboltz.config import source_digest; print(source_digest('${REPO}'))" 2>/dev/null)
    echo "code commit : ${live_commit:-unknown}"
    echo "code digest : ${live_digest:-unknown}   (sha256 of the source files)"
    echo "              trace it: covboltz trace --digest ${live_digest:-<digest>}"
    case "$live_commit" in
        *-dirty)      echo "              WARNING: MODIFIED working tree. The commit above names"
                      echo "                       the last commit, NOT the code that ran. Only the"
                      echo "                       digest identifies this run." ;;
        *-unverified) echo "              WARNING: no git binary found, so a modified tree cannot"
                      echo "                       be detected. Trust the digest, not the commit." ;;
    esac
    if [[ -n "${REPO_DIGEST:-}" && -n "$live_digest" && "$REPO_DIGEST" != "$live_digest" ]]; then
        echo "              NOTE: the code changed since this run directory was configured"
        echo "                    (recorded ${REPO_DIGEST}). The job ran the digest above."
    fi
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

    [ "$_covboltz_errexit" = 1 ] && set -e
    return 0
}

covboltz_versions() {
    "$PY" - <<'EOF'
import boltz, gemmi, rdkit, sys, torch
print(f"python {sys.version.split()[0]} | boltz {boltz.__version__} | "
      f"torch {torch.__version__} | rdkit {rdkit.__version__} | gemmi {gemmi.__version__}")
EOF
}
