#!/bin/bash
# Submit a whole screen: MSA, then ligands, then prediction, then analysis.
#
#   export REPO=/path/to/this/repo
#   cd <run dir>            # holds pipeline.params, targets.json, smiles.csv
#   $REPO/bin/run_screen.sh
#
# Each stage waits for the one before it (--dependency=afterok), so this returns
# immediately and the screen survives you logging out. Re-running it is safe:
# finished batches are skipped, so it doubles as "resume".
set -euo pipefail

REPO="${REPO:?set REPO to the repository path}"
RUN_DIR="$PWD"
source "$REPO/env.sh"
mkdir -p logs

[[ -f pipeline.params ]] || { echo "no pipeline.params in $RUN_DIR" >&2; exit 1; }
[[ -f targets.json    ]] || { echo "no targets.json in $RUN_DIR" >&2; exit 1; }
[[ -f smiles.csv      ]] || { echo "no smiles.csv in $RUN_DIR" >&2; exit 1; }

LIGANDS=$(( $(wc -l < smiles.csv) - 1 ))
LIG_TASKS=$(( (LIGANDS + LIGANDS_PER_TASK - 1) / LIGANDS_PER_TASK ))
GPU_TASKS=$(( (LIGANDS + BATCH_SIZE - 1) / BATCH_SIZE ))

echo "run dir  : $RUN_DIR"
echo "ligands  : $LIGANDS"
echo "stage 2  : $LIG_TASKS CPU task(s) x $LIGANDS_PER_TASK ligands"
echo "stage 3  : $GPU_TASKS GPU task(s) x $BATCH_SIZE ligands, %$GPU_CONCURRENCY at a time"
echo "potential: use_potentials=$USE_POTENTIALS   affinity=$AFFINITY"
echo

submit() {  # submit <description> <dependency-or-empty> <sbatch args...>
    local label="$1" dep="$2"; shift 2
    local args=(--parsable --chdir="$RUN_DIR")
    [[ -n "$dep" ]] && args+=(--dependency=afterok:"$dep")
    local id
    id=$(sbatch "${args[@]}" "$@")
    echo "  $label -> job $id" >&2
    echo "$id"
}

MSA_JOB=$(submit "1 msa     " ""         "$REPO/bin/01_msa.sh")
# A concurrency of 0 means no cap: submit every task and let fair-share decide.
cap() { if [[ "${1:-0}" -gt 0 ]]; then printf '%%%s' "$1"; fi; }   # always exits 0
LIG_JOB=$(submit "2 ligands " ""         --array="0-$((LIG_TASKS - 1))$(cap "$CPU_CONCURRENCY")" \
                                          "$REPO/bin/02_ligands.sh")
# The ligand manifests must be merged before batching can be planned.
MERGE_JOB=$(submit "  merge   " "$LIG_JOB" --partition="$PARTITION_CPU" --time=00:30:00 \
            --wrap="source $REPO/env.sh && \$PY -m covboltz.cli merge")
# --time comes from the measured rate, not the script's 12 h ceiling: Slurm can
# only backfill a job into a gap its declared limit fits.
PRED_TIME=$($PY -c "from covboltz.config import RunConfig; \
                    print(RunConfig.load('.').predict_time_limit())")
PRED_JOB=$(submit "3 predict " "$MSA_JOB:$MERGE_JOB" \
                   --array="0-$((GPU_TASKS - 1))$(cap "$GPU_CONCURRENCY")" \
                   --time="$PRED_TIME" \
                   "$REPO/bin/03_predict.sh")
submit "4 analyse " "$PRED_JOB" "$REPO/bin/04_analyse.sh" > /dev/null

echo
echo "watch   : squeue -u \$USER"
echo "progress: \$PY -m covboltz.cli status"
