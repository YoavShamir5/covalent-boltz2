#!/bin/bash
# Submit ligand preparation on its own: the CPU array, then the merge.
#
# This is stage 2 of run_screen.sh, usable without the rest, so a library can be
# built and inspected before any GPU time is spent on it.
#
#   export REPO=/path/to/this/repo
#   cd <run dir>                        # holds pipeline.params
#   $REPO/bin/prepare_ligands.sh        # the whole library
#   $REPO/bin/prepare_ligands.sh 2      # only the first 2 tasks, as a test
#
# The optional argument caps the number of array tasks. With LIGANDS_PER_TASK=5,
# `prepare_ligands.sh 2` prepares the first 10 compounds and nothing else -- which
# is how you check a new library before committing the cluster to all of it.
set -euo pipefail

# A concurrency of 0 means no cap: submit every task and let fair-share decide.
cap() { if [[ "${1:-0}" -gt 0 ]]; then printf '%%%s' "$1"; fi; }   # always exits 0

REPO="${REPO:?set REPO to the repository path}"
RUN_DIR="$PWD"
source "$REPO/env.sh"
mkdir -p logs manifests

[[ -f pipeline.params ]] || { echo "no pipeline.params in $RUN_DIR" >&2; exit 1; }

# LIGAND_INPUT may be absolute, in which case the run directory is not prepended.
INPUT="$LIGAND_INPUT"
[[ "$INPUT" = /* ]] || INPUT="$RUN_DIR/$INPUT"
[[ -f "$INPUT" ]] || { echo "ligand list not found: $INPUT" >&2; exit 1; }

# Counted with the csv reader rather than wc -l, so a quoted field cannot miscount.
LIGANDS=$("$PY" -c 'import csv,sys; print(sum(1 for _ in csv.DictReader(open(sys.argv[1]))))' "$INPUT")
TASKS=$(( (LIGANDS + LIGANDS_PER_TASK - 1) / LIGANDS_PER_TASK ))

if [[ $# -ge 1 ]]; then
    (( $1 >= 1 )) || { echo "task cap must be >= 1" >&2; exit 1; }
    (( $1 < TASKS )) && TASKS=$1
fi

echo "run dir   : $RUN_DIR"
echo "input     : $INPUT"
echo "columns   : id=$ID_COLUMN smiles=$SMILES_COLUMN encoding=$ENCODING"
echo "compounds : $LIGANDS in the file"
echo "submitting: $TASKS task(s) x $LIGANDS_PER_TASK = $(( TASKS * LIGANDS_PER_TASK )) compound(s)"
echo

ARRAY_JOB=$(sbatch --parsable --chdir="$RUN_DIR" \
                   --array="0-$((TASKS - 1))$(cap "${CPU_CONCURRENCY:-0}")" \
                   "$REPO/bin/02_ligands.sh")
echo "  ligands -> job $ARRAY_JOB"

# The per-task manifests must be merged into one before batching can be planned.
MERGE_JOB=$(sbatch --parsable --chdir="$RUN_DIR" --dependency=afterok:"$ARRAY_JOB" \
                   --partition="$PARTITION_CPU" --time=00:30:00 --job-name=cb_merge \
                   --output=logs/merge-%j.out \
                   --wrap="source $REPO/env.sh && \$PY -m covboltz.cli merge")
echo "  merge   -> job $MERGE_JOB"
echo
echo "watch  : squeue -u \$USER"
echo "results: ligands.csv  (status, site_kind, adduct_smiles, failure reasons)"
