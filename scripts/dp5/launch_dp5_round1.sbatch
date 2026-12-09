#!/bin/bash
# Single-command manager for DP5 Round-1 RFD4 backbone generation + clash filtering on Gemini.
#
# Run from the repository root on Gemini:
#   sbatch scripts/dp5/launch_dp5_round1.sbatch
#
# Optional overrides (all have defaults):
#   DP5_SMOKE=1 sbatch scripts/dp5/launch_dp5_round1.sbatch              # 2-task canary (1 AOM + 1 AF)
#   DP5_CATEGORIES=polyclonal_responses sbatch scripts/dp5/launch_dp5_round1.sbatch
#   DP5_TARGET_SURVIVORS=300 sbatch scripts/dp5/launch_dp5_round1.sbatch # deepen easy targets later
#   DP5_DRY_RUN=1 sbatch scripts/dp5/launch_dp5_round1.sbatch            # prefetch + verify only, no GPU
#
# What this job does (on a fast-starting CPU compute slot that mounts /tgen_labs):
#   1. Builds a deduplicated, priority-ordered manifest (polyclonal_responses first, skipping any
#      task whose _DONE.json on $WS already meets DP5_TARGET_SURVIVORS or DP5_MAX_GENERATED).
#   2. Prefetches all missing RCSB .cif.gz structures into $WS/dp5_rfd4/structures/ and verifies
#      every epitope + AF/AOM clash frame up front (quarantining any malformed deposition).
#   3. Submits the gpu-a100 SLURM array (scripts/dp5/dp5_round1_array.sbatch) over pending tasks.
#
#SBATCH --job-name=dp5-r1-launch
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
#SBATCH --output=dp5-launch-%j.out
set -euo pipefail
umask 027

REPO_ROOT="${EPISCAF_REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
if [ ! -f "$REPO_ROOT/scripts/dp5/dp5_round1_task.py" ]; then
    echo "ERROR: could not find scripts/dp5/dp5_round1_task.py under REPO_ROOT=$REPO_ROOT" >&2
    echo "Submit from the repository root (cd <repo> && sbatch scripts/dp5/launch_dp5_round1.sbatch)." >&2
    exit 1
fi

TGEN="/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff"
export DP5_WS_DIR="${DP5_WS_DIR:-$TGEN/dp5_rfd4}"
mkdir -p "$DP5_WS_DIR/logs" "$DP5_WS_DIR/structures" "$DP5_WS_DIR/runs" "$DP5_WS_DIR/batches"

# CSV precedence: explicit $DP5_TASKS_CSV > $DP5_WS_DIR/DP5_epiScafTasks.csv (e.g. John's trimmed
# 1,021-row list dropped onto $WS) > $REPO_ROOT/data/dp5/DP5_epiScafTasks.csv.
if [ -z "${DP5_TASKS_CSV:-}" ]; then
    if [ -f "$DP5_WS_DIR/DP5_epiScafTasks.csv" ]; then
        DP5_TASKS_CSV="$DP5_WS_DIR/DP5_epiScafTasks.csv"
    else
        DP5_TASKS_CSV="$REPO_ROOT/data/dp5/DP5_epiScafTasks.csv"
    fi
fi
if [ ! -f "$DP5_TASKS_CSV" ]; then
    echo "ERROR: DP5_TASKS_CSV not found at $DP5_TASKS_CSV" >&2
    exit 1
fi

VENV_ACTIVATE="${DP5_VENV:-$HOME/RFD4-Proteina/.venv/bin/activate}"
if [ ! -f "$VENV_ACTIVATE" ]; then
    echo "ERROR: RFD4 virtualenv not found at $VENV_ACTIVATE" >&2
    exit 1
fi
source "$VENV_ACTIVATE"
export PYTHONPATH="$REPO_ROOT:${PYTHONPATH:-}"

export DP5_TARGET_SURVIVORS="${DP5_TARGET_SURVIVORS:-200}"
export DP5_WAVE_SIZE="${DP5_WAVE_SIZE:-200}"
export DP5_MAX_GENERATED="${DP5_MAX_GENERATED:-1000}"
export DP5_AF_CUTOFF="${DP5_AF_CUTOFF:-1}"
export DP5_AOM_CUTOFF="${DP5_AOM_CUTOFF:-7.0}"
ARRAY_CAP="${DP5_ARRAY_CONCURRENCY:-16}"

echo "[dp5-launch] repo:             $REPO_ROOT"
echo "[dp5-launch] workspace:        $DP5_WS_DIR"
echo "[dp5-launch] tasks CSV:        $DP5_TASKS_CSV"
echo "[dp5-launch] target survivors: $DP5_TARGET_SURVIVORS (wave=$DP5_WAVE_SIZE, max=$DP5_MAX_GENERATED)"
echo "[dp5-launch] clash cutoffs:    AF <= $DP5_AF_CUTOFF, AOM <= $DP5_AOM_CUTOFF"

MANIFEST_ARGS=(
    --csv "$DP5_TASKS_CSV"
    --ws-dir "$DP5_WS_DIR"
    --target-survivors "$DP5_TARGET_SURVIVORS"
    --max-generated "$DP5_MAX_GENERATED"
    --batch-tag "job${SLURM_JOB_ID:-local}"
)
if [ -n "${DP5_CATEGORIES:-}" ]; then
    MANIFEST_ARGS+=(--categories "$DP5_CATEGORIES")
fi
if [ "${DP5_SMOKE:-0}" = "1" ]; then
    MANIFEST_ARGS+=(--smoke)
fi

python "$REPO_ROOT/scripts/dp5/manifest.py" "${MANIFEST_ARGS[@]}"
BATCH_JSON="$DP5_WS_DIR/batches/batch_job${SLURM_JOB_ID:-local}.json"

python "$REPO_ROOT/scripts/dp5/prefetch_structures.py" \
    --batch-json "$BATCH_JSON" \
    --ws-dir "$DP5_WS_DIR" \
    --workers "${DP5_PREFETCH_WORKERS:-4}" \
    --verify-epitopes \
    --quarantine-from-batch

N_PENDING=$(python -c 'import json, sys; print(len(json.load(open(sys.argv[1]))["tasks"]))' "$BATCH_JSON")
echo "[dp5-launch] verified pending tasks ready for GPU array: $N_PENDING"

if [ "$N_PENDING" -le 0 ]; then
    echo "[dp5-launch] all tasks already complete on $DP5_WS_DIR; nothing to submit."
    exit 0
fi

if [ "${DP5_DRY_RUN:-0}" = "1" ]; then
    echo "[dp5-launch] DP5_DRY_RUN=1 set; stopping after prefetch + verification."
    exit 0
fi

LAST_IDX=$((N_PENDING - 1))
export EPISCAF_REPO="$REPO_ROOT"
export DP5_BATCH_MANIFEST="$BATCH_JSON"

SBATCH_ARGS=(
    --parsable
    --array="0-${LAST_IDX}%${ARRAY_CAP}"
    --output="$DP5_WS_DIR/logs/r1_%A_%a.out"
)
if [ -n "${DP5_GPU_PARTITION:-}" ]; then
    SBATCH_ARGS+=(--partition="$DP5_GPU_PARTITION")
fi
if [ -n "${DP5_GPU_QOS:-}" ]; then
    SBATCH_ARGS+=(--qos="$DP5_GPU_QOS")
fi
if [ -n "${DP5_GPU_TIME:-}" ]; then
    SBATCH_ARGS+=(--time="$DP5_GPU_TIME")
fi

ARRAY_JOB_ID=$(sbatch "${SBATCH_ARGS[@]}" "$REPO_ROOT/scripts/dp5/dp5_round1_array.sbatch")
echo "[dp5-launch] submitted GPU array job: $ARRAY_JOB_ID (tasks 0..${LAST_IDX}, max ${ARRAY_CAP} concurrent)"
echo "[dp5-launch] logs:   $DP5_WS_DIR/logs/r1_${ARRAY_JOB_ID}_<task>.out"
echo "[dp5-launch] status: python $REPO_ROOT/scripts/dp5/status.py --ws-dir $DP5_WS_DIR"
