#!/bin/bash
# Per-epitope GPU array worker for DP5 Round-1 RFD4 backbone generation + CPU clash filtering.
# Submitted automatically by scripts/dp5/launch_dp5_round1.sbatch.
#
# Requests 1 A100 for 2h (<=2h -> auto-routes to uncapped `axshort` backfill QOS on Gemini, giving
# ~2x walltime margin over the ~63 min worst-case observed on 1,000-design targets in job 41637896).
#
#SBATCH --job-name=dp5-rfd4-r1
#SBATCH --partition=gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
set -euo pipefail
umask 027

REPO_ROOT="${EPISCAF_REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
TGEN="/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff"
DP5_WS_DIR="${DP5_WS_DIR:-$TGEN/dp5_rfd4}"

VENV_ACTIVATE="${DP5_VENV:-$HOME/RFD4-Proteina/.venv/bin/activate}"
source "$VENV_ACTIVATE"

export HF_HOME="${HF_HOME:-$TGEN/weights/huggingface}"

# Seed a node-local torch compile cache from $TGEN if available so 8 concurrent GPU nodes do not
# race writing the same shared blob over NFS/VAST.
LOCAL_COMPILE_BLOB="/tmp/rfd4_compile_cache_${USER}.blob"
if [ -f "$TGEN/weights/rfd4_compile_cache.blob" ] && [ ! -f "$LOCAL_COMPILE_BLOB" ]; then
    cp "$TGEN/weights/rfd4_compile_cache.blob" "$LOCAL_COMPILE_BLOB" 2>/dev/null || true
fi
export TORCH_COMPILE_CACHE_BLOB="$LOCAL_COMPILE_BLOB"
export PYTHONPATH="$REPO_ROOT:${PYTHONPATH:-}"
export DP5_WALLTIME_SECONDS="${DP5_WALLTIME_SECONDS:-7200}"

cd "$REPO_ROOT"
exec python "$REPO_ROOT/scripts/dp5/dp5_round1_task.py" \
    --batch-json "$DP5_BATCH_MANIFEST" \
    --index "$SLURM_ARRAY_TASK_ID" \
    --ws-dir "$DP5_WS_DIR"
