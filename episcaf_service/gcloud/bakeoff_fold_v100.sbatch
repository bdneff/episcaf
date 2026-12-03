#!/bin/bash
# V100 side of the no-MSA fold bake-off. Identical to bakeoff_fold_a100.sbatch except it runs on
# gpu-v100 / vshort (1-day wall, so a slower-per-fold V100 has ample headroom), into
# <BAKE>/v100_out. Edit SRC_RID in bakeoff_env.sh first.
#SBATCH --job-name=bakeoff-v100
#SBATCH --partition=gpu-v100
#SBATCH --qos=vshort
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --no-requeue
#SBATCH --open-mode=append
#SBATCH --output=bakeoff-v100-%j.out
set -euo pipefail
umask 077

source "$HOME/episcaf-advisor/episcaf_service/gcloud/bakeoff_env.sh"
GPU=v100
OUT="$BAKE/${GPU}_out"
mkdir -p "$BAKE/chunks" "$OUT"

echo "[bakeoff:$GPU] node=$(hostname) job=${SLURM_JOB_ID:-?} start=$(date -Is)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true

# Build the shared sequence set once (idempotent; safe if the A100 job runs it too).
python "$REPO/episcaf_service/gcloud/bakeoff_prep.py" --src-run "$SRC_RUN" --n "$N_DESIGNS" --out "$BAKE/chunks"

t0=$(date +%s)
python -m episcaf_service.rfd4.fold_task --chunk-dir "$BAKE/chunks" --af2-dir "$OUT" --index 0
t1=$(date +%s)
echo "[bakeoff:$GPU] folded $N_DESIGNS designs in $((t1 - t0))s wall ($(date -Is))"
