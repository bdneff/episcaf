#!/bin/bash
# A100 side of the no-MSA fold bake-off. Folds the shared fixed sequence set (see bakeoff_env.sh)
# with MSA off, in ONE gpu:1 task, into <BAKE>/a100_out. Submit alongside bakeoff_fold_v100.sbatch
# and compare with bakeoff_compare.py. Edit SRC_RID in bakeoff_env.sh first.
#SBATCH --job-name=bakeoff-a100
#SBATCH --partition=gpu-a100
#SBATCH --qos=axshort
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --open-mode=append
#SBATCH --output=bakeoff-a100-%j.out
set -euo pipefail
umask 077

source "$HOME/episcaf-advisor/episcaf_service/gcloud/bakeoff_env.sh"
GPU=a100
OUT="$BAKE/${GPU}_out"
mkdir -p "$BAKE/chunks" "$OUT"

echo "[bakeoff:$GPU] node=$(hostname) job=${SLURM_JOB_ID:-?} start=$(date -Is)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true

# Build the shared sequence set once (idempotent; safe if the V100 job runs it too).
python "$REPO/episcaf_service/gcloud/bakeoff_prep.py" --src-run "$SRC_RUN" --n "$N_DESIGNS" --out "$BAKE/chunks"

t0=$(date +%s)
python -m episcaf_service.rfd4.fold_task --chunk-dir "$BAKE/chunks" --af2-dir "$OUT" --index 0
t1=$(date +%s)
echo "[bakeoff:$GPU] folded $N_DESIGNS designs in $((t1 - t0))s wall ($(date -Is))"
