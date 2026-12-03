#!/bin/bash
# The RFD4-scaffold CONTROLLER job (execution=slurm). The data-mover worker sbatches this (one per
# request) with the worker inbox as SLURM_SUBMIT_DIR. Unlike handoff_rfd4.sbatch, this holds NO GPU: it
# runs on a CPU slot and submits short child jobs for the GPU work — a gpu:1 rfd4-generate job per wave,
# then a gpu:1 FOLD ARRAY (one task per chunk of designs) that backfills across the cluster — and does
# clash-filtering / scoring / selection itself. See docs/RFD4_CONTROLLER_REDESIGN.md.
#
#SBATCH --job-name=episcaf-rfd4-ctl
#SBATCH --partition=compute       # CPU only; the controller holds no GPU (children request gpu:1)
#SBATCH --cpus-per-task=2         # keep the footprint small so it BACKFILLS into compute gaps and
#SBATCH --mem=8G                  # starts fast — it mostly sleeps polling; scoring is light numpy.
                                  # (A fat 16-core/32G reservation parked this job ~11h on a busy
                                  # partition — the whole point is short waits, so stay small.)
#SBATCH --time=14-00:00:00        # the compute partition MAX; cheap because the controller mostly sleeps
                                  # polling child jobs. A big batch shares the ~8-GPU account cap AND
                                  # competes with other users, so effective width is ~2-8 GPUs — one
                                  # campaign's folds can take many days to drain (24-epitope panel ≈ 13k
                                  # folds; ~6-7 days at 8-wide, ~13 days at 2-wide). The controller must
                                  # outlive that or it times out mid-run (no resume-on-timeout yet), so
                                  # max out the walltime. See docs/GEMINI_COMPUTE.md §5 (walltime trap).
#SBATCH --no-requeue
#SBATCH --open-mode=append
set -euo pipefail
umask 077

TGEN=/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff
source "$HOME/RFD4-Proteina/.venv/bin/activate"
export HF_HOME="$TGEN/weights/huggingface"
export TORCH_COMPILE_CACHE_BLOB="$TGEN/weights/rfd4_compile_cache.blob"
export EPISCAF_COLABFOLD="$TGEN/tools/localcolabfold/colabfold-conda/bin/colabfold_batch"
export EPISCAF_AF2_DATA="$TGEN/tools/localcolabfold/colabfold"
export EPISCAF_RFD4_CMD="rfd4-generate"
# Child jobs inherit this environment (sbatch --export=ALL default), so the venv + EPISCAF_* tool paths
# carry through to the gpu-a100 generation/fold tasks with no per-child env setup. $HOME and $TGEN are
# shared (NFS/tgen_labs) so the venv + weights resolve on the gpu nodes too.
export EPISCAF_EXECUTION="slurm"
# --- production fold config (2026-12-03): no-MSA, batched, on V100 ---
export EPISCAF_USE_MSA=0                 # single_sequence folding (no remote MMseqs2) — the prod path
export EPISCAF_FOLD_PARTITION=gpu-v100   # V100 ties A100 for these small folds but has a shorter queue
export EPISCAF_FOLD_QOS=vshort           # V100 short QOS (1-day wall); fold tasks request 2h
export EPISCAF_FOLD_CHUNK=40             # designs per fold task — batched into one colabfold call, so a
                                         # bigger chunk amortizes the one-time JIT compile over more folds
# Generation stays on the gpu-a100/axshort defaults (RFD4-Proteina V100 compat unverified; 1 job/wave).
# Child fold-array tasks run `python -m episcaf_service.rfd4.fold_task` with a different cwd (they
# inherit this env, not this cwd), so put the engine checkout on PYTHONPATH for them to import it.
export PYTHONPATH="$HOME/episcaf-advisor:${PYTHONPATH:-}"

cd "$HOME/episcaf-advisor"
exec python -m episcaf_service.handoff_rfd4_job
