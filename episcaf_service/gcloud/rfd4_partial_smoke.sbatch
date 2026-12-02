#!/bin/bash
# Phase-3 smoke: prove RFD4-Proteina partial diffusion (the round-loop child step) runs on a Gemini
# GPU node. Self-contained: it first generates one de-novo design, then RE-NOISES that design in place
# with generation.args.partial_trajectory_fraction_steps -- the exact call generate.partial_diffusion_argv
# makes. See episcaf_service/gcloud/rfd4_setup.md. Brandon submits this; it touches nothing in the pilot.
#
# EDIT the two marked lines below (partition/account, and the venv path OR the SIF path), then:
#   sbatch episcaf_service/gcloud/rfd4_partial_smoke.sbatch
#
#SBATCH --job-name=rfd4-partial-smoke
#SBATCH --partition=gpu-a100        # <-- confirm Gemini GPU partition
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --output=rfd4_partial_smoke_%j.log
set -euo pipefail
umask 077

nvidia-smi || true
OUT="$SLURM_SUBMIT_DIR/runs/rfd4_partial_smoke_$SLURM_JOB_ID"
mkdir -p "$OUT"

# ---- Route A (native venv): activate it, run from the RFD4-Proteina checkout ----
RFD4_REPO="$HOME/RFD4-Proteina"          # <-- set to your checkout
source "$RFD4_REPO/.venv/bin/activate"
cd "$RFD4_REPO"

# 1. de-novo: generate one annotated design to re-noise (same bundled example as rfd4_smoke.sbatch).
# NOTE: `input:` must be ABSOLUTE — RFD4 resolves it relative to the spec file's dir ($OUT), not the repo.
cat > "$OUT/smoke_binder.yaml" <<YAML
binder:
  input: $RFD4_REPO/docs/examples/inputs/5o45_cropped.cif.zst
  contig: "50-120, /0, A17-131"
  conditions: {C_CRDGRP: {1: [{select: "sel('A/*/*/[N,CA,C,O]')"}]},
               C_SEQ: {true: [{select: "sel('A')"}]}}
YAML
rfd4-generate inference_experiment=quickstart inputs="$OUT/smoke_binder.yaml" \
    hf_ckpt_path=nvidia/RFD4-Proteina out_dir="$OUT/denovo"

# 2. find the generated (annotated) CIF to re-noise
PARENT="$(find "$OUT/denovo" -name '*_generated.cif' | head -1)"
echo "parent CIF = ${PARENT:-<none found>}"
test -n "$PARENT" || { echo "FAIL: no *_generated.cif from the de-novo step"; exit 1; }

# 3. partial diffusion: re-noise the parent in place (input_as_annotated_cif re-applies its conditions)
cat > "$OUT/refine.yaml" <<YAML
refine:
  input: $PARENT
  input_as_annotated_cif: true
YAML
rfd4-generate inference_experiment=quickstart inputs="$OUT/refine.yaml" \
    generation.args.partial_trajectory_fraction_steps=0.3 \
    num_replicates=2 hf_ckpt_path=nvidia/RFD4-Proteina out_dir="$OUT/refine"

# ---- Route B (Apptainer SIF): comment out the two rfd4-generate lines above and use the SIF form,
#      e.g.  apptainer run --nv -v "${HF_HOME:-$HOME/.cache/huggingface}:/opt/rfd4/cache/huggingface" \
#                 "$HOME/.episcaf-pilot/rfd4-proteina-cu13.sif" rfd4-generate <same args> ----

echo "=== partial-diffusion output ==="
find "$OUT/refine" -maxdepth 3 -name '*_generated.cif' | head -40
echo "PARTIAL SMOKE OK if a *_generated.cif is listed above (a re-noised child of the de-novo design)."
