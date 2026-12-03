# Shared config + env for the A100-vs-V100 no-MSA fold bake-off.
# Both bakeoff_fold_a100.sbatch and bakeoff_fold_v100.sbatch `source` this file, so you edit
# ONE place. Mirrors handoff_rfd4_controller.sbatch's environment (same venv + tool paths).
#
# The experiment: fold ONE fixed set of design sequences (pulled verbatim from a completed
# MSA-on run so it's "the same design challenge") with MSA OFF, once on an A100 and once on a
# V100, into separate output dirs. Then compare wall time, GPU-hours, and fold stats.

# ========================= EDIT THIS ONE LINE BEFORE SUBMITTING =========================
# The completed MSA-on 8UDZ run to pull folded sequences from. Find its run id (rid) with:
#   ls -dt /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff/pilot/rfd4/*/ | head
# then confirm it's the 8UDZ canary (its fold_chunks/round_1/ must exist):
#   ls <that dir>/fold_chunks/round_1/ | head
SRC_RID="PUT_8UDZ_RID_HERE"
# ========================================================================================

N_DESIGNS="${N_DESIGNS:-24}"   # designs folded on EACH GPU (identical set). ~1-3 min/fold no-MSA.

TGEN=/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff
REPO="$HOME/episcaf-advisor"
SRC_RUN="$TGEN/pilot/rfd4/$SRC_RID"
BAKE="$TGEN/pilot/rfd4/_bakeoff_8udz_nomsa"

source "$HOME/RFD4-Proteina/.venv/bin/activate"
export EPISCAF_COLABFOLD="$TGEN/tools/localcolabfold/colabfold-conda/bin/colabfold_batch"
export EPISCAF_AF2_DATA="$TGEN/tools/localcolabfold/colabfold"
export EPISCAF_USE_MSA=0        # the whole point: --msa-mode single_sequence (no remote MMseqs2)
export PYTHONPATH="$REPO:${PYTHONPATH:-}"
