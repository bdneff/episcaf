"""DP5 Round-1 RFD4 backbone generation and clash pre-filtering for Gemini.

Stages MSA-free Round-1 `rfd4-generate` waves + CPU clash gating (`AF <= 1` shadow clashing residue
for known-antibody rows; `AOM <= 7.0` carved occupancy `s_p1_free` for antibody-blind `growPatch`
rows), keyed deterministically by `(PDB, epitope, clashFilterToUse)` so manifests can be swapped
from the 1,633-row draft CSV to John Altin's trimmed 1,021-row CSV mid-run without redoing completed
targets.

Each task dual-saves:
  1. Native RFD4-Proteina `*_generated.cif` outputs (for Python/GCP folding and partial diffusion).
  2. `tamarind.R` Appendix-A Round-1 artifacts (`config_epitope_scaffold_0_model_<k>.pdb`,
     `rfd4_designs.csv`, `backbone_clash_filter.csv`, `af2_selection_R1.csv`, and
     `af2_round1_candidates.fasta`).
"""
