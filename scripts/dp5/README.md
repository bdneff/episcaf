# DP5 Round-1 RFD4 Generation & Clash Pre-Filter (Gemini)

Standalone, resumable Gemini SLURM pipeline for running MSA-free Round-1 `rfd4-generate` waves and CPU clash pre-filtering across `DP5_epiScafTasks.csv`.

## Quick Start on Gemini

From the repository root on Gemini (`gemini-login1` or `gemini-data1`):

```bash
git pull origin rfd4-engine

# Optional 2-task canary first (1 AOM polyclonal task + 1 AF mAb task, ~20 min):
DP5_SMOKE=1 sbatch scripts/dp5/launch_dp5_round1.sbatch

# Launch the full breadth-first Round-1 campaign across all pending tasks:
sbatch scripts/dp5/launch_dp5_round1.sbatch
```

Check progress anytime (from a node mounting `/tgen_labs`, or via `srun -p compute python scripts/dp5/status.py`):

```bash
python scripts/dp5/status.py
```

## Task Manifest & Status on Gemini

Every task output folder under `$WS/dp5_rfd4/runs/` is keyed by `(PDB, epitope, clashFilterToUse)` rather than CSV row number, and tasks execute in priority order (`polyclonal_responses` -> `mAb_scaffolding` -> `mAb_epitope_mapping` -> `mAb_scaffolding_dropIslands`).

The trimmed 1,021-row `data/dp5/DP5_epiScafTasks.csv` is committed on `rfd4-engine`. All 280 `polyclonal_responses` Round-1 tasks have completed on Gemini (`152,816` designs generated, `76,033` passing).

If you ever need to override the committed manifest on the cluster:
1. Place the updated CSV at `/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff/dp5_rfd4/DP5_epiScafTasks.csv` (which `launch_dp5_round1.sbatch` prefers automatically over `data/dp5/DP5_epiScafTasks.csv`), or update `data/dp5/DP5_epiScafTasks.csv`.
2. Cancel any still-queued old array tasks (`scancel <OLD_ARRAY_JOB_ID>`) and run `sbatch scripts/dp5/launch_dp5_round1.sbatch`.
3. Completed tasks (with `_DONE.json`) are skipped automatically, and partially completed tasks resume from their finished `round_1_wave_*` folders on disk.

## Exporting Round-1 Results

Export task summaries, selected survivors, and full design tables to `$WS/dp5_rfd4/exports/<tag>/` using stdlib Python:

```bash
python3 scripts/dp5/export_round1.py --categories polyclonal_responses
```

## Deepening Easy Targets Later

By default, each task runs waves of `200` designs and stops once `200` clash-passing survivors (`AF <= 1` shadow clashing residue; `AOM <= 7.0` `s_p1_free`) are banked, up to `1,000` generated designs. To top easy targets up to `400` survivors (or `1,000` generated) while still waiting on AF2 compute:

```bash
DP5_TARGET_SURVIVORS=400 sbatch scripts/dp5/launch_dp5_round1.sbatch
```

## Dual Output Layout per Task (`$WS/dp5_rfd4/runs/<task_key>/`)

- `rfd4/round_1_wave_<w>/inference_samples/.../*_generated.cif`: native annotated RFD4-Proteina CIFs (ready for our Python/GCP engine and Round-2 partial diffusion).
- `tamarind_round1/config_epitope_scaffold_0_model_<k>.pdb`: single-chain (`A`, `1..103`) PDBs matching `tamarind.R` Appendix A.
- `tamarind_round1/rfd4_designs.csv`: `k,design_id,sequence,motif_residue_map`.
- `tamarind_round1/backbone_clash_filter.csv`: per-design clash scores (`af_clashes_shadow`, `af_clashes_strict`, `aom_s_p1_free`, `aom_r_sum_free`), pass flags, and `selected_for_af2`.
- `af2_selection_R1.csv` & `af2_round1_candidates.fasta`: top clash-passing survivors ready for ColabFold / Tamarind AF2.
- `_DONE.json`: atomic completion receipt.
