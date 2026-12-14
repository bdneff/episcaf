# Deploy pending

Changes that are **pushed to `main` but not yet live** on the Cloud Run pilot.
Clear the list (delete the rows, keep the header + the two notes) right after a successful
`episcaf_service/gcloud/deploy.sh`.

Last deploy: **2026-12-01 eve** — through `40983d3` (made the batch-submit page + the 24-epitope
benchmark live). Plan change 2026-12-02: the overnight benchmark is being **cancelled and resubmitted
at John's ~300-scaffold scale under the new fold-array controller** (see `RFD4_CONTROLLER_REDESIGN.md`).
So these changes deploy **together, once the controller lands** — not mid-run.

**Two deploy targets** (not just Cloud Run):
- **Cloud Run** (`deploy.sh`) — serves `docs/` + the FastAPI pilot service (`pilot.py`, `cloud.py`).
- **Gemini engine checkout** — the code the compute job actually runs (`episcaf_service/rfd4/*`,
  `handoff_rfd4.sbatch`). Needs a `git pull` on the cluster-side checkout the data-mover worker uses;
  `deploy.sh` does **not** cover this. Engine-only commits below are tagged *(Gemini)*.

| Pushed | Commit | Changes | User-facing effect |
|--------|--------|---------|--------------------|
| 2026-12-02 | `9b5bdbf` | `docs/pilot.js` | Submit errors show the real server reason (flattened FastAPI 422) instead of the generic "pilot request failed" — this is what blocked the testers |
| 2026-12-02 | `3066e98` | `docs/scaffold.html` | Scaffold page is upload-only; the example complexes (which 422'd on launch) are gone |
| 2026-12-02 | `878d814` | `docs/growpatch_tool.html` | Nav tab stays labeled "Results" (was flipping to "My runs" when signed in) |
| 2026-12-02 | `373f335` | `docs/results.html`, `docs/batch.html`, `episcaf_service/pilot.py`, `episcaf_service/cloud.py` | Batch submissions collapse into one expandable "Batch N · K runs" row in My runs (shared `batch_id`). Backend persists `batch_id` on the record |
| 2026-12-02 | `7c8b34d` | `docs/designview.js` | Design viewer splits the epitope into two toggles — Epitope (native) red + Epitope (scaffold) magenta — so both overlay to show how well the design reproduces the native placement |
| 2026-12-02 | `593cb7c` | `episcaf_service/rfd4/campaign.py` *(Gemini)*, `rfd4/config.py` *(Gemini)*, `pilot.py`, `docs/batch.html`, `docs/scaffold.html`, `docs/growpatch_tool.html` | Epitope-chain-only RFD4 input (fixes the 4XAK-class nonstandard-atom crash + matches John's single-chain convention); scaffold cap raised 128→320 for John's §6 ~300 scale (batch default now 300) |
| 2026-12-02 | `593cb7c`→`52b2e1d` | *(Gemini engine checkout only)* `rfd4/campaign.py`, `rfd4/config.py`, `rfd4/slurm.py` (new), `rfd4/fold_task.py` (new), `rfd4/topology.py`, `handoff_rfd4_job.py`, `handoff_rfd4_controller.sbatch` (new), `gcloud/pilot_worker.py` | **The RFD4 controller** (`mode="slurm"`): folds run as short gpu:1 SLURM arrays driven by a CPU controller instead of one 4-GPU/12h job. Also: fold only clash-passing backbones. **Needs the worker to pick up the new default `EPISCAF_SBATCH` (controller sbatch) — restart the worker or wait a tick.** No Cloud Run effect. **VALIDATED 2026-12-03 on the 8UDZ canary: 300/300 scored, 34 pass, 0 timeouts, published to My runs.** |
| 2026-12-03 | `a996305` *(Gemini)* | `rfd4/config.py` | `fold_chunk_size` 8→4: keeps a fold-array task well under the 2h axshort wall over the multi-day 24-epitope run (canary chunk-of-8 hit 1:15; MSA throttles at the ~8-GPU account cap). Engine-only `git pull`; no Cloud Run effect. |
| 2026-12-03 | `1cc49f6` *(Gemini)* | `handoff_rfd4_controller.sbatch` | Controller walltime 36h→**14d** (compute partition max). A 24-epitope batch shares the ~8-GPU cap + loses to other users' priority (effective ~2-8 wide), so it drains over ~6-13 days; the controller must outlive that (no resume-on-timeout). Engine-only `git pull`; no Cloud Run effect. |
| 2026-12-03 | *(Cloud Run)* | `docs/results.html` | Batch child runs in My runs now read as a clear nested group — row tint + `└─` tree connector + deeper indent — so they're visually distinct from standalone runs. |
| 2026-12-03 | *(Gemini)* | `rfd4/fold.py`, `rfd4/fold_task.py`, `handoff_rfd4_job.py`, `handoff_rfd4_controller.sbatch` | **Production fold config for the 24 benchmark: no-MSA, batched, V100.** `fold.ColabFoldAF2.predict_many` folds a whole chunk in ONE colabfold call (amortizes the per-design JIT compile — ~4-5x; fold_task uses it with a per-design fallback on a batch crash). New fold-routing env knobs read in `handoff_rfd4_job`: `EPISCAF_FOLD_PARTITION`/`_QOS`/`_GRES`/`_CHUNK`. Controller sbatch now sets `EPISCAF_USE_MSA=0`, folds→`gpu-v100`/`vshort`, `EPISCAF_FOLD_CHUNK=40`; **generation stays on gpu-a100/axshort**. Decided after the A100-vs-V100 bake-off (V100 ties A100 for these small folds, shorter queue). Engine-only `git pull`; no Cloud Run effect. Tests: `tests/test_rfd4_fold_task.py` updated (4/4). |
| 2026-12-03 | *(Gemini)* | `rfd4/fold.py`, `rfd4/fold_task.py`, `handoff_rfd4_job.py` | **No-MSA / single-sequence folding wired.** `EPISCAF_USE_MSA=0` in the controller sbatch → `colabfold_batch --msa-mode single_sequence` (kills the remote-MMseqs2 bottleneck; ~week → ~1–2 days for the 24). Default unset = MSA on, so the benchmark stays one-to-one with John. The measured MSA bottleneck (~10 min/fold, ~90% MSA) makes MSA-on infeasible at library scale (2k epitopes), so no-MSA is the production path. Engine-only `git pull`; no Cloud Run effect. A no-MSA run is a deliberate pull + resubmit — does NOT affect the running MSA-on batch. **[SUPERSEDED 2026-12-09: the 24-epitope MSA ablation showed single-sequence folding drops pass rate from 9/24 to 5/23 and collapses MSA-dependent targets, so MSA must stay enabled in production.]** |
| 2026-12-14 | *(Gemini)* | `rfd4/{config,score,clash,rounds,campaign}.py` | Synced RFD4 engine to John's locked V7.RA / V7.AOM presets (commit `d8c0594`): epitope RMSD target 0.6 A, noise 0.5/0.8, top-10 median + Round-2 futility stopping, reservoir + mixed seeded rounds, V7.AOM rank-pool & soft clash gate, `--scale {pilot,v7,v7aom}`. Engine-only `git pull`; no Cloud Run effect. |
| 2026-12-14 | *(Gemini)* | `episcaf_analysis/aomclash/{aomclash_model.pkl,features.py,score.py}`, `rfd4/{clash,campaign}.py` | Wired John's trained canonical-frame `aomclash_model.pkl` (predicted shadow clash count, `aom_clashes`) for all no-antibody and `V7.AOM` runs: activates AOM rank-pool prefilter + 3x first wave when `not antibody_chains` (fixing pilot bypass + `None->0` rank promotion) and sets `composite=None` with a warning on AOM failure (fixing silent zero-clash `+2.0` bonus). Engine-only `git pull`; no Cloud Run effect. |

Doc-only commits since the last deploy (`b298cf1`, `c9874e6`, `7634cfd`, `00060fc`, `eeb3a08`,
`07e3b17`, and the PLATFORM.md half of `7c8b34d`) touch `*.md` reference files only — they ride along
in the deploy but change no served behavior, so they don't need their own row.

**Controller prerequisites — ALL CONFIRMED on the 8UDZ canary (2026-12-03):**
- ✓ `compute` mounts `/tgen_labs` (controller wrote the run dir; inbox workdir under `$HOME`).
- ✓ `axshort` admits the gpu:1 gen job + fold array; `compute` ran the ~4.6h CPU controller fine.
- ✓ Worker picked up the controller sbatch and auto-published `terminal.json` → My runs.
- MSA stayed **remote** (public MMseqs2) and worked: `MaxGRESPerAccount` caps concurrency to ~8 GPUs
  whether 1 or 24 campaigns, so the public server saw only ~8 simultaneous MSAs even at the canary's
  peak (slowest chunk 1:15, 0 timeouts). **Phase C (local MSA) NOT needed for the 24×300 run.** Future
  lever instead: single-sequence folding (`--msa-mode single_sequence`), A/B'd vs MSA-on on the
  ground-truth `is_pass` set — see the controller-redesign memory.

**[SUPERSEDED 2026-12-09 (MSA required in production):]** The rounds-matched 24-epitope MSA ablation (`results/rfd4_gemini_vs_tamarind.tex`) proved that single-sequence folding (`EPISCAF_USE_MSA=0`) drops the pass rate from `9/24` (MSA-on) to `5/23` and collapses MSA-dependent targets (`11HK`, `5VIG`, `9NCD`) to composite `~0.7`. MSA must remain enabled for production AF2 scoring.

**On deploy:** after `deploy.sh` succeeds, update "Last deploy" to today + the new HEAD short-SHA, and
delete the table rows. This file lives at the repo root (not `docs/`), so it is never served by the site.
