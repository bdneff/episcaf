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
| 2026-12-02 | `593cb7c`→`52b2e1d` | *(Gemini engine checkout only)* `rfd4/campaign.py`, `rfd4/config.py`, `rfd4/slurm.py` (new), `rfd4/fold_task.py` (new), `rfd4/topology.py`, `handoff_rfd4_job.py`, `handoff_rfd4_controller.sbatch` (new), `gcloud/pilot_worker.py` | **The RFD4 controller** (`mode="slurm"`): folds run as short gpu:1 SLURM arrays driven by a CPU controller instead of one 4-GPU/12h job. Also: fold only clash-passing backbones. **Needs the worker to pick up the new default `EPISCAF_SBATCH` (controller sbatch) — restart the worker or wait a tick.** No Cloud Run effect. |

Doc-only commits since the last deploy (`b298cf1`, `c9874e6`, `7634cfd`, `00060fc`, `eeb3a08`,
`07e3b17`, and the PLATFORM.md half of `7c8b34d`) touch `*.md` reference files only — they ride along
in the deploy but change no served behavior, so they don't need their own row.

**Controller prerequisites to verify on Gemini before the full benchmark (a 1-epitope smoke reveals all):**
- The **`compute` partition must mount `/tgen_labs`** — the controller writes the run dir under `$WS`
  there. If it doesn't, pick a CPU partition that does (or the data-mover), via `EPISCAF_SBATCH`'s
  partition.
- **`axshort` admits gpu:1 jobs** (the gen job + fold array) and **`compute` admits a ~36h CPU job**.
- The worker picks up the new default `EPISCAF_SBATCH` on its next tick (fresh process per tick) — make
  sure `worker.env` doesn't pin `EPISCAF_SBATCH` to the old `handoff_rfd4.sbatch`.
- MSA locality: if `$EPISCAF_AF2_DATA` is the public server, add the MSA precompute pre-stage (Phase C)
  before scaling to 24×300; keep `array_concurrency_cap` modest until then.

**On deploy:** after `deploy.sh` succeeds, update "Last deploy" to today + the new HEAD short-SHA, and
delete the table rows. This file lives at the repo root (not `docs/`), so it is never served by the site.
