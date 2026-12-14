# episcaf platform map — pages, features, endpoints, flow

**Keep this current.** Update it in the same change whenever a page, link, endpoint, feature, or the
engine changes. It's the single source of truth for *what the platform is and where things live*.

_Last updated: 2026-12-14 (RFD4 engine live; AOMclash no-antibody term wired into the composite; scaffold-count knob in the submit UI; cloud-lysozyme backend removed; scaffold.html upload-only; `pilot.js` surfaces the real server error; **the CPU controller + gpu:1 fold-array execution path (`mode="slurm"`) is built and unit-tested — see §6 Execution topology; scaffold cap raised to 320 for John's §6 ~300 scale; RFD4 input is now epitope-chain-only (4XAK fix); v7 parity sync: `V7_RA` / `V7_AOM` presets matching John's commit `d8c0594` with `t = 0.6 A`, noise `0.5/0.8`, top-10 median + Round-2 futility stopping, reservoir + mixed seeded rounds, `--scale {pilot,v7,v7aom}`**)._

---

## 1. What it is, in one paragraph

episcaf designs protein scaffolds that present a target **epitope** the way it sits natively, then
scores the designs. A user uploads a structure, picks an epitope by one of **two avenues**, clicks
submit, and a GPU campaign runs on the lab's Gemini cluster and returns designs **ranked by a
composite score** in **My runs**. Two layers: a static **`docs/` UI** and a FastAPI backend
(`episcaf_service/`) deployed on Cloud Run; the heavy GPU work runs on Gemini, fired by a data-mover
worker that polls the request bucket.

## 2. The two design avenues (same engine underneath)

| Avenue | Page | How the epitope is chosen | Clash scoring |
|---|---|---|---|
| **Find antibody contacts** | `scaffold.html` | Upload a complex → auto-detect antibody (`/inspect`) **or** mark antibody chains/residues manually → residues within the contact cutoff (4 Å) become the epitope (computed in-browser) | real Fab clash count (strict + §3.3 shadow), against the declared or auto-detected antibody |
| **Find candidate regions** | `growpatch_tool.html` | Upload a lone antigen → growPatch enumerates candidate surface patches (optionally DiscoTope-ranked) → pick regions | no antibody → **AOMclash** predicted shadow clash count (`aom_clashes` via John's trained `aomclash_model.pkl`, plus raw `aom_s_p1_free`), live in the backbone rank-pool prefilter and composite |

Both build an epitope islands string (e.g. `A:205-216;A:278-292`) and submit it to the **same RFD4
engine**: RFD4-Proteina → clash pre-filter → AF2 (ColabFold) → composite → ranked CSV + design PDBs.

## 3. Pages (`docs/`)

| Page | H1 | Purpose | Links out to |
|---|---|---|---|
| `home.html` | Epitope scaffolds… | Landing. Two CTAs: **Find antibody contacts → `scaffold.html`**, **candidate regions → `growpatch_tool.html`** | scaffold, growpatch_tool |
| `scaffold.html` | Configure scaffold design | **Antibody-contacts avenue. Upload-only** (no example complexes — launching an example sent an empty structure and 422'd). Upload + 3D viewer + sequence panel; auto-detect (`/inspect`) or manual antibody chain/residue selection; in-browser contact epitope with adjustable **cutoff** + **gap-fill** controls; **Run on Gemini** (token sign-in + submit to RFD4 pilot). Also a local "simulate / prepare inputs" path when connected to the local staging server. | growpatch_tool (candidate regions), results.html#myruns |
| `growpatch_tool.html` | Find candidate regions | **growPatch avenue.** Upload lone antigen → enumerate candidate patches (DiscoTope-rankable) → pick regions (each checked candidate shows as a
removable cell in the "Prepare scaffold-design inputs" box) → review → **launch to the RFD4 pilot**. (`?route=antibody` is a legacy simplified antibody flow — superseded by scaffold.html for the entry links.) | scaffold.html, results.html#myruns |
| `results.html` | Results | **My runs** (token sign-in → live run list with status pills; a batch submit's runs — those sharing a `batch_id` — collapse into one expandable **"Batch N · K runs"** row, number derived per user from submission order) + a results viewer: loads a run's ranked CSV, sortable/filterable table, downloads designs.zip + CSV. For an RFD4 run, **clicking a design row** lazy-fetches + unzips designs.zip (JSZip) and opens a docked **3D structure viewer** (`designview.js`: 3Dmol, scaffold / native / epitope-on-scaffold (magenta) / epitope-on-native (red) / antibody / steric-clash / AOM toggles, pan pad). | growpatch_tool |
| `methods.html` | Methods | Docs / methods writeup. | aomclash, growpatch_tool |
| `pipeline.html` | Design workflow | Pipeline blueprint. | aomclash |
| `aomclash.html` | AOMclash | Explains AOMclash (predicted antibody obstruction). | scaffold.html |

Shared helpers: **`pilot.js`** (`pilotRequest`, `pilotSession` — token auth + My-runs refresh; used by
scaffold.html, growpatch_tool.html, results.html). `site.css` (styles).

## 4. Navigation flow

```
home.html ─┬─► scaffold.html  (antibody contacts) ─┐
           └─► growpatch_tool.html (candidate regions) ─┤──► Launch on Gemini
                                                        │       (POST /pilot/reviews → /pilot/runs)
                                                        └──► results.html?run=<id>  (My runs: status → download)
```

## 5. Backend endpoints (`episcaf_service/`)

**Public / local staging server** (`app.py`; also `scripts/growpatch_serve.py` for pure-local dev):
`GET /health`, `GET /reference.pdb`, `POST /inspect` (antibody/complex detection → `detect_complex`),
`POST /enumerate` (growPatch candidates), `POST /prepare|/stage|/submit`, `GET /status/{id}`,
`GET /results/{id}` — the local "stage inputs then run on the cluster yourself" path (scaffold.html's
simulate/prepare flow uses `/submit`).

**Private pilot** (`pilot.py`, prefix `/pilot`, token-gated via cookie):
`POST /session` / `DELETE /session` (sign in/out), `POST /enumerate`, `POST /reviews` (stage a run →
`cloud.review`), `POST /runs/{rid}` (launch → `cloud.launch`), `GET /runs` (My runs), `GET /runs/{rid}`
(status), `GET /runs/{rid}/results` (ranked CSV), `GET /runs/{rid}/designs.zip`, `GET /runs/{rid}/request.zip`.

Pilot modes (`EPISCAF_PILOT_MODE`): `manual-gemini` (**the RFD4 pilot** — any antigen+epitope → Gemini);
`gemini-lysozyme`/`manual-review` (local dev / lab review); `staging`/`simulated` (local/dev).

## 6. RFD4 engine (`episcaf_service/rfd4/`) — runs on Gemini

Port of John Altin's RFD4 pipeline (see `~/Downloads/RFD4_pipeline_description.pdf`). Modules:
`config` (tunable dials; composite is Brandon's), `topology` (islands → 103-mer layout), `geom`
(Kabsch), `clash` (strict + §3.3 shadow + AOMclash rank-pool prefilter and predicted shadow clashes via `aomclash_model.pkl`), `score` (4 metrics + composite),
`generate` (antigen+islands → RFD4 YAML spec; PDB→CIF via atomworks), `fold` (pluggable
**structure-prediction step**; AF2/ColabFold now, AF3/Boltz later), `read` (RFD4 annotated-CIF + PDB
readers), `timing` (per-stage wall-clock → GPU-hours per task type), `viewer` (per design: align the
AF2 model onto the native epitope frame → scaffold PDB + config JSON, with one shared `native.pdb`
(antigen + antibody, Fab auto-detected by contact) → `viewer/` in designs.zip; epitope RMSD reproduces
the CSV's), `campaign` (orchestrate single-pass → ranked `final_results.csv` + `designs.zip` +
`timings.json` + `viewer/`).

**Viewer — two display protocols** (keyed on whether the submitted structure had an antibody, i.e.
`cfg.antibodyChains` non-empty): **antibody present** → shows native antigen (grey) + Fab (blue) +
steric clashes; AOM mesh hidden (there's a real partner). **No antibody** (growPatch / lone antigen) →
shows native antigen (grey) + the **AOM occupancy mesh on by default** (the accessibility surrogate),
projected ~12 Å off the epitope onto the solvent face (outward from the design body), *not* centered on
the epitope; Fab/clash layers hidden. `designview.js` sets the layer defaults + which pills are shown
per case; `viewer.py` places `aomCenter` accordingly. The shared `native.pdb` **is packed into
`designs.zip`** (campaign zip step) — without it the grey native layer can't render. The **epitope is
two independent layers**: on the native antigen (red, the convention in every other viewer) and as it
came out on the design scaffold (magenta `#bd1f8a`); both default on, so the red/magenta pair overlays
to show how closely the designed epitope reproduces the native placement.

**Request lifecycle:** web `POST /pilot/reviews` → `cloud.review` stages a bundle (antigen upload +
epitope regions + `workflow=rfd4-scaffold-v1`) → data-mover worker (`gcloud/pilot_worker.py`) polls,
fetches, `sbatch`es the job → `handoff_rfd4_job.py` runs `campaign` → writes
`retained.csv`/`designs.zip`/`terminal.json` → worker publishes to the result bucket → My runs.

**Execution topology (`config.ExecutionConfig.mode`):** the worker's default job is now the **CPU
controller** `handoff_rfd4_controller.sbatch` (`compute` partition, no GPU, `EPISCAF_EXECUTION=slurm`).
It runs the round loop but delegates GPU work to short child jobs it submits with nested `sbatch` and
polls (`rfd4/slurm.py`): a **gpu:1 generation** job per wave, then a **gpu:1 fold SLURM array** (one
task per chunk of designs via `rfd4/fold_task.py`, backfilling across the cluster on the `axshort`
QOS), with clash-filter / scoring / selection on the controller. No 4-GPU reservation, no 12h GPU
hold — the fold spreads wide and short. The old single in-process GPU job (`handoff_rfd4.sbatch`,
`mode="inprocess"`, folds serially across `fold_workers` GPUs in one job) remains as the fallback
(set `EPISCAF_SBATCH` back to it). Both run the identical round loop + scoring + output files; only
where generation/folding execute differs. Design note: `RFD4_CONTROLLER_REDESIGN.md`.

**Where outputs and logs go (per run `<rid>`, Slurm job `<jobid>`):** three places, by design —
- **Job log (the traceback when a run FAILs):** `~/.episcaf-pilot/inbox/<rid>/slurm-<jobid>.out` **on
  the cluster**. The worker `sbatch`es with `cwd` = the run's inbox dir (`pilot_worker.py` ~L165), so
  Slurm's default `slurm-%j.out` (stdout+stderr, `--open-mode=append`) lands there. The handoff job's
  Python errors — e.g. a bad epitope/antigen — surface here. Don't know the `<rid>`? `find ~ -name
  'slurm-<jobid>.out'`. (`sacct -j <jobid> -o State,ExitCode,Elapsed,MaxRSS` first tells crash vs OOM
  vs timeout; `ExitCode 1:0` + tiny `Elapsed` = an early Python crash, read the log.)
- **Engine artifacts (full + partial, even on failure):** `$WS/pilot/rfd4/<rid>/` on `/tgen_labs`
  (`$WS=/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff`). Holds `final_results.csv`,
  `designs.zip`, `terminal.json`, `campaign.json`, `timings.json`, and (round loop)
  `final_summary.csv` / `rounds_summary.csv` / `af2_selection_R<k>.csv`. `/tgen_labs` is **not** on the
  login node — read it from an `srun … --pty bash` shell.
- **What the platform serves (My runs / Results tab):** the result bucket `gs://episcaf-results-<projnum>/<rid>/`
  — `terminal.json` (final, immutable), `status.json` (mutable, rewritten each worker poll:
  submitted→queued→running), `designs.zip`, `retained.csv`. The worker copies the inbox files here;
  the web app only ever reads this bucket.

**Cancel a run:** results.html shows a **Cancel run** button on an in-flight Gemini run →
`POST /pilot/runs/{rid}/cancel` → `cloud.cancel` drops a `cancel.json` marker in the request bucket
(`inbox/<owner>/<rid>/`, the only bucket the web account can write). The data-mover worker reads it,
runs `scancel`, and writes a **`canceled`** terminal. A **manual `scancel` on Gemini** reaches the same
state: the worker maps the `CANCELLED`/`REVOKED` Slurm states to `canceled` (no longer lumped into
`failed`). results.html renders a `canceled` status pill; the optimistic in-between stage is `canceling`.

**Multi-candidate fan-out (candidate-regions page):** picking several candidates submits **one job per
candidate** — `growpatch_tool.html` POSTs a separate `/pilot/reviews` + `/pilot/runs` for each region
(single-region each, same `num_scaffolds`), so N candidates × M scaffolds = N independent runs in My
runs. Each job scaffolds one region (regions are not co-scaffolded into one design). The **scaffold
budget** (over-generate → backbone pre-filter → fold exactly N) applies per job; with an antibody the
backbone pre-filter counts real Fab clashes, otherwise it uses the AOMclash accessibility term.

**Scaffold-count budget (the user knob):** the submit UI asks for **N scaffolds** (`num_replicates` in
the request manifest; default **32**, UI cap **320** via `GenerationConfig.max_scaffolds`). N is the number carried into the
structure-prediction step (AF2, roughly 95% of run cost), *not* the number of RFD4 designs made. RFD4
generation is cheap, so backbone-clashing designs don't count against N: `campaign.run_campaign`
over-generates in waves (`wave_size`) applying the backbone pre-filter, until N clash-free backbones
exist or `max_generation_tries` (`1024` in pilot; `1000` in `V7_RA`, `300` in `V7_AOM`) is spent, then
`select_scaffolds` hands AF2 only clash-passing backbones up to N (never padding with clashing designs
if fewer than N pass within the try cap). So cost scales with N (AF2 runs), while
clash-filtering is free. `campaign.json` records `target_scaffolds` / `n_generated` /
`n_passed_prefilter` / `n_scored`; the two helpers are pure and unit-tested (`tests/test_rfd4_budget.py`).

**Benchmark (2026-11-25, 1× A100-40GB, 32 designs serial):** 85.8 min wall = 1.43 GPU-hr. Split:
**structure prediction 95.5%** (1.37 GPU-hr, 154 s/design mean, one 1064 s outlier), generation 3.6%
(one 188 s batched call), prefilter + scoring + startup <1%. Composite recomputes to the stored value
exactly on all 32 real rows (parity gate passed on real data). → fold is the whole cost and is
per-design independent, so the SLURM-array fan-out (§10) is the high-leverage parallelization.

## 7. Cluster / infra (Gemini)

- **compute**: where the CPU controller runs (`handoff_rfd4_controller.sbatch`, no GPU). **gpu-a100**:
  where the controller's child jobs run RFD4-Proteina + ColabFold (gpu:1 gen job + gpu:1 fold array on
  the `axshort` QOS). **data-mover** (`gemini-data1`): the worker (GCS + tgen_labs). **login**: no
  tgen_labs. Tools/weights on **tgen_labs** (`…/episcaf_v2_bneff/`), home is quota-bound. Setup:
  `episcaf_service/gcloud/rfd4_setup.md`.
- Worker: scrontab `worker.scrontab` → `run_worker.sh` → `pilot_worker.py tick` every 5 min;
  `EPISCAF_SBATCH` defaults to `handoff_rfd4_controller.sbatch` (set it to `handoff_rfd4.sbatch` to use
  the single in-process GPU job instead).

**Where a run's files land on Gemini** (per 32-hex run id `<rid>`; `$WS = /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff`):

| Path | Contents | Written by |
|---|---|---|
| `$WS/pilot/rfd4/<rid>/` | **Full durable outputs** (mode `0700`) — the authoritative copy to inspect: `antigen.pdb`, RFD4 raw designs, AF2/ColabFold models, `compact_antigen.pdb` (compact-input runs only), `final_results.csv`, `designs.zip`, **`viewer/`** (`native.pdb` + per-design `<id>.pdb`/`<id>.json`), `campaign.json`, `terminal.json` | compute job on gpu-a100 (`handoff_rfd4_job.execute`, out_dir = this dir) |
| `~/.episcaf-pilot/inbox/<rid>/` (shared home = `SLURM_SUBMIT_DIR`) | **Thin publish copies** the data-mover worker ships: `request.zip` (input), `progress.json` (live stage), `retained.csv`, `designs.zip`, `terminal.json` | worker stages the input; the compute job copies results back here |
| `gs://$EPISCAF_RESULT_BUCKET/<rid>/` | What **My runs** serves: `retained.csv`, `designs.zip`, `terminal.json` (uploaded **last** = fully-published marker) | worker `publish()` |
| `gs://$EPISCAF_REQUEST_BUCKET/inbox/<owner>/<rid>/reference.zip` | the staged request bundle | web `cloud.review` |

Shared (not per-run), under `$WS/`: `weights/huggingface` (`HF_HOME`), `weights/rfd4_compile_cache.blob`, `tools/localcolabfold/…` (ColabFold bin + data). Engine code the job runs: `~/episcaf-advisor`; RFD4 venv: `~/RFD4-Proteina/.venv`. The login node does **not** mount tgen_labs — the full `$WS/pilot/rfd4/<rid>/` tree is reachable from the gpu-a100 compute node (and the data-mover), not from login.

## 8. Deployment

- **Single Cloud Run service** (`episcaf-pilot`): in Cloud Shell, `cd ~/episcaf-manual-pilot && git
  pull --ff-only origin <branch> && bash episcaf_service/gcloud/deploy.sh`. Builds + deploys the one
  service (UI + backend). Safe to run while a Gemini job is in flight (different layer). **The pilot URL
  is the only entry point** — the former public `episcaf` landing service was retired (2026-11-24).
- **Worker (Gemini)**: `cd ~/episcaf-advisor && git pull --ff-only origin <branch>`; next scrontab tick
  uses it. Branch currently: `rfd4-engine`.

## 9. Current vs past/deprecated

**Current:** RFD4-Proteina → AF2 → composite engine (validated on Gemini); both avenues wired to
click-to-submit; scaffold.html is the antibody page; results.html shows the composite-ranked CSV.

**Removed (2026-11-30):** the Google Batch RFd3 demo backend (`cloud-lysozyme`) and the 3HFM-locked
RFd3 reference pilot — `cloud_backbones.py`, `reference.py`, `handoff_job.py`/`handoff.sbatch`, the GPU
`Dockerfile.backbones` + `build.yaml` + the Dockerfile `web-discotope` stage + `discotope_smoke.py`, and
the `cloud-batch` mode in `deploy.sh` — all deleted. The platform now serves only **manual-gemini**
(the live RFD4 pilot), plus the local **gemini-lysozyme** dev server and the **manual-review** flow.
`growpatch_tool.html?route=antibody` is superseded by scaffold.html for entry links; the public
`episcaf` landing service (mode=staging) is retired, so there is one URL. The RFd3→MPNN→AF3 manuscript
pipeline (`scripts/`, `episcaf_pipeline/`) is separate research code, not the web platform.

## 10. Known gaps / TODO

In-flight this round (engine done where noted; wiring outward):
- **Scaffold-count knob — DONE**: both submit pages (`scaffold.html`, `growpatch_tool.html`) show a
  **Number of scaffolds** input (default 32, max 320) in the pilot box; it posts as `num_scaffolds` and
  rides the request manifest as `num_replicates`, which the engine's `target_scaffolds`/budget routine
  consumes. Tested (`tests/test_rfd4_budget.py`).
- **AF2-fold parallelization / the controller — VALIDATED on Gemini (`mode="slurm"`, 8UDZ canary, 2026-12-03: 300/300 scored, 34 pass, 0 timeouts, published to My runs).**
  The CPU controller (`handoff_rfd4_controller.sbatch`) folds each round as a gpu:1 **SLURM array**
  (`rfd4/slurm.py` submits `--array`, `rfd4/fold_task.py` folds one chunk of designs per task), gathers
  + scores on the controller. Replaces the single-node in-job folding (`fold_workers`, still the
  `mode="inprocess"` fallback) with cross-cluster backfill. Unit-tested without a cluster
  (`tests/test_rfd4_slurm.py`, `test_rfd4_fold_task.py`, slurm-mode case in `test_rfd4_round_loop.py`).
  **Note:** `worker.scrontab` is currently paused until the Slurm `used_submit_jobs` requeue bug (`OPERATIONS.md` §8) is fixed. Memory `af2-parallelization-plan`,
  `rfd4-controller-redesign`; design note `docs/RFD4_CONTROLLER_REDESIGN.md`.
- **Step-aware status UX — VALIDATED on Gemini (8UDZ canary, 2026-12-03):** the campaign emits progress
  ("generating scaffolds" → "predicting structures k/N") via a `progress` callback; `handoff_rfd4_job`
  writes it to `inbox/progress.json`; the worker surfaces it as the My-runs stage while the job runs.
  results.html already renders `run.stage`. Engine + worker compile-clean; verified on live run.
- **Per-design viewer — DONE** (`rfd4/viewer.py` emits `viewer/` into designs.zip; `docs/designview.js`
  docked 3Dmol panel wired into results.html on row-click). Verified on the benchmark: epitope RMSD
  reproduces the CSV exactly, Fab auto-detected (L+H). Memory `results-viewer-plan`.

New, from John's updated spec (commit 9a38b52, §1.1/§1.4):
- **Antibody auto-detection — DONE (contact fallback)**: when `antibody_chains` is empty, the campaign
  detects the Fab from the complex (`viewer.detect_antibody_chains`: ≥10 heavy-atom pairs <4.5 Å of the
  epitope) and scores clashes against it; a true lone antigen detects nothing → no-antibody path. So
  scored clashes match the viewer. `tests/test_rfd4_viewer.py`. **Future:** SAbDab-annotation-first +
  the VL/VH partner rule + `require_antibody_detection` (needs the SAbDab table).
- **Compact input — DONE** (`generation.compact_input`, auto for multi-chain / high-resnum epitopes):
  `generate.write_compact_antigen` feeds RFD4 a single-chain antigen with the epitope renumbered from 1,
  gap 9 between islands; scoring still uses the original native (motif map remaps by order).
  `tests/test_rfd4_compact.py`.

Carried:
- **AOMclash no-antibody term — DONE**: when no Fab is detected (or `--scale v7aom`), the campaign uses John Altin's trained canonical-frame model (`episcaf_analysis/aomclash/aomclash_model.pkl`) to pre-filter RFD4 backbones by rank pool (`mark_aom_rank_pool`, 3x first wave when `round1_first_wave` is unset, rejecting unscored `None` backbones) and predict AF2 shadow clash counts (`aom_clashes`, alongside raw `aom_s_p1_free`). `aom_clashes` enters the composite with the §3.5 soft gate (`(3.4, 0.4)`); if AOM scoring fails, `composite` is set to `None` with a warning rather than silently keeping a zero-clash bonus. Remaining: the real AOM occupancy shells in the viewer mesh (currently a sphere).
- Phase 3: seeded partial-diffusion rounds. **Round loop DONE + CPU-tested** (`rfd4/campaign.run_campaign`
  drives round 1 de-novo → seed/stop/dedupe via `rfd4/rounds.py` → mixed seeded rounds of partial-diffusion
  children at noise `0.5/0.8` plus fresh de-novo and reservoir fill, stopping on `top-10 median` (`2.6` for
  `V7_RA`, `1.8` for `V7_AOM`), Round-2 futility (`< 0.8` for `V7_RA`), or `max_rounds` (`5` / `4`);
  `V7_RA` and `V7_AOM` presets selectable via `--scale {pilot,v7,v7aom}`; §1.3 dials in GenerationConfig;
  lineage columns `round`/`job_type`/`parent_id`/`partial_t` on the results CSV; per-round
  `rounds_summary.csv` + `af2_selection_R<k>.csv` and a per-campaign `final_summary.csv` in John's §6.2 /
  Appendix-A shape; `tests/test_rfd4_round_loop.py`). The partial-diffusion generate call is
  **validated end-to-end on a Gemini A100** (`generate.partial_diffusion_argv`: `inputs=<refine.yaml>`
  with `input_as_annotated_cif: true` + `generation.args.partial_trajectory_fraction_steps=<noise>`;
  smoke `gcloud/rfd4_partial_smoke.sbatch`). §6 eval panel shows 9/24 epitopes only pass *with* rounds;
  §6.1 is the 24-epitope validation set (8PWW: 70 passing, best composite 2.94), which `final_summary.csv`
  is built to be diffed against.
- Optional: antigen upload > 103-residue epitope guardrails; AF3/Boltz predictor backends.
