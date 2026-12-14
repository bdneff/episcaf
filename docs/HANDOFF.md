# Handoff — picking up episcaf (any model)

This repo is heavily documented on purpose: the living record *is* the handoff, so a new
agent (or a new model) can pick up cold. This file is the map. It tells you where to look, not
everything there is to know. Read the pointers below in order. They are the source of truth, and
this file defers to them wherever they disagree.

## Read these first, in order
1. **`CLAUDE.md`** (repo root): the operating contract for *how* to work here (one step at a
   time, reproducible by construction, verify against data, don't drive the cluster). It applies
   to every session regardless of model. `AGENTS.md` points here too.
2. **`README.md`** (root) and **`docs/PIPELINE.md`**: what the shipped **v2** method is, and the
   authoritative end-to-end run order (RFdiffusion3 → ProteinMPNN → AlphaFold3 → scoring →
   PepSeq oligos).
3. **`docs/DP4_LIBRARY.md`** and **`docs/DP4_RESULTS_ANALYSIS.md`**: the current v2 deliverable
   (the DP4 PepSeq library, ordered) and the staged plan for reading the assay data when it
   returns. This is v2's open loop (see Current state).
4. **`episcaf_v3/README.md`**: what the **v3** avenue is and why (summary below).
5. **`episcaf_v3/docs/DECISIONS.md`**: v3's decision spine (D1–D7). Every methodological
   choice is a dated entry with its rationale and a reproducible check. **Start here to see
   exactly where v3 stands.** It is the fastest way to get current.
6. **`episcaf_v3/manuscript/main.pdf`** (source in `manuscript/sections/*.tex`): v3's living
   manuscript. Read top to bottom to get up to speed on the science.
7. **`docs/WORKFLOW.md`**: the two-machine git/compute loop (below).
8. **`docs/PLATFORM.md`**: the Cloud Run + Gemini web platform and RFD4 engine (its own source
   of truth).

Deeper background notes (read-only, optional; written by the prior Claude sessions) live at
`~/.claude/projects/-Users-bneff-Desktop-projects-episcaf-episcaf-v2/memory/`. Start at
`MEMORY.md` (the index). The in-repo docs above are the authority; the memory is color.

## What v3 is, and why
v2 defines an epitope by **geometry**: every residue the antibody contacts (a heavy-atom
distance cutoff), and it hands RFdiffusion a contig that fixes the identity and backbone of
all of them. But those contacts don't contribute equally. A few carry most of the binding
free energy and the rest mostly fill space. **v3 defines the epitope by energy instead**:
which residues actually carry the binding, with the design constraints following from that.
**Category 1** (energetic / hot-spot) residues keep identity *and* shape; **Category 2**
(structural / occluding) residues keep shape but not identity; **Category 3** (the rest) is
free. Fixing fewer residues should give RFdiffusion more room to fold a good scaffold while
still holding the residues that do the binding. v3 does **not** replace v2 yet. v2 is the
source of truth and the shipped method; v3 is an exploratory subproject that takes over only
if it proves out, and writes down why if it doesn't.

The whole thing rests on getting the per-residue energy right (including solvent), so it is
**validated against experimental ΔΔG before it drives any design**. That validation is the
current v3 work (D2).

## Current state (2026-12-14)
- **Web platform, RFD4 benchmark, and DP5 planning (active, branch `rfd4-engine`):** the Cloud Run
  + Gemini design service (`episcaf_service/`, source of truth `docs/PLATFORM.md`) is live with
  `growPatch` lone-antigen epitope enumeration, `AOMclash` accessibility scoring, and the Phase A+B
  split SLURM controller (`docs/RFD4_CONTROLLER_REDESIGN.md`: CPU controller + `gpu:1` RFD4
  generation + `gpu:1` batched ColabFold/AF2 array).
  - **24-epitope MSA ablation:** we ran John Altin's RFD4 benchmark on Gemini without MSA (`<=5`
    rounds, 23 targets run / 21 scored, 7,853 designs) against his rounds-matched Tamarind MSA-on
    Table A (`results/rfd4_gemini_vs_tamarind.tex`, `results/john_table_6_1.csv`, `9 / 24` pass,
    `1,237 WH`). Gemini passed **5 / 23** epitopes (88 designs) versus Tamarind's **9 / 24** (158
    designs): MSA-robust targets (`8PWW`, `8UDZ`, `5SY8`) reproduced, while MSA-dependent targets
    (`11HK`, `5VIG`, `9NCD`) collapsed to composite `~0.7`.
  - **DP5 Round-1 on Gemini:** the trimmed 1,021-row `data/dp5/DP5_epiScafTasks.csv` is committed
    (`c07d07c`). The MSA-free Round-1 Gemini wave array (`scripts/dp5/`) finished all 280
    `polyclonal_responses` tasks (`152,816` designs generated, `76,033` clash-passing, `50,114`
    selected rows exported via `scripts/dp5/export_round1.py` and shared with John as
    `polyclonal_responses_selected.csv.gz`).
  - **John's locked `V7.RA` / `V7.AOM` & DP5 Tamarind run:** John locked `V7.RA` and `V7.AOM`
    (`AltinLab/epitope-universe`, commit `d8c0594`: `t = 0.6 A`, `<=3` shadow clash pre-filter for
    RA / `1.3x` rank-pool for AOM, partial-diffusion noise `0.5 / 0.8`, top-10 median stop `2.6` /
    `1.8`, Round-2 futility `< 0.8` for RA, `max_rounds = 5 / 4`, trained 111-feature
    canonical-frame `aomclash_model.pkl`) and ran all 1,014 DP5 campaigns on Tamarind.
  - **Local engine & analysis parity (`rfd4-engine`):** `episcaf_service/rfd4/` and
    `episcaf_analysis/aomclash/` are synced to `V7.RA` / `V7.AOM` (`e382eda`) and John's trained
    `aomclash_model.pkl` with the no-antibody pre-filter and `None`-fallback fixes (`67d33fd`);
    `scripts/binding_v1b_heldout.py` now uses epitope-clustered bootstrap CIs (`9f97367`, OOF
    ROC-AUC `0.832` vs `0.825`, diff `+0.0076`, 95% CI `[-0.0414, +0.0465]`). Those 3 commits are
    local on `rfd4-engine` ahead of `origin/rfd4-engine` (`b011b40`).
  - **Open loops right now:** (1) Google Cloud Research Credits (`$5k`) and Compute Engine GPU quota
    (`L4` + `A100` in `us-central1`, project `episcaf` / `375495870817`) are pending for cloud
    benchmarking and hosting; (2) web-pilot UI/backend Audit Items 4 to 7 (`docs/scaffold.html`,
    `episcaf_service/pilot.py`, `docs/designview.js`, `docs/results.html`) are confirmed and
    intentionally parked until web-app hosting is settled; (3) `worker.scrontab` stays disabled
    until the Gemini Slurm `used_submit_jobs` requeue bug (`OPERATIONS.md` §8) is resolved; (4)
    push the 3 local `rfd4-engine` commits when ready.
- **v2 / DP4 (assay complete, ML analysis written up):** the 36,000-oligo DP4 PepSeq order
  (14,241 EpiScaf constructs + 21,759 PfEMP1 minibinders; readout IM0276) returned 475 EpiScaf
  binding hits overall and 217 / 2,720 (8.0%) hits in known-antibody categories C1+C2 (`C1` 15.3%
  vs `C5` 6.2%, `C2` 2.9%). Grouped-CV additive modeling shows that native-antigen context and
  secondary structure lift held-out epitope ROC-AUC from 0.733 (pipeline geometry alone) to
  ~0.81-0.85, and that holo complex rigidity predicts scaffold binding whereas static apo GNM
  rigidity does not (`p = 0.76`); full write-up in `results/dp4_ml/dp4_ml_findings.tex` and
  `results/feature_model/FEATURE_CATALOG.md`.
- **v3 / D2 (paused while RFD4/DP5 runs):** per-residue energetic validation on the 3HFM pilot
  against SKEMPI alanine-scan ΔΔG (`episcaf_v3/docs/DECISIONS.md` D2; criterion is precision, not
  recall) has benchmarked bare IE, LJ-only, 20-frame MM-GBSA, and Tamarind StaB-ddG across all 13
  measured mutants (`rho = 0.746`, `MAE = 1.174 kcal/mol` in
  `episcaf_v3/energetics/tamarind/3hfm_all13/`). No estimator or threshold is adopted yet; the
  denser 100-frame MM-GBSA resample and D4-D7 remain open.

## How to work here (the three hard rules; full contract in CLAUDE.md)
- **One step at a time, logged.** In v3 especially: nothing is a "standard" until it's a dated
  entry in `docs/DECISIONS.md` with a rationale and a reproducible check. One change, verified,
  then the next; don't batch unrelated work.
- **Reproducible by construction.** Every number/figure regenerable by a named, committed script
  from written-down inputs; record the exact command (`manuscript/figures/FIGURES.md`). Verify
  against real files; never assert from memory. Mark unverified things `[UNVERIFIED]`.
- **Do not drive the cluster.** Brandon runs all GROMACS / RFdiffusion / AlphaFold3 / MM-GBSA
  jobs on Gemini. You **stage** inputs + frozen configs, commit, push, and hand off the exact
  commands; you never ssh in or submit SLURM yourself.

## Collaborating with Brandon (clarified 2026-09-08)

Brandon Neff has a PhD in chemistry specializing in molecular dynamics; immunology is the newer
domain for him. Treat MD, statistical mechanics, sampling, and energetics as his technical
foundation, and explain immunology-specific assumptions and assay interpretation explicitly.
He sees energetic approaches as a contribution he brings to the TGen project. Relevant work:
[Fast Sampling of Protein Conformational Dynamics](https://arxiv.org/abs/2411.08154) and
[Protein-Water Energy Transfer via Anharmonic Low-Frequency Vibrations](https://arxiv.org/abs/2601.02699).
The v3 static/rigid starting approximation is deliberate scope control, not an assumption that
proteins actually lack dynamics. See the 2026-09-08 entry in `episcaf_v3/docs/DECISIONS.md`.

## The git/compute loop (see docs/WORKFLOW.md)
Local (here): edit, stage configs/scripts, commit, `git push`. Cluster (Gemini, Brandon runs):
`git pull`, run the job, bring results back. Data and large outputs never go in git; they live
on `/tgen_labs` (persistent) and `/scratch` (ephemeral). `$WS =
/tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff` is the durable workspace. The repo and the
cluster join only through paths, not by moving data into git.

## Build / verify commands
- `cd episcaf_v3/manuscript && tectonic main.tex`: build v3's living record (not latexmk here).
- `cd manuscript && tectonic main.tex`: build the v2 manuscript.
- `python tests/test_scoring.py`: v2 scorer unit tests (no data needed).
- `python episcaf_v3/energetics/plot_ie_vs_ddg.py --ie <csv> --ddg episcaf_v3/energetics/skempi_3hfm_ddg.csv --channel <ab_total|ab_lj|mmgbsa_dg> --out <png>`: the D2 validation plot.
