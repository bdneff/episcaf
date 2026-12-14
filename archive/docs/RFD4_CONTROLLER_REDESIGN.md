# RFD4 controller redesign — decoupled generation / fold-array / gather

_Status: **BUILT (`mode="slurm"`), pending a live Gemini run.** The queued benchmark jobs were
cancelled (see below) to resubmit at John's ~300 scale under this controller. Phases A+B implemented:
CPU controller `handoff_rfd4_controller.sbatch` → child gpu:1 generation + gpu:1 fold array
(`rfd4/slurm.py`, `rfd4/fold_task.py`), unit-tested without a cluster. Remaining: end-to-end Gemini
validation, `fold_chunk_size` tuning, MSA-locality check (Phase C). Written 2026-12-02._

## Why

Each epitope currently runs as one SLURM job that holds a **4-GPU node for up to 12h** and executes the
whole campaign in-process. The 4-GPU reservation is held across every phase, but most phases don't use
4 GPUs:

- **Generation** (`rfd4-generate`) uses ~1 GPU → the other 3 idle.
- **Clash filter, composite scoring, seed selection, viewer assets, zip** are CPU → all 4 idle.
- **AF2 folding** is the only 4-GPU phase — and it's *capped* at 4 (one node), though every fold is
  independent and is ~95% of the useful GPU work.

So an 8-hour job reserves ~32 A100-hours with a large idle fraction, and the one embarrassingly-parallel
part is throttled to a single node. On a contended cluster, a 12h 4-GPU reservation is also hard to
schedule (part of why the benchmark jobs queue).

**Measured (Phase 0, 2026-12-02, live job 41459354 @ 8h50m, `nvidia-smi`):** during the §6 benchmark,
only **3 of 24 jobs ran at once** (~20 PENDING on Priority) — each wants a whole 4-GPU node, so the run
serialized three-at-a-time. On a running node, all 4 GPUs were reserved with a ColabFold process on each,
but **only 1 of 4 was computing** (GPU util 0/97/0/0 %, power 45/111/45/46 W). So even the fold phase —
the supposedly 4-way-parallel part — kept ~1 GPU busy: each ColabFold worker alternates **CPU** work
(MSA build, I/O) and **GPU** work (prediction), and with only 4 workers, whenever 3 are in their CPU
segment 3 GPUs idle. This adds a lever beyond arraying the folds: **separate MSA (CPU) from prediction
(GPU)** so a GPU-only fold-array stays saturated instead of waiting on MSA builds.

## Current protocol (monolithic)

One 4-GPU job per epitope, held start→finish, running `campaign.run_campaign` in-process:

```
round 1:  gen wave (1 GPU) → clash filter (CPU) → gen wave (1 GPU) → …        [gate 1]
          → select → AF2 fold N designs (4 GPUs) → composite score (CPU)      [gate 2]
round k:  seed-select (CPU) → gen children, partial diffusion (1 GPU)
          → fold children (4 GPUs) → score (CPU)
… until 3 designs clear composite >= 1.8 or max_rounds … → summaries + zip (CPU)
```

### The two gates (unchanged by this redesign)

1. **Backbone gate** — pre-fold, CPU. Generate a wave, clash-filter, count clean backbones. Enough pass
   → stop generating; else run another wave (up to `max_generation_tries`). Cheap generation + a cheap
   CPU filter, no AF2 yet.
2. **Fold gate** — after AF2. Fold the backbones that cleared gate 1, score by composite. The ones that
   *fold well* become **seeds**; partial diffusion re-noises them into the next round's children. Stop at
   `success_designs` passing composite `>= success_composite`, or `max_rounds`.

## Redesigned architecture (staged)

Pull the control logic out of the GPU allocation. A **CPU-only controller** runs the same round loop,
but delegates the two GPU operations to short, right-sized SLURM jobs and waits on them:

```
CONTROLLER (CPU only — cheap slot, no GPU held):
 round 1:
   submit GEN job ......... gpu:1, minutes ──► backbone designs on disk
   clash-filter ........... on the controller (CPU)                     [gate 1]
   submit FOLD array ...... gpu:1 × N tasks ──► one AF2 fold per batch on disk
                            (fans out across every free GPU on the cluster)
   score + select seeds ... on the controller (CPU)                     [gate 2]
 round k (if not stopped):
   submit GEN children .... gpu:1 ──► …
   submit FOLD array ...... gpu:1 × N ──► …
 → summaries + zip (CPU)
```

GPUs are requested only during generation and folding, sized to the phase (1 for gen, 1-per-task for
folding), and released the instant each finishes. Folding is a **SLURM array** — many short tasks that
backfill across the cluster instead of 128 folds queued behind 4 GPUs on one node.

### What changes vs. what doesn't

- **Unchanged:** the round-loop logic, both gates, the clash filter, composite scoring, seed selection /
  `should_stop` / `plan_children` / `dedupe`, and every output file. `campaign.run_campaign`'s two GPU
  calls (`subprocess.run(rfd4-generate)` and the in-process fold) become "submit a SLURM job/array and
  wait." Everything between them is the same Python.
- **Changed:** the controller runs on CPU, not a held GPU node; generation and folding are separate jobs;
  campaign state lives on disk between stages so the controller can resume from the last completed stage.

### Per-campaign, and partial diffusion becomes a toggle

The controller is **per-campaign**, so a single epitope and a batch of N are the same machinery (a batch is
just N campaigns). Partial diffusion then falls out as an explicit **mode**, not an always-on loop: the
controller always runs round 1 (de-novo generate → clash filter → fold → rank) and only *continues* into
the seeded re-noise rounds if the setting is on. Two modes:

- **Single-pass** (default): round 1 only — backbones, folded, ranked. Fast and cheap; the right choice
  for a first look or when baseline scaffolds suffice. Engine: `max_rounds=1` (or a `partial_diffusion=False`
  flag).
- **Iterative refinement**: the full seeded partial-diffusion loop (good folders → re-noised children)
  until `success_designs` pass `success_composite` or `max_rounds`.

Surface it as a checkbox on the submit pages ("Refine with partial-diffusion rounds") carried in the
request into the engine config. It doubles as a per-click cost control: cheap single-pass default,
refinement opt-in.

**Two knobs, stop on whichever trips first (Brandon, 2026-12-02).** Refinement is governed by two user
inputs, not a pile of protocol dials:

1. a **resource cap** — a ceiling on how much the campaign may spend; and
2. a **target scaffold count** — how many *passing* designs (clearing `success_composite`) the user wants.

The controller runs rounds until it hits either one, then exits with the best designs so far.
`max_rounds` stays as an internal safety net, not a user-facing dial.

The resource cap can be expressed two ways, and they are nearly the same dial: folding is ~95% of the
GPU work (Phase-0 measurement) and our scaffolds are a fixed 103 residues, so each fold costs about the
same.

- **max folds** — a count of the most expensive step. Concrete and predictable, maps straight to the
  fold-array width, and because per-fold cost is near-constant it is an almost-linear proxy for
  GPU-hours. The better default to show a user ("fold up to N designs").
- **max GPU-hours** — the same ceiling in universal but fuzzier units, for when a hard compute budget
  is what matters.

The cap is a **soft ceiling**: round 1 always completes (we need it to measure cost and to have
anything to return), so a cap below one round's cost is clamped up with a warning at submit rather than
silently returning nothing. From round 2 on the controller estimates the next round's cost from the
rounds it has already run on *this* target (the weighted-hours accounting in `final_summary.csv`,
John §6.2) and stops before launching a round that will not fit — difficulty is read off the campaign's
own round 1, never a cross-epitope prior (per-design GPU cost varies by epitope/antigen: harder targets
reject more backbones at the clash gate and burn more generation waves per surviving design). Both caps
are `should_stop` conditions beside the existing `success_designs`-reached check; single-pass ignores
them (round 1 is bounded already).

## Stage contracts (state in the run dir `$WS/pilot/rfd4/<rid>/`)

1. **Controller** — CPU job (or the data-mover worker, extended). Owns `campaign.json` (round, pool,
   lineage, which designs pass). Per GPU phase: write inputs, `sbatch`, wait, read outputs.
2. **Generation** — `gpu:1` job: `rfd4-generate` on the round's spec → `round_k_wave_j/inference_samples/*/*_generated.cif`.
3. **Fold** — `gpu:1` **array**, one task per *batch* of designs: ColabFold on the batch → per-design model
   PDB + PAE. Array width = designs ÷ batch size.
4. **Gather/score** — controller, CPU: clash filter, composite, selection, summaries; decide stop vs. next
   round.

**Checkpoint/resume contract:** the pool + lineage already live in `final_results.csv`, the per-round
`af2_selection_R<k>.csv`, and `campaign.json`. Formalize these so the controller can restart mid-campaign
at the last completed stage.

**SLURM wiring:** `sbatch --parsable` for job IDs; `--dependency=afterok:<id>` where a clean dependency
exists, else poll `sacct`; fold array via `--array=0-<n>%<cap>`.

## Phased delivery (never break the working pipeline)

- **Phase 0 — measure.** `nvidia-smi dmon` on a live job to quantify actual GPU-idle %. Confirms the size
  of the prize before investing.
- **Phase 1 — array the folds only.** Keep the controller + generation in one job; turn the AF2 step into
  a submitted array. Biggest win (AF2 is ~95% of the GPU work), smallest change. Assert outputs are
  byte-identical to today's on a reference epitope.
- **Phase 1b — split MSA (CPU) from prediction (GPU).** The Phase-0 measurement showed a GPU idles while
  its ColabFold worker builds the MSA. Run MSA generation as a CPU stage (or precompute per sequence) and
  make the GPU fold-array prediction-only, so GPUs stay saturated. Can land with or just after Phase 1.
- **Phase 2 — controller off the GPU.** Generation becomes its own `gpu:1` job; the controller runs on
  CPU, so no GPU is held during the CPU phases.
- **Phase 3 — tune.** Fold batch size, array concurrency cap, gpu-a100 vs gpu-v100 placement per phase.

## Risks

- **ColabFold startup overhead** per array task (model load, tens of seconds) → fold *small batches* per
  task, not one design each, to amortize.
- **Partial array failures** → the gather step must tolerate missing folds and re-submit just the failed
  tasks, not the whole array.
- **Resume correctness** → the on-disk state contract has to be solid; a half-written stage must be
  detectable and redo-able.
- **Serial rounds remain** — round k+1 can't fold before round k's selection. The win is width *within*
  each fold stage, not removing the rounds.

## Non-goals

- **Not Nextflow.** Stays Python + native SLURM arrays (prior decision; see memory `rfd4-orchestration-nextflow`).
- **No change to scoring, the composite, the gates, or any output file** — this is an execution-topology
  change only.
