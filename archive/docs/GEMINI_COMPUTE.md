# Gemini compute & SLURM — facts and the scheduling strategy they imply

The operational knowledge the episcaf platform needs to use the Gemini cluster **efficiently**.

Status tags: **[PDF]** from TGen's *Introduction to Gemini — HPC 2025* deck (authoritative, but dated
Jan/Apr 2024–2025 — the live QOS set has evolved, see §3); **[V]** verified this session
(squeue/sacct/scontrol/code); **[M]** project memory / John's doc; **[?]** confirm before relying on it.

> **Corrections / confirmations from the PDF + live observation:**
> 1. **There IS a hard ~8-GPU account cap — confirmed live.** `squeue` showed exactly 8 GPU children
>    `RUNNING` and the rest `PENDING (MaxGRESPerAccount)`. This is an **account-level `GrpTRES gres/gpu`
>    (~8)**, *separate* from the QOS (the short GPU QOS itself has no GPU limit). Contention/fairshare
>    can keep you *below* 8, but **8 is the ceiling** → a 24-epitope batch (~13k folds) is bounded at
>    ~8-wide → **~6–7 days** best case, longer under contention. (An earlier note here wrongly called the
>    ~8 "just contention" after seeing only 2 run — the `MaxGRESPerAccount` reason settles it: real cap.)
> 2. **The 2h fold-task wall is self-imposed, not a QOS hard limit.** `gpu-a100`'s default QOS allows
>    24h. Our fold tasks *request* a short walltime (for backfill), and a chunk that overruns that
>    *request* is what gets `TIMEOUT`'d — tunable via chunk size + requested walltime, not a fixed wall.
> 3. **Canceled jobs don't hold resources against the caps.** SLURM frees a job's TRES on cancellation;
>    they only leave a small, decaying hit to **fairshare priority** (not a hard limit).

---

## 1. Hardware (what the account is scheduling onto) [PDF]

- **Totals:** 5,304 x86 CPU cores, **120 A100 GPUs**, **56 V100 GPUs**, 81 TB combined RAM, 3×25 Gb/node
  non-blocking network. Rocky Linux + Slurm + Bright + VAST storage.
- **CPU nodes:** 12× PowerEdge R640 (36 cores, **34 for jobs**, 768 GB), 43× PowerEdge R650 (48 cores,
  **46 for jobs**, 512 GB).
- **A100 "hybrid" nodes:** 30× PowerEdge R750XA — 76 cores + **4× A100** + 1024 GB each. Per node, GPU
  jobs get 32 cores + 384 GB reserved; the other 42 cores + 640 GB serve CPU jobs. → 120 A100 total.
- **V100 nodes:** 14× PowerEdge C4140 — 32 cores + **4× V100** + 384 GB each. → 56 V100 total.
- **Big-memory nodes:** 5× (4 TB RAM, 16 cores).

## 2. Partitions [PDF]

Jobs land on `compute` if no partition is named. QOS is auto-assigned from the **requested walltime**
(see §3). "Available" = cores/mem the partition exposes to all users.

| Partition | Nodes / resources | Walltime | Notes for us |
|-----------|-------------------|----------|--------------|
| **`compute`** (default) | 43 R650 + 12 R640 + the 30 hybrid CPU-sides. 3,474 cores, 48,681 GB. | default **8h**, **max 14 days**, 2 GB/core default | **Runs the RFD4 controllers** (CPU-only, no GPU). A 10–14d controller → `clong` QOS. **[V]** mounts `/tgen_labs`; small jobs backfill instantly, fat ones park. |
| **`gpu-a100`** | 30 hybrid nodes. **120 A100**, 960 cores, 11,520 GB. | default **24h**, **max 4 days**, 8 GB/core | **Runs the gen + fold children.** The QOS has no GPU limit, but the **account has a hard ~8-GPU cap** (`MaxGRESPerAccount`, observed live). Contention can hold you below 8; 8 is the ceiling. |
| **`gpu-v100`** | 14 nodes. **56 V100** (cc 7.x), 448 cores, 5,376 GB. | default 24h, **max 8 days**, 8 GB/core | The in-house **AF3** + **MPNN** stages run here (need `XLA_FLAGS=…custom-kernel-fusion-rewriter` + `--flash_attention_implementation xla`; no triton on 7.x). RFD4 AF2/ColabFold does not target v100. |
| **`bigmem`** | 5 nodes, 4 TB RAM, 80 cores, 20,000 GB. | default 8h, max 48h | Large-memory only (`bigmem` QOS = 4 TB/account). Not used by episcaf. |
| **`overflow`** | 43 R650 + 12 R640 + 30 hybrid (shared), 4,606 cores. | default 2h, **max 4h**, no QOS | Interactive / low-priority short jobs; good for a quick smoke/`salloc`. |
| **`data-move`** (`gemini-data2`, Slurm-only, no ssh) | single data-mover node. | **max 14 days**, no QOS limits | **Runs our scrontab worker.** The GCS-reachable mover; `gemini-data1` is the ssh mover. |

**Login hosts:** `gemini-login1` / `gemini-login2` (`.rc.tgen.org`; VPN off-network). **[M/V]** Submission
+ inspection only, and **login may not mount the compute nodes' `/tgen_labs`** — a service run on login
(e.g. the FastAPI GUI) must fall back to `EPISCAF_WS=$HOME/episcaf_runs`, not `$WS`. This is why the data
mover, not a login cron, does cluster I/O. **[M]** `MaxArraySize = 10001`.

## 3. QOS — auto-selected by requested walltime [PDF]

You don't pick a QOS directly (except GPU partitions where the engine passes one); Slurm assigns it from
how long you asked for. **Shorter requests get the uncapped, backfill-friendly short QOS; longer requests
get capped per-account resources.** Authoritative `sacctmgr show qos` table (dated — treat exact numbers
as baseline, confirm live with the command in §8):

| QOS | Partition | MaxWall | Per-account cap (MaxTRESPA) | Priority |
|-----|-----------|---------|-----------------------------|----------|
| `cshort` | compute | 8h | **none** | 25 |
| `cmedium` | compute | 1d-12h | cpu=1737, mem=24341G | 50 |
| `clong` | compute | **14d** | cpu=869, mem=12171G | 100 |
| `ashort` | gpu-a100 | **24h** | **none** (no GPU cap) | 25 |
| `amedium` | gpu-a100 | 2d | cpu=480, **gres/gpu=60**, mem=6086G | 50 |
| `along` | gpu-a100 | 4d | cpu=160, **gres/gpu=20**, mem=1920G | 100 |
| `axlong` | gpu-a100 | **30d** | cpu=256, **gres/gpu=64**, mem=4032G | 100 |
| `vshort`/`vmedium`/`vlong` | gpu-v100 | 24h / 4d / 8d | — / gpu=28 / gpu=14 | 25/50/10 |

**Reading this for us:**
- A GPU job **under 24h** → `ashort`: no *QOS* GPU limit, but the **account's `MaxGRESPerAccount` (~8)**
  still binds. Keeping children short wins on backfill + avoids the capped medium/long QOS, but the ~8
  account ceiling is the real throughput wall — plan drains around ~8-wide.
- Our engine passes **`qos=axshort`** for the GPU children. `axshort` isn't in this (2024) table but our
  jobs run under it, so the **live QOS set has a short-backfill GPU QOS by that name** — confirm its exact
  MaxWall (we've treated it as a short backfill QOS and request ~2h). **[V run] / [?] exact limits.**
- A **10–14d controller** on `compute` → `clong`. **[V] The `clong` trap:** `clong` has the *smallest*
  total CPU pool of the compute QOS (`GrpTRES cpu=1216`, shared cluster-wide) vs `cmedium` 2606 vs
  `cshort` unlimited. Observed live: extra controllers queue on **`QOSGrpCpuLimit`** when that pool is
  full of everyone's long jobs. It's a **launch throttle, not a failure** — pending controllers start as
  the pool frees, each with a fresh clock from its own start, and staggered starts harmlessly match the
  ~8-GPU contention. But it means **maxing the walltime has a cost**: there is *no* compute walltime that
  both outlives a multi-day drain *and* avoids a constrained QOS (long → scarce `clong`).
- **`axlong` (30-day, up to 64 GPU/account)** exists — it's the QOS a *future* single long GPU job would
  use (see §7.5, the no-MSA topology).

## 4. Measured performance (the numbers that size everything)

- **[V]** Generation ≈ **4.8 s/design** — cheap; over-generating backbones is nearly free.
- **[V]/[M]** Folding ≈ **2–4 min/design and ~95% of GPU work.** The only thing worth optimizing.
- **[V]** **MSA is the per-fold bottleneck** (remote public MMseqs2), and it slows under sustained load:
  on the 8UDZ canary, fold chunks of 8 ran **16–75 min** (worst `1:15:38`).
- **[V]** The old 4-GPU in-process job folded at util `0/97/0/0` (~1 of 4 GPUs busy) — the waste the
  controller removed.
- **[V]** One epitope at 300 folds ≈ **3–4h** of wall at near-full GPU access.
- **[M]** The 24-epitope panel totals **~13,000 folds**. Divide by the *effective* GPU width (contention-
  dependent, ~2–8+): **~6–7 days at 8-wide, ~13 at 2-wide, less when the cluster is quiet.**

## 5. Scheduling behaviors & the walltime rule

- **[V]** Nested sbatch works; `--export=ALL` (default) passes env to children; `$HOME` + `/tgen_labs`
  are shared so venv/weights resolve on GPU nodes.
- **[V]** Small jobs backfill; fat reservations park (2-core/8G instant vs 16-core/32G parked ~11h).
  **Shorter requested walltime also backfills better** (fits more gaps) — the real reason to keep fold
  tasks short, alongside staying in the uncapped short QOS.
- **The timeout rule:** a fold-array task is killed if its work exceeds the walltime **we requested**
  (not a QOS wall), dropping that chunk's designs (gather tolerates gaps). So size `fold_chunk_size ×
  per_fold_time` under the requested walltime with margin (now chunk=4). Could instead raise the request
  toward 24h to stay in `ashort` and never time out, at some backfill cost — a tunable tradeoff.
- **[V] You cannot lengthen a running job's walltime** — `scontrol update TimeLimit=` upward is
  operator-only (`Access/permission denied`); users can only shorten it. **Walltime is a submit-time
  decision**: a mis-sized running batch is canceled + relaunched, not patched.
- **[M]** Submit-flag precedence: `sbatch` CLI flags beat the `#SBATCH` lines (override without editing).

## 6. Storage & filesystem [PDF + M]

- **[PDF]** `/scratch` = **375 TB VAST (all-NVMe)**, but **30-day purge**: a Friday job deletes anything
  with `ctime > 30 days`; the pending-removal list lands Wednesdays at `/scratch/purge_list`. **Never
  leave long-lived artifacts on `/scratch`.**
- **[V/M]** `$WS = /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff` — **persistent**; campaign run
  dirs (`final_summary.csv`, `final_results.csv`, `designs.zip`) live here. `compute` + GPU nodes mount
  it; **login may not** (§2). Weights/tools under `$TGEN` (same path): `weights/`, `tools/localcolabfold/`.
- **[PDF]** Containers: bind `/tgen_labs` with `-B /tgen_labs:/tgen_labs`; images from
  `artifactory.tgen.org` or public docker via singularity.
- **[PDF]** `--constraint=` picks node features: `Ice_Lake`, `Skylake`, `3.00GHz`, `2.60GHz`, `2.40GHz`.

---

## 7. The optimal-strategy playbook

**Spend GPU-seconds on folding, never on idle reservations or redundant MSA; keep GPU jobs short to stay
uncapped and backfillable; size the controller walltime to the whole drain.**

1. **Never reserve a GPU you aren't computing on.** The CPU-controller + short `gpu:1` children design is
   correct — don't regress to multi-GPU/long holds. **[done]**
2. **Keep fold/gen children short (<24h → `ashort`/`axshort`):** no per-account GPU cap *and* best
   backfill. Size the chunk so a task finishes inside its requested walltime with margin (chunk=4). **[done]**
3. **Controller walltime is a real tradeoff, not just "max it."** Long enough to outlive the drain
   (>36h) forces `clong`, whose tiny shared CPU pool throttles controller *launch* (`QOSGrpCpuLimit`).
   Current choice: 14d (accept the launch throttle — it's harmless, controllers stagger in). Can't
   extend a live job, so a mis-sized running batch is canceled + relaunched.
   **The real fix is #3b — build resume-on-timeout (Phase D):** controllers then request a *short*
   walltime (`cmedium`/`cshort` — large/unlimited CPU pool, instant start, no `clong` throttle), and the
   worker resubmits a controller that died without `terminal.json` to resume from on-disk state
   (`campaign.json`, `af2_selection_R<k>.csv`, `round_plan_R<k>.rds`, `run_scale.txt` already persist).
   This removes both the walltime ceiling *and* the launch throttle — the clean end state.
4. **Plan drains around ~8-wide.** The account `MaxGRESPerAccount` (~8) is a real hard ceiling (confirmed
   live), so ~13k folds ≈ ~6–7 days best case, longer under contention. The lever you *control* isn't the
   cap — it's **per-fold cost** (MSA), which is why #5 is the real win.
5. **The big win is still MSA.** Dropping it (single-sequence, `--msa-mode single_sequence`) makes folds
   GPU-bound and seconds long, which collapses the fan-out: a **single long GPU job under `axlong`
   (30-day, 64 GPU/account)** could stream all designs with the model loaded once (the in-house AF3
   pattern). Gated on the ground-truth A/B. Local MSA precompute is the fallback if MSA is load-bearing.
   See `msa-remote-vs-local` + `rfd4-controller-redesign` memories.
6. **Keep footprints minimal** (controller 2-core/8G) so everything backfills.

## 8. Open items to confirm (turn [?] into [V])

```bash
sacctmgr show qos format=Name,MaxWall,MaxTRESPerAccount%40,GrpTRES%40,Priority   # live QOS incl. axshort
sacctmgr show assoc user=$USER format=account,qos,grptres%40,maxtres%40           # account-level caps
sinfo -o '%P %.5a %.10l %.6D %.8G %N'                                             # live partitions/nodes
```
- Exact **`axshort`** limits (MaxWall, any GPU cap) — we use it but it's not in the 2024 table.
- Exact value of the **account `MaxGRESPerAccount`** GPU cap (observed ~8; confirm with the `sacctmgr
  show assoc` line above).
- Per-fold time under **local MSA** and **single-sequence** (to re-size chunks + decide topology).

**Resolved this session:** lengthening a running job's `TimeLimit` is operator-only (denied); controller
`compute` MaxTime = 14 days; **there IS a hard ~8-GPU account cap** (`MaxGRESPerAccount`, confirmed live
by the pending reason — not merely contention); canceled jobs free their TRES immediately (they only
dent fairshare priority).
