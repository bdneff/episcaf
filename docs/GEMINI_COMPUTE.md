# Gemini compute & SLURM — facts and the scheduling strategy they imply

The operational knowledge the episcaf platform needs to use the Gemini cluster **efficiently**. The
single governing fact: **total GPU throughput is capped at ~8 concurrent GPUs for Brandon's account**
(`MaxGRESPerAccount`), no matter how work is parallelized. Every strategy below follows from squeezing
the most useful work out of those 8 GPU-seconds and never holding a reservation that idles.

Status tags: **[V]** verified this session (squeue/sacct/scontrol/code); **[M]** from project memory or
John's doc; **[?]** unverified — confirm before relying on it.

---

## 1. The master constraint — the ~8-GPU account cap

- **[V]** `MaxGRESPerAccount` bounds the account to **~8 concurrent GPUs across ALL jobs**. Observed
  directly: during the 24-epitope batch, ~16 CPU controllers were `RUNNING` but only ~2–8 `gpu-a100`
  children ran at once; the rest sat `PENDING (Priority)` / `(Resources)`.
- **Implication 1 — throughput is fixed.** 1 campaign or 24, the cluster folds ~8 structures at a time.
  Parallelizing *more* campaigns does not go faster; it only deepens the GPU queue. Wall-clock for a
  batch ≈ (total folds × per-fold time) / 8.
- **Implication 2 — it auto-throttles the MSA server.** The public MMseqs2 API sees at most ~8
  simultaneous MSA queries from us, which is why remote MSA survives even a 24-campaign batch. **[V]**
- **Implication 3 — it is also the reason a batch takes days.** See §5 (walltime trap).
- **[?]** Exact cap value (8 assumed from observation). Confirm: `sacctmgr show assoc user=$USER
  format=account,maxtresperuser%40` or `sacctmgr show qos format=name,maxtres,maxwall`.

## 2. Partitions

| Partition | Role | Verified facts |
|-----------|------|----------------|
| `compute` | **CPU-only.** Runs the RFD4 **controllers** (no GPU held). | **[V]** mounts `/tgen_labs` (controller writes `$WS`). **[V]** `MaxTime=14-00:00:00` (14 days), `DefaultTime=08:00:00`, `MaxCPUsPerNode=44`. **[V]** small footprint backfills instantly; a fat 16-core/32G ask parked a job ~11h. **A long controller walltime is free** (it mostly sleeps), so request near the batch's full drain, not 36h. |
| `gpu-a100` | A100 nodes. The RFD4 engine's **generation + fold** children run here; the legacy RFD3 stage too. | **[V]** fold/gen nodes seen: `g-h-1-9-17`. **[V]** children queue on `(Priority)`/`(Resources)` behind the 8-GPU cap. **[M]** **often congested** — for the legacy RFD3 array the queue wait can exceed the run, so that stage falls back to `gpu-v100`. |
| `gpu-v100` | V100 nodes (compute capability 7.x). | **[M]** the in-house **AF3** stage (`stage04_af3_array.sbatch`, `-t 4:00:00`, 100 JSONs/task) and **MPNN** stage run here; **needs** `XLA_FLAGS=--xla_disable_hlo_passes=custom-kernel-fusion-rewriter` + `--flash_attention_implementation xla` (no triton on cc 7.x). The RFD4 **AF2/ColabFold** engine does not currently target v100. |
| `data-move` | The data-mover node (`gemini-data2`). | **[V]** runs the scrontab worker (GCS-reachable). **[M]** the ONLY node that can reach GCS; not a login-node cron, not a laptop bridge. |

**Login host (`gemini-login1`).** **[V/M]** Submission + inspection only. **It does NOT mount the compute
nodes' `/tgen_labs`** — so `$WS` paths that resolve on compute/GPU nodes are absent on login. A service run
on login (e.g. the FastAPI GUI via tunnel) must fall back to `EPISCAF_WS=$HOME/episcaf_runs`, not `$WS`.
This is why the data mover, not a login cron, handles cluster I/O, and why anything reading campaign
outputs must run where `/tgen_labs` is mounted.

**Full node/partition inventory [?]** — not yet captured here (Brandon mentioned a Gemini-info PDF that
isn't in the repo). To dump the authoritative table, paste the output of:
```bash
sinfo -o '%P %.5a %.10l %.6D %.8G %N'    # partition, avail, timelimit, #nodes, GRES(gpus), nodelist
scontrol show config | grep -iE 'MaxArraySize|MaxJobCount|DefMemPerCPU'
```
and it gets transcribed into a node table here.

**[M]** `MaxArraySize = 10001` (`scontrol show config | grep MaxArraySize`) — a multi-thousand-task array
fits in one submit; throttle concurrency with the `%<cap>` array suffix, not by chunking the submit.

**[M] Submit-flag precedence:** flags on the `sbatch` command line **beat** the `#SBATCH` lines in the
script (no file edit needed to override partition/walltime/array for a one-off resubmit).

**[M] Dead home paths:** `/home/bneff/rfd3/...` filled up; everything moved to `$WS`. Watch for stale
hardcoded `#SBATCH --chdir=/home/bneff/rfd3/...` in older/borrowed sbatch — remove it (SLURM defaults to
the submit dir).

## 3. QOS

| QOS | Facts | Used for |
|-----|-------|----------|
| `axshort` | **[V]** **2h walltime**, backfill/short QOS; **[V]** admits `gpu:1`. A task over 2h is `TIMEOUT`'d and its designs are dropped (the gather tolerates missing ones). | The gen job + every fold-array task. **This 2h wall sets `fold_chunk_size`:** chunk × per-fold-time must stay well under 2h. |
| others | **[?]** Longer-walltime GPU QOS? Confirm `sacctmgr show qos format=name,maxwall,maxtres,flags`. A longer QOS would let a slow fold chunk avoid the 2h wall. |

## 4. Measured performance (the numbers that size everything)

- **[V]** **Generation ≈ 4.8 s/design** — cheap. Over-generating backbones is nearly free.
- **[V]/[M]** **Folding ≈ 2–4 min/design and is ~95% of GPU work.** It is the only thing worth optimizing.
- **[V]** **MSA is the per-fold bottleneck**, not model inference. Remote public MMseqs2; throttles under
  sustained ~8-wide load. On the 8UDZ canary, fold chunks of 8 ran **16–75 min** (worst `1:15:38`),
  slowing as the array settled at 8-wide — MSA contention, not GPU.
- **[V]** The **old 4-GPU in-process job** showed GPU util `0/97/0/0` during folding — ~1 of 4 reserved
  GPUs busy. This waste is what the controller redesign removed.
- **[V]** **One epitope at 300 folds ≈ 3–4h** of wall at near-full 8-GPU access (8UDZ canary: controller
  4h38 total, of which the fold array was the bulk).
- **[M]** The 24-epitope panel totals **~13,000 folds** (sum of John's `designs_scored`). At 8-wide and a
  few min each → **~4–6 days** of GPU time for the full batch.

## 5. Scheduling behaviors & the walltime trap

**Verified behaviors:**
- **[V]** **Nested sbatch works** — a controller submits child gen/fold jobs.
- **[V]** **`sbatch --export=ALL` (default)** — children inherit the parent's env (venv, `EPISCAF_*`,
  `PYTHONPATH`). `$HOME` + `/tgen_labs` are shared (NFS), so the venv + weights resolve on GPU nodes.
- **[V]** **Small jobs backfill; big reservations park.** Keep the controller at 2-core/8G.

**The walltime trap (the active risk during the 24-run):**
- A controller stays alive until *its* folds finish. **Resume-on-timeout is NOT built** (Phase D).
- Controllers have **`--time=36:00:00`**, but the full batch needs ~4–6 days of shared-GPU time. With
  ~8-GPU fairshare, campaigns roughly serialize by priority: **the first ~8–10 epitopes finish within
  36h; the long tail risks timing out mid-run and being lost**, with orphaned children.
- Partial mercy: the scientifically important passers (8PWW, 8UDZ, 5SY8, 8SOW, 11HK, 4DTG, 4DN4, 5VIG,
  9NCD) are mostly the *fast* round-1 campaigns, so they complete first.
- **[V] You cannot lengthen a running/pending job's walltime** — `scontrol update TimeLimit=` upward is
  operator-only (`Access/permission denied`); users can only *shorten* it. So walltime must be right **at
  submit time**: set it in the sbatch (now `14-00:00:00`, the compute max) and relaunch, never patch a
  live job. Effective GPU width is contention-dependent (~2–8), so a batch can drain anywhere from ~6 to
  ~13 days — hence maxing the controller walltime.
- **[M]** Prior lesson (`cluster-job-walltime`): size walltime from throughput + margin (the MPNN
  2h-timeout burn).

## 6. Filesystem (compute-relevant; full map in the `filesystem-map` memory)

- **[V]** `$WS = /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff` — **persistent**; campaign
  run dirs (`final_summary.csv`, `final_results.csv`, `designs.zip`) land here. `compute` mounts it.
- **[M]** `/scratch` is **ephemeral** — never leave long-lived artifacts there.
- **[V]** `$HOME` is NFS-shared across nodes → the `RFD4-Proteina/.venv` + `EPISCAF_*` tool paths resolve
  on GPU nodes with no per-child setup.
- **[V]** Weights/tools under `$TGEN = /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff`:
  `weights/huggingface`, `weights/rfd4_compile_cache.blob`, `tools/localcolabfold/...` (`EPISCAF_AF2_DATA`
  = the colabfold params dir; MSA uses the public server, no local DB).

---

## 7. The optimal-strategy playbook (what the platform should do)

Everything reduces to: **8 GPU-seconds/second is all we get — spend them on folding, never on idle
reservations or redundant MSA, and never hold a controller past what it can finish.**

1. **Never reserve a GPU you aren't computing on.** The CPU-controller + short `gpu:1` children design is
   correct: generation and folding each take exactly one GPU for exactly as long as they run, then
   release. Do not go back to multi-GPU/long-hold jobs. **[done — the controller]**

2. **Size fold chunks to the QOS wall, not to taste.** `axshort` is 2h; keep `fold_chunk_size ×
   per_fold_time` with a wide margin (now **4**). Re-tune if per-fold time changes (e.g. local MSA or
   single-sequence shrinks it → chunks can grow, fewer model reloads). **[done — chunk=4]**

3. **Match the number of in-flight campaigns to the controller walltime — or build resume.** The deepest
   present gap. Two robust fixes, pick one:
   - **(a) Resume-on-timeout (best).** The worker re-submits a controller that died without
     `terminal.json`; the controller resumes from on-disk state (`campaign.json`, `af2_selection_R<k>.csv`,
     `round_plan_R<k>.rds`, `run_scale.txt` already exist for this). Removes the walltime ceiling entirely.
   - **(b) Wave-sized submission.** Submit epitopes in waves where `wave_size × per-epitope-time <
     controller_walltime` (at ~8 GPUs and ~3–4h/epitope, **~8 per wave inside 36h**). Submit the next wave
     when the prior drains. Loses no epitopes, no resume code needed.
   - **Can't fix a running job:** lengthening `TimeLimit` is operator-only (confirmed denied). So a batch
     launched under too short a walltime must be **canceled and relaunched** with the corrected sbatch —
     cheap if caught early, so check the batch-vs-walltime math *before* or right after submit.

4. **Lengthen the controller walltime to the partition max going forward.** One-line change to
   `handoff_rfd4_controller.sbatch --time` once `compute` `MaxTime` is known. The controller is cheap
   (mostly sleeping), so a long walltime costs nothing and buys safety.

5. **Attack MSA — the one lever that beats the 8-GPU cap.** MSA is ~95% of per-fold time *and* the
   throttle. Removing it (single-sequence folding, `--msa-mode single_sequence`) makes each fold
   GPU-bound and seconds long, which **collapses the fan-out**: one GPU with the model loaded once can
   stream all designs (the in-house AF3 pipeline's proven model). This is the biggest efficiency win
   available, gated only on the ground-truth A/B (does single-seq change which designs pass?). Local MSA
   precompute (Phase C) is the fallback if MSA proves load-bearing. See the `msa-remote-vs-local` and
   `rfd4-controller-redesign` memories.

6. **Backfill posture.** Keep every job's CPU/mem footprint minimal so it backfills into gaps rather than
   waiting for a full node (verified: 2-core/8G instant, 16-core/32G parked 11h).

## 8. Open items to confirm (turn [?] into [V])

- `scontrol show partition compute | grep -iE 'maxtime|defaulttime'` — the controller walltime ceiling.
- `sacctmgr show assoc user=$USER format=account,maxtres%40,grptres%40` — the exact GPU cap + any others.
- `sacctmgr show qos format=name,maxwall,maxtres,flags` — is there a GPU QOS longer than `axshort`'s 2h?
- Per-fold time under **local MSA** and under **single-sequence** (to re-size chunks and decide topology).
- Full `sinfo` node/partition inventory (see §2) + exact GPU-cap value, to replace the [?] rows.

**Resolved this session:** lengthening a running job's `TimeLimit` is **operator-only** — users get
`Access/permission denied`. Walltime is a submit-time decision; a mis-sized batch is canceled + relaunched.
