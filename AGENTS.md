# AGENTS.md

Operating contract for any coding agent in this repo (Codex and others). This project is
model-agnostic: the same rules and the same living record apply whoever is driving.

**The contract lives in `CLAUDE.md` (repo root). Read it; it governs how to work here.** When
working under `episcaf_v3/`, also read `episcaf_v3/CLAUDE.md` (the v3-specific contract). This
file does not restate them; it points to them so they don't drift.

**To get oriented, read `HANDOFF.md` (repo root) and the five LaTeX/PDF guides in `handbook/`.**
`HANDOFF.md` maps where everything lives and the current open work; historical v2 markdown notes
live in `archive/docs/`. Start there, then follow its pointers.

The four rules that catch people out:
1. **One step at a time, logged.** In v3, nothing is a standard until it's a dated entry in
   `episcaf_v3/docs/DECISIONS.md` with a rationale and a reproducible check.
2. **Reproducible by construction.** Every number/figure regenerable by a named committed
   script; verify against real files, never assert from memory.
3. **Do not drive the cluster.** The user runs all Gemini/SLURM jobs (GROMACS, RFdiffusion,
   AlphaFold3, MM-GBSA). You stage inputs + configs, commit, push, and hand off exact commands.
4. **Make decision-driving evidence obvious to future sessions.** Whenever an experiment,
   ablation, or benchmark settles a design choice (especially one that contradicts generic
   textbook assumptions), add a one-line entry with its source file under "Settled empirical
   facts" below so every future session, fork, or compaction sees it without digging.

## Settled empirical facts (override generic priors)
- **AF2 scoring of grafted RFD4 scaffolds requires MSA:** grafted native epitope segments
  (20-40+ aa) carry real evolutionary signal. In the rounds-matched 24-epitope ablation
  (`results/rfd4_gemini_vs_tamarind.tex`, `<=5` rounds), Tamarind with MSA passed 9/24 targets
  (158 designs) vs. 5/23 (88 designs) without MSA, with MSA-dependent targets (`11HK`, `5VIG`,
  `9NCD`) collapsing to ~0.7 without MSA. Do not assume de novo epitope scaffolds run
  single-sequence.
- **Local ColabFold MSA storage:** `uniref30_2302` alone indexes to ~400 GB and needs a ~1 TB
  mounted block disk (`episcaf_service/gcloud/uniref30_launch.sh`); adding `colabfold_envdb`
  needs ~3 TB. Live `mmseqs` searches require mounted block storage rather than object storage
  alone.
- **PepSeq IVTT chemistry:** scaffolds are expressed in a reducing bacterial cell-free extract
  lacking eukaryotic glycosylation machinery and ER disulfide isomerases. Prospective
  conformational mAb targets must avoid required glycans or disulfide-locked loops and be
  confirmed WB-negative (denaturing/reducing Western blot negative, native-positive).
- **DP4 binding model and composite score (`results/dp4_ml/dp4_ml_findings.tex`, `scripts/binding_v1b_heldout.py`):**
  refitting logistic regression on the 4 static design metrics barely moves grouped-CV ROC-AUC
  (`0.741` vs `0.733` for the hand-set composite), and tree interactions hurt out-of-fold (`0.846`
  depth-1 additive stumps vs `0.822` to `0.783` deeper trees). The lift to `~0.83` comes from
  native epitope secondary structure and bound-state crystal rigidity (`epi_bfac_z`, holo GNM),
  whereas static apo GNM shows no separation (`p = 0.76`) and the composite loses signal on loopy
  epitopes (`r = +0.03` vs `+0.23` helical). Always compute paired CIs clustered at the
  independent epitope level (`n = 56`), never across repeated CV folds.
- **RFD4 v7 partial diffusion and `V7.AOM` clash scaling (`episcaf_service/rfd4/config.py`, synced to `AltinLab/epitope-universe` `d8c0594`):**
  noise fraction `0.3` produced `0/3,219` children clearing `0.3 A` CA-RMSD deduplication (use
  `0.5` and `0.8` only). Under `V7.AOM`, `aomclash_model.pkl` has systematic per-epitope level
  shifts (pre-filter by within-epitope `1.3x` rank pool, never a fixed cutoff), and its
  expectation-fitted soft clash gate `(3.4, 0.4)` caps AOM composite scores at `2.554`, requiring
  a `1.8` top-10 median stop instead of `2.6`.
