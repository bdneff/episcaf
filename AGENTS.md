# AGENTS.md

Operating contract for any coding agent in this repo (Codex and others). This project is
model-agnostic: the same rules and the same living record apply whoever is driving.

**The contract lives in `CLAUDE.md` (repo root). Read it; it governs how to work here.** When
working under `episcaf_v3/`, also read `episcaf_v3/CLAUDE.md` (the v3-specific contract). This
file does not restate them; it points to them so they don't drift.

**To get oriented, read `docs/HANDOFF.md`.** It maps what this project is, what "v3" is and
why, where everything lives, and the current open work. Start there, then follow its pointers.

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
