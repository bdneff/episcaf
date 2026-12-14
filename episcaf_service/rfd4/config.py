"""Tunable dials for the RFD4 engine — the single place thresholds and weights live.

Mirrors the project convention that scorer weights are dials, not code (cf.
episcaf_analysis/presets.py). Values are ported verbatim from John's campaign_args.R /
RFD4_pipeline_description.pdf so our numbers match his reference (the parity gate). The
COMPOSITE block is Brandon's scoring design; keep the provenance note if you retune it.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# --- fixed campaign geometry (tamarind.R top block) ---
PROTEIN_LENGTH = 103          # total designed length, epitope residues included


# --- clash filter (section 3; clash_method.R) ---
@dataclass(frozen=True)
class ClashConfig:
    af_clash_cutoff: float = 4.0        # a scaffold heavy atom clashes within this of the antibody
    shadow: float = 1.5                 # clash_antigen_shadow_angstrom: within this of a native
                                        #   antigen atom -> the position is antibody-compatible
    guard: float = 2.5                  # clash_overlap_guard_angstrom: closer than this to the
                                        #   antibody is a genuine overlap, shadow rule does not excuse it
    backbone_threshold_antibody: int = 3   # drop a backbone with more clashing residues (pre-AF2, §3.4)
    backbone_threshold_aom: int = 7        # fallback fixed cutoff when rank-pool is not used
    clash_method: str = "antibody"         # "antibody" (V7.RA) | "aom" (V7.AOM)
    aom_clash_filter_pool: float = 1.3     # §1.1 / §3.5: keep best ceil(pool * cap) AOM backbones


# --- composite score (section 4). Brandon's design. s(x;m,k)=1/(1+exp(k*(x-m))), lower-is-better. ---
@dataclass(frozen=True)
class CompositeConfig:
    epitope_rmsd_target: float = 0.6    # t: centres the epitope terms (v7 §1.1 / §4.1)
    success_composite: float = 1.8      # a design "passes" at/above this
    success_designs: int | None = None  # v7 default off; stop rules read stop_top10_median instead
    stop_top10_median: float | None = 2.6   # §1.3: V7.RA=2.6, V7.AOM=1.8
    pass_bonus: float = 2.0             # composite = base + pass_bonus * gate
    gate_steepness: float = 12.0        # epitope RMSD gate steepness = gate_steepness / t

    # base term weights (sum to 1.0): accessibility(AFclashes), epitope_rmsd, overall_rmsd, pae
    w_clash: float = 0.45
    w_epitope_rmsd: float = 0.25
    w_overall_rmsd: float = 0.20
    w_pae: float = 0.10

    # base-term sigmoid (midpoint, steepness); epitope terms derive from the target t
    base_clash: tuple[float, float] = (3.0, 0.8)
    base_overall_rmsd: tuple[float, float] = (2.0, 4.0)
    base_pae: tuple[float, float] = (5.0, 0.8)
    # epitope base: (t, 4.0/t); gate epitope: (t, gate_steepness/t). Computed in score.py from target.

    # gate (midpoint, steepness) tuples (§4.1 & §3.5)
    gate_overall_rmsd: tuple[float, float] = (2.0, 6.0)
    gate_pae: tuple[float, float] = (5.0, 2.4)
    gate_clash: tuple[float, float] = (3.0, 1.2)
    gate_clash_aom: tuple[float, float] = (3.4, 0.4)


# --- generation defaults. PILOT SCALE keeps small default target_scaffolds=32; V7_RA / V7_AOM
# presets below match John Altin's locked v7 production scales (§1.3, commit d8c0594). ---
@dataclass(frozen=True)
class GenerationConfig:
    designs_per_job: int = 8            # seeded-round RFD4 batch size (numDesigns)
    round1_designs_per_job: int = 100   # §1.1 / §1.3 Round-1 RFD4 batch size
    round1_first_wave: int | None = None   # None -> target_scaffolds; V7.RA=500, V7.AOM=300
    sampling_effort: str = "thinking_high"   # thinking_low|medium|high
    unindex_motif: bool = True          # model places the islands (C_CRDGRP, not absolute coords)
    fix_motif_sequence: bool = True     # keep the native epitope sequence (C_SEQ)
    refold_designs: bool = False        # RFD4's own refolder off; AF2 is the structure-prediction step
    # --- phase 3: seeded partial-diffusion rounds (John §1.3/§2.3, locked v7 rules) ---
    noise_levels: tuple[float, ...] = (0.5, 0.8)   # §1.3 / §7: 0.3 dropped (0/3,219 passed dedupe)
    max_rounds: int = 5                 # §1.3 max_rounds (V7.RA=5, V7.AOM=4)
    n_seeds_max: int = 5                # §1.3 n_seeds_max: seeds carried to the next round (best-scoring)
    seed_min_composite: float = 0.5     # §1.3 seed_min_composite: a design must beat this to seed
    seed_min_separation: float = 1.0    # §1.3 seed_min_separation: seeds >= this CA RMSD apart (Å)
    dedupe_rmsd: float = 0.3            # §1.3 dedupe_rmsd: drop a child within this CA RMSD of a kept design (Å)
    af2_cap_per_round: int = 150        # §1.3 af2_cap_per_round: most designs scored per seeded round
    af2_children_max_per_round: int = 100   # §1.3 / §2.3 farthest-point child cap
    af2_denovo_max_per_round: int = 50  # §1.3 fresh de-novo scored per seeded round
    seeded_total_jobs: int = 25         # §1.3 / §2.3: child jobs + de-novo jobs per seeded round
    use_reservoir: bool = True          # §1.3 unscored survivors wait in reservoir for later rounds
    futility_after_round: int | None = 2   # §1.3 stop after this round if best composite < threshold
    futility_composite: float = 0.8
    random_seed_base: int = 103         # §1.3: random selections seeded by 103 + round_idx
    seed_pool_all_rounds: bool = True   # §1.3 seed_pool=all_rounds: seeds re-picked from every design scored so far

    # --- scaffold budget (the user-facing knob) ---
    # The user asks for N scaffolds to carry into the structure-prediction step (AF2, ~95% of cost).
    # RFD4 generation is cheap, so backbone-clashing designs are NOT counted against N: we over-generate
    # until N clash-free backbones exist, capped at `max_generation_tries` RFD4 designs. Only clash-free
    # backbones are folded — if fewer than N pass within the cap, we fold just those (never pad AF2 with
    # clashing backbones; a clashing backbone is a wasted fold).
    target_scaffolds: int = 32          # default N (user-chosen; folded by the structure-prediction step)
    max_scaffolds: int = 320            # upper bound the UI allows for N; 320 to run John's §6 ~300 scale
    max_generation_tries: int = 1024    # hard cap on RFD4 designs generated per run. Generation is cheap
                                        # (~4.8 s/design measured), so over-generate freely to find N
                                        # clash-free survivors even on hard epitopes before filling.

    # Compact input (John §1.1/§2.1): feed RFD4 a single-chain antigen with the epitope residues alone,
    # renumbered from 1 with `compact_gap` between islands. None = auto (on for multi-chain / high-resnum
    # epitopes, off otherwise); True/False forces it. Transparent to scoring (motif map remaps by order).
    compact_input: bool | None = None
    compact_gap: int = 9


# --- structure-prediction step (a pluggable foundation-model seam; §1.4) ---
# The backend is swappable: AF2/ColabFold (validate the port against John here — the composite is
# AF2-CALIBRATED), then AF3 (better; already on Gemini; non-commercial only) or Boltz-2 (Apache,
# commercial-safe). Swapping the backend needs the composite dials above re-validated for that
# backend's PAE/confidence scale — a tuning pass, not a code change.
@dataclass(frozen=True)
class PredictorConfig:
    backend: str = "af2"                # "af2" | "af3" | "boltz"
    # AF2/ColabFold settings (John's §1.4): 5 models, 3 recycles, no relax, MSA on, no templates
    num_models: int = 5
    num_recycles: int = 3
    num_relax: int = 0
    use_msa: bool = True
    template_mode: str = "none"
    choose_best: bool = True            # keep rank_001
    # Fold the selected N designs concurrently across this many GPUs in the one SLURM job (each design's
    # colabfold subprocess pinned to a GPU). 1 = serial (default; unchanged behavior). Set > 1 only when
    # the job is allocated that many GPUs (--gres=gpu:N); the data-mover worker still tracks one job.
    fold_workers: int = 1


# --- execution topology (how the round loop's GPU work runs). "inprocess" = today's behavior: one job
# does generation + folding + scoring in-process (and folds concurrently across fold_workers GPUs).
# "slurm" = the controller: this process runs on a CPU slot and delegates GPU work to short child jobs
# it submits and polls — a gpu:1 generation job per wave, then a gpu:1 FOLD ARRAY (one task per chunk of
# designs, backfilling across the cluster). Scoring stays on the controller (CPU). See
# docs/RFD4_CONTROLLER_REDESIGN.md. The in-process path is unchanged and stays the default. ---
@dataclass(frozen=True)
class ExecutionConfig:
    mode: str = "inprocess"             # "inprocess" | "slurm"
    fold_chunk_size: int = 4            # designs per fold ARRAY task — amortizes the colabfold weight
                                        # load (tens of s). Must keep chunk x per_fold_time < fold QOS
                                        # walltime. Measured on the 8UDZ canary (2026-12-03): remote MSA
                                        # throttles at the ~8-GPU account cap → a chunk of 8 ran up to
                                        # 1:15:38 (0 timeouts, ~45 min under the 2h axshort wall). Set to
                                        # 4 so a straggler stays well clear of the wall over a multi-day
                                        # 24-epitope run (worst-case ~35–40 min); costs a bit more weight
                                        # reload, negligible since MSA is ~95% of per-fold time.
    array_concurrency_cap: int = 64     # %cap on the fold array (max tasks running at once)
    poll_seconds: int = 20             # how often the controller polls child-job state
    # generation child job (one GPU, short)
    gen_partition: str = "gpu-a100"
    gen_gres: str = "gpu:1"
    gen_qos: str = "axshort"
    gen_time: str = "02:00:00"
    # fold array tasks (one GPU each, short)
    fold_partition: str = "gpu-a100"
    fold_gres: str = "gpu:1"
    fold_qos: str = "axshort"
    fold_time: str = "02:00:00"


@dataclass(frozen=True)
class EngineConfig:
    protein_length: int = PROTEIN_LENGTH
    clash: ClashConfig = field(default_factory=ClashConfig)
    composite: CompositeConfig = field(default_factory=CompositeConfig)
    generation: GenerationConfig = field(default_factory=GenerationConfig)
    predictor: PredictorConfig = field(default_factory=PredictorConfig)
    execution: ExecutionConfig = field(default_factory=ExecutionConfig)


DEFAULT = EngineConfig()

V7_RA = EngineConfig(
    clash=ClashConfig(clash_method="antibody", backbone_threshold_antibody=3),
    composite=CompositeConfig(stop_top10_median=2.6, success_designs=None),
    generation=GenerationConfig(
        target_scaffolds=150,
        max_scaffolds=320,
        max_generation_tries=1000,
        round1_first_wave=500,
        round1_designs_per_job=100,
        max_rounds=5,
        af2_cap_per_round=150,
        af2_children_max_per_round=100,
        af2_denovo_max_per_round=50,
        seeded_total_jobs=25,
        use_reservoir=True,
        futility_after_round=2,
        futility_composite=0.8,
    ),
)

V7_AOM = EngineConfig(
    clash=ClashConfig(clash_method="aom", aom_clash_filter_pool=1.3),
    composite=CompositeConfig(stop_top10_median=1.8, success_designs=None),
    generation=GenerationConfig(
        target_scaffolds=100,
        max_scaffolds=320,
        max_generation_tries=300,
        round1_first_wave=300,
        round1_designs_per_job=100,
        max_rounds=4,
        af2_cap_per_round=150,
        af2_children_max_per_round=100,
        af2_denovo_max_per_round=50,
        seeded_total_jobs=25,
        use_reservoir=True,
        futility_after_round=None,
    ),
)

PRESETS = {
    "pilot": DEFAULT,
    "v7": V7_RA,
    "v7.ra": V7_RA,
    "v7_ra": V7_RA,
    "v7aom": V7_AOM,
    "v7.aom": V7_AOM,
    "v7_aom": V7_AOM,
}


def get_preset(name: str) -> EngineConfig:
    """Look up a named EngineConfig preset (case-insensitive)."""
    key = str(name).strip().lower()
    if key not in PRESETS:
        raise ValueError(f"unknown preset {name!r}; expected one of {sorted(PRESETS)}")
    return PRESETS[key]
