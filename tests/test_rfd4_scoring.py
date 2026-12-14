#!/usr/bin/env python3
"""Scoring + clash math for the RFD4 engine.

PARITY GATE: the composite is checked against the six worked examples in
RFD4_pipeline_description (1).pdf section 4.2 (v7 target 0.6 A) -- our numbers must equal John's to
the doc's rounding. The clash tests exercise the strict count, the §3.3 shadow rule, and the §3.5
AOM rank-pool & soft clash gate.

Run:  /Users/bneff/micromamba/envs/bcell-repair/bin/python tests/test_rfd4_scoring.py
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episcaf_service.rfd4 import clash as C  # noqa: E402
from episcaf_service.rfd4 import config as CFG  # noqa: E402
from episcaf_service.rfd4 import geom as G  # noqa: E402
from episcaf_service.rfd4 import score as S  # noqa: E402


def test_sigmoid():
    assert abs(S.sigmoid(5, 5, 1.0) - 0.5) < 1e-12          # at the midpoint
    assert S.sigmoid(0, 5, 1.0) > S.sigmoid(10, 5, 1.0)     # lower-is-better: decreasing
    assert 0.0 <= S.sigmoid(1e6, 5, 12) <= 1e-9             # clipped, no overflow


def test_composite_worked_examples():
    # v7 section 4.2 table (target 0.6 A): (AFclashes, epitopeRMSD, overallRMSD, meanPAE) -> (base, gate, composite)
    cases = [
        ((0, 0.3, 0.8, 3.0), (0.914, 0.962, 2.839), True),
        ((2, 0.3, 0.8, 3.0), (0.812, 0.760, 2.332), True),
        ((0, 0.45, 1.5, 4.0), (0.840, 0.810, 2.460), True),
        ((0, 0.9, 1.0, 3.5), (0.716, 0.002, 0.720), False),
        ((3, 0.3, 1.0, 3.5), (0.718, 0.484, 1.687), False),
        ((12, 3.0, 4.0, 12.0), (0.001, 0.000, 0.001), False),
    ]
    for (clashes, epi, overall, pae), (want_base, want_gate, want_comp), want_pass in cases:
        got = S.composite_breakdown(clashes, epi, overall, pae)
        assert abs(got["base"] - want_base) < 2e-3, (clashes, epi, overall, pae, got["base"], want_base)
        assert abs(got["gate"] - want_gate) < 2e-3, (got["gate"], want_gate)
        assert abs(got["composite"] - want_comp) < 2e-3, (got["composite"], want_comp)
        assert S.passes(got["composite"]) is want_pass


def test_aom_soft_clash_gate_and_rank_pool():
    # At 3 clashes with good RMSDs/pAE, V7.RA gate is 0.5 (cannot pass: 1.687) whereas V7.AOM soft
    # gate (3.4, 0.4) keeps it higher (~0.54 gate -> >1.8) per §3.5.
    ra = S.composite_breakdown(3.0, 0.3, 0.8, 3.0, clash_method="antibody")
    aom = S.composite_breakdown(3.0, 0.3, 0.8, 3.0, clash_method="aom")
    assert aom["gate"] > ra["gate"]

    # mark_aom_rank_pool keeps ceil(1.3 * cap) lowest finite scores, ignoring NaNs
    flags = C.mark_aom_rank_pool([5.0, float("nan"), 1.0, 3.0, 2.0, 4.0], cap=2, pool_factor=1.3)
    assert flags == [False, False, True, True, True, False], flags
    assert C.mark_aom_rank_pool([], cap=10) == []
    assert C.mark_aom_rank_pool([1.0, 2.0], cap=0) == [False, False]


def test_v7_presets():
    ra = CFG.get_preset("v7")
    aom = CFG.get_preset("v7aom")
    assert ra == CFG.V7_RA and aom == CFG.V7_AOM
    assert ra.clash.backbone_threshold_antibody == 3 and ra.generation.round1_first_wave == 500
    assert ra.generation.target_scaffolds == 150 and ra.generation.max_generation_tries == 1000
    assert ra.composite.stop_top10_median == 2.6 and ra.generation.futility_after_round == 2
    assert aom.clash.clash_method == "aom" and aom.clash.aom_clash_filter_pool == 1.3
    assert aom.generation.round1_first_wave == 300 and aom.generation.target_scaffolds == 100
    assert aom.generation.max_rounds == 4 and aom.generation.futility_after_round is None
    assert aom.composite.stop_top10_median == 1.8
    assert CFG.DEFAULT.generation.noise_levels == (0.5, 0.8)


def test_composite_na_safe():
    assert S.composite(None, 0.3, 0.8, 3.0) is None           # missing clash -> NA
    assert S.composite(0, float("nan"), 0.8, 3.0) is None
    assert not S.passes(None)


def test_kabsch_recovers_transform():
    rng = np.random.default_rng(0)
    ref = rng.normal(size=(12, 3))
    # a known rotation + translation applied to ref
    theta = 0.7
    rot = np.array([[np.cos(theta), -np.sin(theta), 0],
                    [np.sin(theta), np.cos(theta), 0], [0, 0, 1]])
    mob = ref @ rot.T + np.array([5.0, -2.0, 1.0])
    assert G.kabsch_rmsd(ref, mob) < 1e-9                     # perfectly superposable
    assert G.kabsch_rmsd(ref, ref) < 1e-12


def _identity_epitope():
    # 4 backbone atoms; using the same coords for native and design gives an identity alignment
    epi = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    return epi, epi


def test_clash_strict_and_shadow():
    native_epi, design_epi = _identity_epitope()
    # two scaffold atoms (residues 1 and 2); atom 0 sits 3.0 A from an antibody atom (within 4.0)
    scaffold_xyz = np.array([[10.0, 0, 0], [100.0, 0, 0]], float)
    scaffold_resid = np.array([1, 2])
    antibody_xyz = np.array([[13.0, 0, 0]], float)            # 3.0 A from scaffold atom 0

    # no antigen -> strict only: residue 1 clashes
    shadow, strict = C.count_clashing_residues(design_epi, native_epi, scaffold_xyz, scaffold_resid,
                                               antibody_xyz, antigen_xyz=None)
    assert (shadow, strict) == (1, 1), (shadow, strict)

    # a native antigen atom coincident with scaffold atom 0 (d_ag=0<=1.5) and d_ab=3.0>=2.5 guard
    # -> the shadow rule excuses it: strict still 1, shadow 0
    antigen_xyz = np.array([[10.0, 0, 0]], float)
    shadow, strict = C.count_clashing_residues(design_epi, native_epi, scaffold_xyz, scaffold_resid,
                                               antibody_xyz, antigen_xyz=antigen_xyz)
    assert (shadow, strict) == (0, 1), (shadow, strict)


def test_clash_no_antibody_is_zero():
    native_epi, design_epi = _identity_epitope()
    shadow, strict = C.count_clashing_residues(design_epi, native_epi,
                                               np.array([[1.0, 2, 3]]), np.array([1]),
                                               antibody_xyz=np.empty((0, 3)))
    assert (shadow, strict) == (0, 0)


def test_backbone_prefilter():
    assert C.passes_backbone_prefilter(3) and not C.passes_backbone_prefilter(4)
    assert C.passes_backbone_prefilter(7, method="aom") and not C.passes_backbone_prefilter(8, method="aom")


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok  {t.__name__}")
    print(f"\n{len(tests)} passed")


if __name__ == "__main__":
    main()
