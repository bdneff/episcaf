#!/usr/bin/env python3
"""The seeded partial-diffusion ROUND LOOP (campaign.run_campaign, John §2.3) driven end-to-end with
the three cluster-only seams faked: RFD4 generation (subprocess), the CIF reader, and the structure
predictor. The round decisions come from the real rfd4/rounds.py primitives, so this test exercises
the LOOP WIRING: round 1 is de-novo, a seeded round re-noises the winners (correct parent_id/round/
partial_t), the run stops on success, and the per-round + per-campaign summary files are written.

Run:  PYTHONPATH=. /Users/bneff/micromamba/envs/bcell-repair/bin/python tests/test_rfd4_round_loop.py
"""
import csv
import itertools
import sys
import tempfile
import types
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episcaf_service.rfd4 import campaign as C  # noqa: E402
from episcaf_service.rfd4 import config as CFG  # noqa: E402
from episcaf_service.rfd4 import read as R  # noqa: E402

EPITOPE = "A:10-11"


def _small_cfg(slurm_mode=False):
    """Tiny scale so the loop is fast but still fans out: 2 scaffolds/round, 2 designs/job, 2 noise
    levels, de-novo composites below the pass bar but above the seed bar, children that pass."""
    comp = CFG.CompositeConfig(stop_top10_median=None, success_designs=3)
    gen = CFG.GenerationConfig(designs_per_job=2, target_scaffolds=2, max_scaffolds=8,
                               max_generation_tries=2, af2_cap_per_round=4, n_seeds_max=2,
                               noise_levels=(0.5, 0.8), seed_min_composite=0.5,
                               seed_min_separation=1.0, dedupe_rmsd=0.3, max_rounds=5,
                               seeded_total_jobs=0, futility_after_round=None)
    ex = CFG.ExecutionConfig(mode="slurm", fold_chunk_size=2, poll_seconds=0) if slurm_mode \
        else CFG.ExecutionConfig()
    return CFG.EngineConfig(composite=comp, generation=gen, execution=ex)


def _install_fakes(monkey: list, slurm_mode: bool = False):
    """Patch the cluster-only seams on the campaign module; record originals for teardown. When
    slurm_mode, also fake the SLURM child-job submission so the controller path runs without a cluster:
    generation 'child jobs' write their CIFs synchronously, and the fold array is faked to feed
    ingest_af2 the same FoldResult the in-process predictor would produce."""
    kcount = itertools.count()

    def fake_run(argv, check=True):
        out_dir = next(a.split("=", 1)[1] for a in argv if a.startswith("out_dir="))
        nrep = int(next(a.split("=", 1)[1] for a in argv if a.startswith("num_replicates=")))
        base = Path(out_dir) / "inference_samples"
        for i in range(nrep):
            d = base / f"s{i}"
            d.mkdir(parents=True, exist_ok=True)
            (d / f"{i}_generated.cif").write_text("fake")
        return types.SimpleNamespace(returncode=0)

    def fake_read_cif(path):
        d = R.RFD4Design(atoms=(R.Atom(1, "CA", "C", "ALA", (0, 0, 0)),
                                R.Atom(2, "CA", "C", "LEU", (10, 0, 0))),
                         epitope_seq_ids=(1,), native_of={1: ("A", 10)})
        d._k = next(kcount)                         # unique id -> distinct ca, scheduled composite
        return d

    def fake_ca(design, *a, **k):
        return np.full((4, 3), float(design._k) * 10.0)   # distinct per design (>1 A apart)

    def fake_eval(design, native, af2_struct, mean_pae, antibody_chains, epitope_native, cfg, af2_chain="A"):
        comp = 0.6 if design._k < 2 else 2.0        # round-1 de-novo seeds (0.6); children pass (2.0)
        return {"epitope_rmsd": 0.3, "overall_rmsd": 0.8, "overall_pae": 3.0,
                "af_clashes": 0, "af_clashes_strict": 0, "composite": comp}

    class FakePredictor:
        def predict(self, seq, did, out_dir, gpu=None):
            return types.SimpleNamespace(model_pdb=f"{did}.pdb", mean_pae=3.0, out_dir=None)

    patches = {
        (C, "evaluate_design"): fake_eval,
        (C, "backbone_prefilter_clashes"): lambda *a, **k: 0,
        (C, "design_ca_native_frame"): fake_ca,
        (C, "af2_ca_native_frame"): fake_ca,
        (C.subprocess, "run"): fake_run,
        (C.read, "read_rfd4_cif"): fake_read_cif,
        (C.read, "read_pdb"): lambda path: R.Structure(atoms=[]),
        (C.generate, "ensure_cif"): lambda path, out_dir=None: str(path),
        (C.viewer, "write_viewer_files"): lambda *a, **k: None,
        (C.viewer, "parse_pdb"): lambda path: [{"chain": "A"}],   # single-chain antigen -> non-compact path
    }
    if slurm_mode:
        def fake_submit_gen(argv, cwd, ex, name):
            fake_run(argv)                                        # the 'child job' writes the CIFs
            return "genjob"

        def fake_ingest(od, did):                                 # what the fold array would have left
            return types.SimpleNamespace(model_pdb=f"{did}.pdb", mean_pae=3.0, out_dir=None)

        patches.update({
            (C.slurm, "submit_generation"): fake_submit_gen,
            (C.slurm, "wait_one"): lambda jid, poll=0: "done",
            (C.slurm, "submit_fold_array"): lambda cd, ad, n, ex, cwd, name: "foldjob",
            (C.slurm, "wait_array"): lambda jid, poll=0, progress=None: (0, 0),
            (C.fold, "ingest_af2"): fake_ingest,
        })
    for (obj, name), fn in patches.items():
        monkey.append((obj, name, getattr(obj, name)))
        setattr(obj, name, fn)
    return FakePredictor()


def _run(out: Path, slurm_mode: bool = False):
    """Run one faked campaign into `out` (kept alive by the caller for file assertions)."""
    monkey = []
    predictor = _install_fakes(monkey, slurm_mode)
    try:
        return C.run_campaign("antigen.pdb", EPITOPE, str(out), predictor=predictor,
                              antibody_chains=("H",), cfg=_small_cfg(slurm_mode))
    finally:
        for obj, name, orig in monkey:
            setattr(obj, name, orig)


def test_round_loop_seeds_and_stops():
    with tempfile.TemporaryDirectory() as d:
        results = _run(Path(d) / "run")
    r1 = [r for r in results if r.round == 1]
    r2 = [r for r in results if r.round == 2]
    assert r1 and all(r.job_type == "denovo" and r.parent_id == "" for r in r1), r1
    assert r2 and all(r.job_type == "partial" for r in r2), r2
    assert all(r.parent_id in {x.design_id for x in r1} for r in r2), "children must point at round-1 seeds"
    assert all(r.partial_t in (0.5, 0.8) for r in r2), "children carry their noise level"
    assert max(r.round for r in results) == 2, "should stop at round 2 once 3 designs pass"


def test_round_loop_slurm_mode_matches_inprocess():
    """The controller (execution=slurm) path drives the same round loop via faked child jobs and must
    produce the same result shape as in-process: de-novo round 1, a seeded round whose children point at
    round-1 seeds and carry their noise, stopping at round 2."""
    with tempfile.TemporaryDirectory() as d:
        results = _run(Path(d) / "run", slurm_mode=True)
    r1 = [r for r in results if r.round == 1]
    r2 = [r for r in results if r.round == 2]
    assert r1 and all(r.job_type == "denovo" and r.parent_id == "" for r in r1), r1
    assert r2 and all(r.job_type == "partial" for r in r2), r2
    assert all(r.parent_id in {x.design_id for x in r1} for r in r2), "children must point at round-1 seeds"
    assert all(r.partial_t in (0.5, 0.8) for r in r2), "children carry their noise level"
    assert max(r.round for r in results) == 2, "should stop at round 2 once 3 designs pass"


def test_round_loop_writes_summary_files():
    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "run"
        _run(out)
        assert (out / "rounds_summary.csv").is_file()
        assert (out / "final_summary.csv").is_file()
        assert (out / "af2_selection_R1.csv").is_file() and (out / "af2_selection_R2.csv").is_file()

        rounds = list(csv.DictReader((out / "rounds_summary.csv").open()))
        assert [r["job_type"] for r in rounds] == ["denovo", "partial"], rounds

        summ = next(csv.DictReader((out / "final_summary.csv").open()))
        assert summ["rounds"] == "2"
        assert int(summ["designs_pass"]) >= 3, summ
        # top-10 are the passing children; they descend from the two round-1 de-novo seeds
        assert summ["distinct_progenitors_top10"] == "2", summ

        header = (out / "final_results.csv").read_text().splitlines()[0]
        for col in ("round", "job_type", "parent_id", "partial_t"):
            assert col in header, header


def test_v7_mixed_seeded_round_and_futility_stop():
    """Verify v7 seeded round mixes partial children + fresh de-novo + reservoir fill and stops on futility."""
    comp = CFG.CompositeConfig(stop_top10_median=2.6, success_designs=None)
    gen = CFG.GenerationConfig(
        designs_per_job=2, target_scaffolds=2, max_scaffolds=10,
        max_generation_tries=4, round1_first_wave=4, round1_designs_per_job=4,
        af2_cap_per_round=6, af2_children_max_per_round=4, af2_denovo_max_per_round=2,
        seeded_total_jobs=5, n_seeds_max=2, noise_levels=(0.5, 0.8),
        seed_min_composite=0.5, seed_min_separation=1.0, dedupe_rmsd=0.3,
        max_rounds=5, futility_after_round=2, futility_composite=0.8, use_reservoir=True,
    )
    cfg = CFG.EngineConfig(composite=comp, generation=gen)
    monkey = []
    predictor = _install_fakes(monkey)
    # Override fake_eval so all composites are 0.65 (above seed_min 0.5, below futility 0.8)
    orig_eval = C.evaluate_design
    C.evaluate_design = lambda *a, **k: {
        "epitope_rmsd": 0.3, "overall_rmsd": 0.8, "overall_pae": 3.0,
        "af_clashes": 0, "af_clashes_strict": 0, "composite": 0.65,
    }
    try:
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "v7_run"
            results = C.run_campaign("antigen.pdb", EPITOPE, str(out), predictor=predictor,
                                     antibody_chains=("H",), cfg=cfg)
            r2 = [r for r in results if r.round == 2]
            assert any(r.job_type == "partial" for r in r2)
            assert any(r.job_type == "denovo" for r in r2)
            summ = next(csv.DictReader((out / "final_summary.csv").open()))
            assert summ["rounds"] == "2"
            assert summ["stop_reason"] == "futility"
    finally:
        C.evaluate_design = orig_eval
        for obj, name, orig in monkey:
            setattr(obj, name, orig)


def test_no_antibody_pilot_uses_aom_prefilter_and_gold_composite():
    """Pilot default (clash_method='antibody') with antibody_chains=() must still AOM prefilter
    3x over-generated backbones, reject None scores, and score via aom_clashes (not raw s_p1_free)."""
    from episcaf_analysis.aomclash import score as aom_mod
    from episcaf_service.rfd4 import score as rfd4_score

    gen = CFG.GenerationConfig(
        designs_per_job=2, target_scaffolds=2, max_scaffolds=8,
        max_generation_tries=6, round1_first_wave=None, round1_designs_per_job=6,
        af2_cap_per_round=4, seeded_total_jobs=0, max_rounds=1,
        use_reservoir=True, futility_after_round=None,
    )
    cfg = CFG.EngineConfig(
        clash=CFG.ClashConfig(clash_method="antibody", aom_clash_filter_pool=1.3),
        composite=CFG.CompositeConfig(stop_top10_median=None, success_designs=None),
        generation=gen,
    )
    monkey = []
    predictor = _install_fakes(monkey)

    def rich_cif(path):
        atoms = (
            R.Atom(0, "CA", "C", "GLY", (0, 0, 0)),
            R.Atom(1, "N", "N", "ALA", (9, 0, 0)),
            R.Atom(1, "CA", "C", "ALA", (10, 0, 0)),
            R.Atom(1, "C", "C", "ALA", (11, 0, 0)),
            R.Atom(1, "O", "O", "ALA", (11, 1, 0)),
            R.Atom(2, "N", "N", "LEU", (19, 0, 0)),
            R.Atom(2, "CA", "C", "LEU", (20, 0, 0)),
            R.Atom(2, "C", "C", "LEU", (21, 0, 0)),
            R.Atom(2, "O", "O", "LEU", (21, 1, 0)),
        )
        d = R.RFD4Design(atoms=atoms, epitope_seq_ids=(1, 2), native_of={1: ("A", 10), 2: ("A", 11)})
        d._k = int(Path(path).stem.split("_")[0])
        return d

    def rich_pdb(path):
        return R.Structure(atoms=[
            R.Atom(1, "CA", "C", "GLY", (0, 0, 0), "A"),
            R.Atom(2, "CA", "C", "ALA", (10, 0, 0), "A"),
            R.Atom(3, "CA", "C", "LEU", (20, 0, 0), "A"),
            R.Atom(10, "CA", "C", "ALA", (10, 0, 0), "A"),
            R.Atom(11, "CA", "C", "LEU", (20, 0, 0), "A"),
        ])

    # 6 generated backbones: distinct AOM predicted clashes + one None that must be excluded
    bb_ests = [9.0, 0.2, 5.0, 0.5, None, 1.0]
    bb_calls = []

    def fake_predict(target, design, epi_pos, segs=()):
        if isinstance(design, list):
            idx = len(bb_calls)
            bb_calls.append(idx)
            est = bb_ests[idx]
            if est is None:
                raise RuntimeError("unscorable backbone")
            return est, est * 40.0
        # AF2 scoring: distinct raw s_p1_free (20.0) vs predicted clash estimate (0.5)
        return 0.5, 20.0

    for (obj, name, fn) in [
        (C.viewer, "parse_pdb", lambda path: [{"chain": "A", "resi": 10, "elem": "C", "x": 10.0, "y": 0.0, "z": 0.0}]),
        (C.read, "read_rfd4_cif", rich_cif),
        (C.read, "read_pdb", rich_pdb),
        (aom_mod, "build_target", lambda *a, **k: object()),
        (aom_mod, "aomclash_predict", fake_predict),
    ]:
        monkey.append((obj, name, getattr(obj, name)))
        setattr(obj, name, fn)

    try:
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "no_ab_run"
            results = C.run_campaign("antigen.pdb", EPITOPE, str(out), predictor=predictor,
                                     antibody_chains=(), cfg=cfg)
            assert len(bb_calls) == 6, f"expected 3x first wave (6 backbones), got {len(bb_calls)}"
            # ceil(1.3 * 2) = 3 kept from [9.0, 0.2, 5.0, 0.5, None, 1.0] -> {0.2, 0.5, 1.0}
            assert len(results) == 2
            assert {r.aom_clashes for r in results} == {0.5}
            assert {r.aom_s_p1_free for r in results} == {20.0}
            expected_comp = rfd4_score.composite(0.5, 0.3, 0.8, 3.0, cfg.composite, clash_method="aom")
            wrong_raw_comp = rfd4_score.composite(20.0, 0.3, 0.8, 3.0, cfg.composite, clash_method="aom")
            for r in results:
                assert abs(r.composite - expected_comp) < 1e-9, (r.composite, expected_comp)
                assert abs(r.composite - wrong_raw_comp) > 0.5
            sel_rows = list(csv.DictReader((out / "af2_selection_R1.csv").open()))
            assert all(float(row["backbone_aom"]) in (0.2, 0.5, 1.0) for row in sel_rows), sel_rows
    finally:
        for obj, name, orig in reversed(monkey):
            setattr(obj, name, orig)


def test_no_antibody_aom_failure_sets_composite_none():
    """When AOM prediction fails on a no-antibody design, composite must be None (no silent 0-clash bonus)."""
    import logging
    from episcaf_analysis.aomclash import score as aom_mod

    gen = CFG.GenerationConfig(
        designs_per_job=2, target_scaffolds=2, max_scaffolds=4,
        max_generation_tries=2, round1_first_wave=2, round1_designs_per_job=2,
        seeded_total_jobs=0, max_rounds=1, use_reservoir=False, futility_after_round=None,
    )
    cfg = CFG.EngineConfig(
        clash=CFG.ClashConfig(clash_method="aom"),
        composite=CFG.CompositeConfig(stop_top10_median=None, success_designs=None),
        generation=gen,
    )
    monkey = []
    predictor = _install_fakes(monkey)

    def fail_predict(*a, **k):
        raise RuntimeError("aom boom")

    for (obj, name, fn) in [
        (C.viewer, "parse_pdb", lambda path: [{"chain": "A", "resi": 10, "elem": "C", "x": 10.0, "y": 0.0, "z": 0.0}]),
        (aom_mod, "build_target", lambda *a, **k: None),
        (aom_mod, "aomclash_predict", fail_predict),
    ]:
        monkey.append((obj, name, getattr(obj, name)))
        setattr(obj, name, fn)

    records = []

    class _Capture(logging.Handler):
        def emit(self, record):
            records.append(record.getMessage())

    handler = _Capture()
    C.logger.addHandler(handler)
    try:
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "fail_aom"
            results = C.run_campaign("antigen.pdb", EPITOPE, str(out), predictor=predictor,
                                     antibody_chains=(), cfg=cfg)
            assert results == [] or all(r.composite is None for r in results), results
            # Check direct failure during AF2 scoring as well
            aom_mod.build_target = lambda *a, **k: object()
            def two_res_cif(path):
                d_cif = R.RFD4Design(
                    atoms=(R.Atom(1, "CA", "C", "ALA", (0, 0, 0)), R.Atom(2, "CA", "C", "LEU", (10, 0, 0))),
                    epitope_seq_ids=(1, 2), native_of={1: ("A", 10), 2: ("A", 11)},
                )
                d_cif._k = int(Path(path).stem.split("_")[0])
                return d_cif
            C.read.read_rfd4_cif = two_res_cif
            C.read.read_pdb = lambda path: R.Structure(atoms=[
                R.Atom(1, "CA", "C", "ALA", (0, 0, 0), "A"),
                R.Atom(2, "CA", "C", "LEU", (10, 0, 0), "A"),
            ])
            # mark_aom_rank_pool won't select None backbones, so force backbone_aom via one passing mock
            calls = {"n": 0}
            def bb_ok_af2_fail(target, design, epi_pos, segs=()):
                calls["n"] += 1
                if isinstance(design, list):
                    return 0.5, 1.0
                raise RuntimeError("af2 aom crash")
            aom_mod.aomclash_predict = bb_ok_af2_fail
            results2 = C.run_campaign("antigen.pdb", EPITOPE, str(Path(d) / "fail_af2_aom"),
                                      predictor=predictor, antibody_chains=(), cfg=cfg)
            assert len(results2) == 2
            assert all(r.composite is None and r.aom_clashes is None for r in results2), results2
            assert any("AOMclash prediction failed" in m for m in records), records
    finally:
        C.logger.removeHandler(handler)
        for obj, name, orig in reversed(monkey):
            setattr(obj, name, orig)


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok   {t.__name__}")
    print(f"\n{len(tests)}/{len(tests)} passed")


if __name__ == "__main__":
    main()
