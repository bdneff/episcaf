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


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok   {t.__name__}")
    print(f"\n{len(tests)}/{len(tests)} passed")


if __name__ == "__main__":
    main()
