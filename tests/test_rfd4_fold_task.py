#!/usr/bin/env python3
"""The fold-array task (rfd4/fold_task.py). ColabFold is faked (writes the rank_001 file a real fold
would), so no GPU. Checks chunk parsing, per-design folding, idempotent skip, and the exit codes the
array uses. Run: PYTHONPATH=. <numpy-python> tests/test_rfd4_fold_task.py
"""
import json
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episcaf_service.rfd4 import fold, fold_task  # noqa: E402


class _FakePredictor:
    """Fakes the colabfold backend: predict_many() is the batched chunk call fold_task uses; predict()
    is the per-design fallback. Both write the rank_001 PDB a real run would leave. `raise_batch`
    simulates the whole colabfold call crashing (forces the per-design fallback); `fail_ids` are
    designs that produce no output (batch) / raise (per-design)."""
    def __init__(self, fail_ids=(), raise_batch=False):
        self.calls = []            # per-design predict() ids (the fallback path)
        self.batch_calls = []      # predict_many() invocations, each a list of ids
        self.fail_ids = set(fail_ids)
        self.raise_batch = raise_batch

    def _write(self, did, workdir):
        od = Path(workdir) / f"{did}_af2"
        od.mkdir(parents=True, exist_ok=True)
        (od / f"{did}_unrelaxed_rank_001_model_1.pdb").write_text("ATOM\n")

    def predict_many(self, items, workdir, gpu=None):
        if self.raise_batch:
            raise RuntimeError("batch boom")
        self.batch_calls.append([d for d, _ in items])
        done = []
        for did, _ in items:              # a real batch completes; a bad query just yields no output
            if did in self.fail_ids:
                continue
            self._write(did, workdir)
            done.append(did)
        return done

    def predict(self, seq, did, workdir, gpu=None):
        self.calls.append(did)
        if did in self.fail_ids:
            raise RuntimeError("boom")
        self._write(did, workdir)


def _patch(pred):
    orig = fold.ColabFoldAF2
    fold.ColabFoldAF2 = lambda *a, **k: pred
    os.environ.setdefault("EPISCAF_AF2_DATA", "/x")
    os.environ.setdefault("EPISCAF_COLABFOLD", "colabfold_batch")
    return orig


def test_folds_chunk_in_one_batch_then_skips_on_rerun():
    pred = _FakePredictor()
    orig = _patch(pred)
    try:
        with tempfile.TemporaryDirectory() as d:
            cdir, af2 = Path(d) / "chunks", Path(d) / "af2"
            cdir.mkdir()
            (cdir / "chunk_0.json").write_text(json.dumps(
                [{"design_id": "scaffold_0", "sequence": "ACDE"},
                 {"design_id": "scaffold_1", "sequence": "FGHI"}]))
            assert fold_task.run(cdir / "chunk_0.json", af2) == 0
            # ONE batched call for the whole chunk (not per-design)
            assert pred.batch_calls == [["scaffold_0", "scaffold_1"]]
            assert pred.calls == []
            # rerun: both already have rank_001 -> skipped, no new colabfold call (idempotent resubmit)
            assert fold_task.run(cdir / "chunk_0.json", af2) == 0
            assert pred.batch_calls == [["scaffold_0", "scaffold_1"]]
    finally:
        fold.ColabFoldAF2 = orig


def test_batch_crash_falls_back_to_per_design():
    pred = _FakePredictor(raise_batch=True)             # colabfold call crashes -> per-design retry
    orig = _patch(pred)
    try:
        with tempfile.TemporaryDirectory() as d:
            cdir, af2 = Path(d) / "chunks", Path(d) / "af2"
            cdir.mkdir()
            (cdir / "chunk_0.json").write_text(json.dumps(
                [{"design_id": "scaffold_0", "sequence": "ACDE"},
                 {"design_id": "scaffold_1", "sequence": "FGHI"}]))
            assert fold_task.run(cdir / "chunk_0.json", af2) == 0
            assert pred.calls == ["scaffold_0", "scaffold_1"]   # fell back to per-design, both folded
    finally:
        fold.ColabFoldAF2 = orig


def test_partial_failure_is_tolerated_whole_chunk_failure_is_not():
    with tempfile.TemporaryDirectory() as d:
        cdir, af2 = Path(d) / "c", Path(d) / "a"
        cdir.mkdir()
        chunk = [{"design_id": "a", "sequence": "AA"}, {"design_id": "b", "sequence": "BB"}]
        (cdir / "chunk_0.json").write_text(json.dumps(chunk))

        pred = _FakePredictor(fail_ids=("a",))        # one of two fails -> exit 0 (good fold survives)
        orig = _patch(pred)
        try:
            assert fold_task.run(cdir / "chunk_0.json", af2) == 1   # run() returns failure COUNT
            assert fold_task.main(["--chunk-dir", str(cdir), "--af2-dir", str(af2), "--index", "0"]) == 0
        finally:
            fold.ColabFoldAF2 = orig

        pred = _FakePredictor(fail_ids=("a", "b"))    # whole chunk fails -> task exits 1
        orig = _patch(pred)
        try:
            af2b = Path(d) / "a2"
            assert fold_task.main(["--chunk-dir", str(cdir), "--af2-dir", str(af2b), "--index", "0"]) == 1
        finally:
            fold.ColabFoldAF2 = orig


def test_missing_chunk_returns_2():
    with tempfile.TemporaryDirectory() as d:
        assert fold_task.main(["--chunk-dir", d, "--af2-dir", d, "--index", "9"]) == 2


def main():
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"ok   {fn.__name__}")
        except Exception as e:  # noqa: BLE001
            failed += 1
            print(f"FAIL {fn.__name__}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
