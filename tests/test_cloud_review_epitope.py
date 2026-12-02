#!/usr/bin/env python3
"""cloud.review (hosted manual-gemini RFD4 path) must accept a valid MULTI-CHAIN epitope.

The review-time plan is cosmetic for the RFD4 engine -- handoff_rfd4_job re-derives the epitope from
`regions` and rfd4.campaign.run_campaign validates for real (multi-chain via its compact-input path).
So a multi-chain epitope like John's benchmark cases (10OP/11HK/3GJF/8QP6/8UDZ) must NOT 422 at review.
Single-chain still works; genuinely malformed islands still 422. GCS is mocked; no network, no cluster.

Run:  PYTHONPATH=. /Users/bneff/micromamba/envs/bcell-repair/bin/python tests/test_cloud_review_epitope.py
"""
import os
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# Set a throwaway pilot env before importing the service modules (import-time safety; the hosted
# cloud.review path under test does not read these).
os.environ.setdefault("EPISCAF_PILOT_MODE", "simulated")
os.environ.setdefault("EPISCAF_PILOT_DB",
                      tempfile.NamedTemporaryFile(prefix="episcaf_pilot_", suffix=".db", delete=False).name)

from fastapi import HTTPException                       # noqa: E402
from episcaf_service import cloud                       # noqa: E402
from episcaf_service.pilot import Selection             # noqa: E402


class _Blob:
    def upload_from_string(self, *a, **k):
        return None


class _Bucket:
    def blob(self, name):
        return _Blob()


def _sel(regions, chain="A"):
    return Selection(filename="8PWW.pdb", chain=chain, regions=regions, route="antibody",
                     structure="ATOM      1  N   ALA A   1       0.000   0.000   0.000\n",
                     num_scaffolds=32)


def _review(sel):
    with patch.object(cloud, "store", return_value=_Bucket()):
        return cloud.review(sel, "alice")


def test_single_chain_review_ok():
    out = _review(_sel(["A:205-216", "A:278-292"]))      # the planner can preview this one
    assert len(out["id"]) == 32, out
    assert out["backend"] == "manual-gemini", out


def test_multi_chain_review_ok():
    # chain "A" but islands span A and B -> the cosmetic planner 422s; the engine handles it natively,
    # so review must still return a run id (the fallback plan).
    out = _review(_sel(["A:298-307", "B:37-47"]))
    assert len(out["id"]) == 32, out
    assert out["regions"] == ["A:298-307", "B:37-47"], out


def test_malformed_region_still_422():
    try:
        _review(_sel(["A:notarange"]))
    except HTTPException as e:
        assert e.status_code == 422, e.status_code
    else:
        raise AssertionError("malformed island should 422")


def test_reversed_range_still_422():
    try:
        _review(_sel(["A:300-200"]))
    except HTTPException as e:
        assert e.status_code == 422, e.status_code
    else:
        raise AssertionError("reversed range should 422")


def test_duplicate_regions_still_422():
    try:
        _review(_sel(["A:298-307", "A:298-307"]))
    except HTTPException as e:
        assert e.status_code == 422, e.status_code
    else:
        raise AssertionError("duplicate regions should 422")


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok  {t.__name__}")
    print(f"\n{len(tests)} passed")


if __name__ == "__main__":
    main()
