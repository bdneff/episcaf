#!/usr/bin/env python3
"""Unit tests for epitope-clustered bootstrap and Nadeau-Bengio repeated-CV CI helpers."""
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.binding_v1b_heldout import cluster_bootstrap_auc_diff, nadeau_bengio_ci  # noqa: E402


def test_cluster_bootstrap_identical_predictions():
    rng = np.random.default_rng(7)
    groups = np.repeat(np.arange(20), 10)
    y = (rng.random(len(groups)) < 0.25).astype(int)
    p = rng.random(len(groups))
    res = cluster_bootstrap_auc_diff(y, groups, p, p, n_boot=200, seed=1)
    assert res["diff"] == 0.0
    assert res["se"] == 0.0
    assert res["ci_lo"] == 0.0
    assert res["ci_hi"] == 0.0
    assert res["n_groups"] == 20


def test_cluster_bootstrap_detects_clear_improvement():
    rng = np.random.default_rng(11)
    n_groups = 40
    groups = np.repeat([f"ep_{i}" for i in range(n_groups)], 12)
    y = np.tile([1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], n_groups)
    p_base = rng.uniform(0.2, 0.8, size=len(y))
    p_cand = np.where(y == 1, rng.uniform(0.75, 0.99, size=len(y)), rng.uniform(0.01, 0.35, size=len(y)))
    res = cluster_bootstrap_auc_diff(y, groups, p_base, p_cand, n_boot=400, seed=2)
    assert res["n_groups"] == n_groups
    assert res["diff"] > 0.2
    assert res["ci_lo"] > 0.1


def test_nadeau_bengio_se_does_not_collapse_with_repeats():
    # Identical fold-level distribution repeated 5x vs 40x across 5-fold CV
    one_repeat = np.array([-0.02, 0.01, 0.03, 0.00, 0.02])
    diffs_5 = np.tile(one_repeat, 5)
    diffs_40 = np.tile(one_repeat, 40)
    _, se_5, _, _ = nadeau_bengio_ci(diffs_5, n_splits=5)
    _, se_40, _, _ = nadeau_bengio_ci(diffs_40, n_splits=5)
    floor = math.sqrt(1.0 / 4.0) * float(diffs_40.std(ddof=1))
    assert se_40 >= floor
    assert abs(se_5 - se_40) < 0.004


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok   {t.__name__}")
    print(f"\n{len(tests)}/{len(tests)} passed")


if __name__ == "__main__":
    main()
