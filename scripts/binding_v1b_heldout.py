#!/usr/bin/env python3
"""Held-out confirmation: v1 (bound-state dynamics block) vs v1b (clean-static features).

The v1b switch is for causal cleanliness, not a score gain, so the bar is NON-INFERIORITY: v1b must
not lose AUC out-of-sample. This runs a repeated, PAIRED grouped-by-epitope held-out comparison -- on
each identical train/test split both feature sets are fit and scored on the same held-out epitopes --
and reports the paired difference with a CI and a verdict.

Run: /Users/bneff/micromamba/envs/bcell-repair/bin/python scripts/binding_v1b_heldout.py
"""
import os
import sys
import warnings

import numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from episcaf_analysis.binding_model import data as D, model as M   # noqa: E402

REPEATS, SPLITS = 40, 5


def cluster_bootstrap_auc_diff(y, groups, p_base, p_cand, n_boot=2000, seed=0) -> dict:
    """Epitope-clustered bootstrap 95% CI for paired out-of-fold ROC-AUC difference."""
    y = np.asarray(y)
    groups = np.asarray(groups)
    p_base = np.asarray(p_base, dtype=float)
    p_cand = np.asarray(p_cand, dtype=float)
    auc_base = float(roc_auc_score(y, p_base))
    auc_cand = float(roc_auc_score(y, p_cand))
    diff = float(auc_cand - auc_base)

    uniq, inv = np.unique(groups, return_inverse=True)
    clusters = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    rng = np.random.default_rng(seed)
    boot_diffs = []
    for _ in range(n_boot):
        chosen = rng.integers(0, len(clusters), size=len(clusters))
        idx = np.concatenate([clusters[i] for i in chosen])
        yb = y[idx]
        if len(np.unique(yb)) < 2:
            continue
        boot_diffs.append(roc_auc_score(yb, p_cand[idx]) - roc_auc_score(yb, p_base[idx]))
    boot = np.asarray(boot_diffs, dtype=float)
    if len(boot) == 0:
        raise ValueError("no bootstrap resample contained both classes")
    return {
        "auc_base": auc_base,
        "auc_cand": auc_cand,
        "diff": diff,
        "se": float(boot.std(ddof=1)) if len(boot) > 1 else 0.0,
        "ci_lo": float(np.percentile(boot, 2.5)),
        "ci_hi": float(np.percentile(boot, 97.5)),
        "n_groups": len(uniq),
        "n_boot": len(boot),
    }


def nadeau_bengio_ci(diffs, n_splits: int, alpha: float = 0.05) -> tuple[float, float, float, float]:
    """Corrected t-interval for repeated k-fold CV accounting for n_te / n_tr overlap."""
    diffs = np.asarray(diffs, dtype=float)
    md = float(diffs.mean())
    se = float(np.sqrt((1.0 / len(diffs) + 1.0 / (n_splits - 1)) * diffs.var(ddof=1)))
    t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df=len(diffs) - 1))
    return md, se, md - t_crit * se, md + t_crit * se


def main():
    d = D.load_table()
    y = d[D.LABEL_COL].to_numpy()
    g = d[D.GROUP_COL].to_numpy()
    Xv1 = d[D.BASELINE_FEATURES].to_numpy(dtype=float)
    Xv1b = d[D.CLEAN_STATIC_FEATURES].to_numpy(dtype=float)
    print(f"designs={len(d):,} bound={int(y.sum())} epitopes={d[D.GROUP_COL].nunique()} "
          f"base_rate={y.mean():.3f}")
    print(f"v1  = design+SS+dynamics ({len(D.BASELINE_FEATURES)} feat): {D.DYN}")
    print(f"v1b = design+SS+clean-static ({len(D.CLEAN_STATIC_FEATURES)} feat): {D.CLEAN_STATIC}")

    a1, a1b, diffs = [], [], []
    oof1_sum = np.zeros(len(y), dtype=float)
    oof1b_sum = np.zeros(len(y), dtype=float)
    oof_cnt = np.zeros(len(y), dtype=int)
    for s in range(REPEATS):
        for tr, te in StratifiedGroupKFold(SPLITS, shuffle=True, random_state=s).split(Xv1, y, g):
            if len(np.unique(y[te])) < 2:
                continue
            p1 = M._pipeline().fit(Xv1[tr], y[tr]).predict_proba(Xv1[te])[:, 1]
            p1b = M._pipeline().fit(Xv1b[tr], y[tr]).predict_proba(Xv1b[te])[:, 1]
            u1, u1b = roc_auc_score(y[te], p1), roc_auc_score(y[te], p1b)
            a1.append(u1); a1b.append(u1b); diffs.append(u1b - u1)
            oof1_sum[te] += p1
            oof1b_sum[te] += p1b
            oof_cnt[te] += 1

    a1, a1b, diffs = map(np.array, (a1, a1b, diffs))
    valid = oof_cnt > 0
    oof1 = oof1_sum[valid] / oof_cnt[valid]
    oof1b = oof1b_sum[valid] / oof_cnt[valid]
    cb = cluster_bootstrap_auc_diff(y[valid], g[valid], oof1, oof1b, n_boot=2000, seed=0)
    nb_md, nb_se, nb_lo, nb_hi = nadeau_bengio_ci(diffs, SPLITS)

    print(f"\nfolds evaluated: {len(diffs)}  ({REPEATS} repeats x {SPLITS} folds)")
    print(f"  v1   mean fold ROC-AUC : {a1.mean():.3f} +/- {a1.std():.3f}  (OOF={cb['auc_base']:.3f})")
    print(f"  v1b  mean fold ROC-AUC : {a1b.mean():.3f} +/- {a1b.std():.3f}  (OOF={cb['auc_cand']:.3f})")
    print(f"  epitope cluster bootstrap (n={cb['n_groups']} epitopes, {cb['n_boot']} resamples):")
    print(f"    OOF diff (v1b - v1)  : {cb['diff']:+.4f}  SE={cb['se']:.4f}  95% CI [{cb['ci_lo']:+.4f}, {cb['ci_hi']:+.4f}]")
    print(f"  Nadeau-Bengio corrected repeated-CV:")
    print(f"    fold diff (v1b - v1) : {nb_md:+.4f}  SE={nb_se:.4f}  95% CI [{nb_lo:+.4f}, {nb_hi:+.4f}]")
    print(f"  folds where v1b >= v1  : {(diffs >= 0).mean()*100:.0f}%")

    # non-inferiority margin: v1b must not be worse by more than 0.01 AUC (epitope-level CI)
    MARGIN = -0.01
    md, lo = cb["diff"], cb["ci_lo"]
    if lo > MARGIN and md >= 0:
        verdict = "ADOPT v1b -- non-inferior (and causally cleaner: drops the confounded dynamics block)"
    elif lo > MARGIN:
        verdict = "ADOPT v1b -- within the non-inferiority margin; switch justified by causal cleanliness"
    else:
        verdict = "KEEP v1 -- v1b is meaningfully worse out-of-sample (lower CI below the -0.01 margin)"
    print(f"\nVERDICT: {verdict}")


if __name__ == "__main__":
    main()
