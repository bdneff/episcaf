"""Seeded partial-diffusion round control (John §1.3/§2.3) — the decision logic for Phase 3.

Three pure, tested pieces: pick the next round's seeds, decide when to stop, and plan + de-duplicate
the children. The round LOOP that generates children (RFD4 partial diffusion, task=existing-structure)
and folds them runs on the cluster and layers on top of these; it is the remaining Phase-3 work.

CA RMSD here is position-wise (same-length designs in the shared native epitope frame, as
campaign.evaluate_design already produces), not a re-alignment.
"""
from __future__ import annotations

import math

import numpy as np

from episcaf_service.rfd4.config import DEFAULT, EngineConfig


def ca_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """Position-wise CA RMSD between two equal-length CA coordinate arrays (Nx3)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n = min(len(a), len(b))
    if n == 0:
        return float("inf")
    return float(np.sqrt(((a[:n] - b[:n]) ** 2).sum(1).mean()))


def select_seeds(scored, cfg: EngineConfig = DEFAULT):
    """Seeds for the next round: the best-composite designs that clear `seed_min_composite` and sit at
    least `seed_min_separation` CA RMSD from every seed already chosen, up to `n_seeds_max`. `scored` is
    an iterable of objects/dicts with `.composite` and `.ca` (Nx3 CA coords). Pooled over all rounds —
    pass every design scored so far. Returns the chosen items (a diverse, high-scoring set)."""
    g = cfg.generation
    def comp(d):
        return d["composite"] if isinstance(d, dict) else d.composite
    def ca(d):
        return d["ca"] if isinstance(d, dict) else d.ca
    ranked = sorted((d for d in scored if comp(d) is not None and comp(d) > g.seed_min_composite),
                    key=comp, reverse=True)
    seeds = []
    for d in ranked:
        if len(seeds) >= g.n_seeds_max:
            break
        if all(ca_rmsd(ca(d), ca(s)) >= g.seed_min_separation for s in seeds):
            seeds.append(d)
    return seeds


def top10_median(composites) -> float | None:
    """Median of the 10 highest finite composites, or None when none exist."""
    valid = sorted(
        (float(x) for x in composites if x is not None and not (isinstance(x, float) and math.isnan(x))),
        reverse=True,
    )
    if not valid:
        return None
    return float(np.median(valid[:10]))


def stop_reason(composites, round_idx: int, cfg: EngineConfig = DEFAULT) -> str | None:
    """Return stopping reason ('top10_median'|'success_designs'|'futility'|'max_rounds') or None."""
    c, g = cfg.composite, cfg.generation
    valid = sorted(
        (float(x) for x in composites if x is not None and not (isinstance(x, float) and math.isnan(x))),
        reverse=True,
    )
    if c.stop_top10_median is not None and len(valid) >= 10:
        if float(np.median(valid[:10])) >= c.stop_top10_median:
            return "top10_median"
    if c.success_designs is not None:
        if sum(1 for x in valid if x >= c.success_composite) >= c.success_designs:
            return "success_designs"
    if g.futility_after_round is not None and round_idx >= g.futility_after_round:
        if not valid or valid[0] < g.futility_composite:
            return "futility"
    if round_idx >= g.max_rounds:
        return "max_rounds"
    return None


def should_stop(composites, round_idx: int, cfg: EngineConfig = DEFAULT) -> bool:
    """Stop per v7 rules: top-10 median bar, success_designs (if set), futility, or max_rounds."""
    return stop_reason(composites, round_idx, cfg) is not None


def farthest_point_select(candidates, k: int):
    """Pick up to `k` mutually distant candidates by position-wise CA RMSD (§2.3)."""
    if k <= 0 or not candidates:
        return []
    items = list(candidates)
    if len(items) <= k:
        return items

    def _ca(d):
        return d["ca"] if isinstance(d, dict) else d.ca

    def _clashes(d):
        if isinstance(d, dict):
            return d.get("backbone_clashes", 0)
        return getattr(d, "backbone_clashes", 0)

    first_idx = min(range(len(items)), key=lambda i: (_clashes(items[i]), i))
    picked = [items[first_idx]]
    remaining = [items[i] for i in range(len(items)) if i != first_idx]
    min_dists = [ca_rmsd(_ca(c), _ca(picked[0])) for c in remaining]

    while len(picked) < k and remaining:
        best_i = max(range(len(remaining)), key=lambda i: min_dists[i])
        chosen = remaining.pop(best_i)
        min_dists.pop(best_i)
        picked.append(chosen)
        if not remaining or len(picked) >= k:
            break
        chosen_ca = _ca(chosen)
        for i, c in enumerate(remaining):
            d = ca_rmsd(_ca(c), chosen_ca)
            if d < min_dists[i]:
                min_dists[i] = d
    return picked


def plan_children(seeds, cfg: EngineConfig = DEFAULT):
    """One child per (seed, noise level) — a spread of partial-diffusion noise around each seed — capped
    at `af2_cap_per_round`. Returns (seed, noise) pairs in seed-major order."""
    g = cfg.generation
    pairs = [(s, noise) for s in seeds for noise in g.noise_levels]
    return pairs[:g.af2_cap_per_round]


def dedupe_children(children, kept, cfg: EngineConfig = DEFAULT):
    """Drop a child within `dedupe_rmsd` CA RMSD of any already-kept design (or an earlier kept child),
    so a round does not re-score near-copies of its parents. `children`/`kept` carry `.ca` (or ['ca'])."""
    g = cfg.generation
    def ca(d):
        return d["ca"] if isinstance(d, dict) else d.ca
    keep = list(kept)
    out = []
    for ch in children:
        if all(ca_rmsd(ca(ch), ca(k)) >= g.dedupe_rmsd for k in keep):
            out.append(ch)
            keep.append(ch)
    return out
