"""Antibody-chain / antigen identification used by /inspect (read.detect_complex). Tests the pure
decision helpers (the ANARCI-unavailable fallback): the chain-name + Fab-pair heuristic and the
antigen pick. 3HFM is the regression case -- the old "largest chain is the antigen" rule picked the
Fab heavy chain H over the 129-aa lysozyme Y.

Run: python tests/test_detect_complex.py
"""
from episcaf_analysis.growpatch.read import antibody_chain_set, _pick_antigen


def test_3hfm_named_hl_antigen_is_lysozyme():
    # 3HFM: H=215 (Fab heavy), L=214 (Fab light), Y=129 (lysozyme antigen). All three chains contact.
    sizes = {"H": 215, "L": 214, "Y": 129}
    contacts = {frozenset(("H", "L")): 400, frozenset(("H", "Y")): 120, frozenset(("L", "Y")): 90}
    ab = antibody_chain_set(sizes, contacts)
    assert ab == {"H", "L"}, ab
    assert _pick_antigen(sizes, ab) == "Y"


def test_renamed_fab_without_hl_names():
    # No H/L names: antibody is a mutually-contacting pair of similar Fab-sized chains, not the antigen.
    sizes = {"P": 300, "X": 220, "W": 210}            # P = antigen, X/W = Fab
    contacts = {frozenset(("X", "W")): 350, frozenset(("P", "X")): 100, frozenset(("P", "W")): 40}
    ab = antibody_chain_set(sizes, contacts)
    assert ab == {"X", "W"}, ab
    assert _pick_antigen(sizes, ab) == "P"


def test_lone_antigen_has_no_antibody():
    sizes = {"A": 250}
    assert antibody_chain_set(sizes, {}) == set()
    assert _pick_antigen(sizes, set()) == "A"


def test_antigen_not_stolen_by_fab_pair_when_it_is_largest():
    # The largest chain is never flagged by the pair rule, so a Fab-sized antigen contacting one Fab
    # chain is not mistaken for the antibody half.
    sizes = {"AG": 240, "H1": 215, "L1": 210}
    contacts = {frozenset(("H1", "L1")): 380, frozenset(("AG", "H1")): 110, frozenset(("AG", "L1")): 70}
    # H1/L1 are not named H/L here, so the pair rule applies; AG (largest) is protected.
    ab = antibody_chain_set({"AG": 240, "H1": 215, "L1": 210}, contacts)
    assert "AG" not in ab, ab
    assert ab == {"H1", "L1"}
    assert _pick_antigen(sizes, ab) == "AG"


if __name__ == "__main__":
    import sys
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    bad = 0
    for fn in fns:
        try:
            fn(); print("ok  ", fn.__name__)
        except AssertionError as e:
            bad += 1; print("FAIL", fn.__name__, e)
    print(f"\n{len(fns) - bad}/{len(fns)} passed")
    sys.exit(1 if bad else 0)
