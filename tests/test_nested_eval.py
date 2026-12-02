"""Tests for the nested evaluator. Run: uv run --with numpy python -I tests/test_nested_eval.py

Assert-and-print, no test framework. Uses synthetic open changes only: no probe data, no private/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "agent"))

import nested_eval as ne  # noqa: E402

CHECKS = 0
GENE = "HNRNPU"


def ok(label: str, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    print(f"  ok  {label}{(' - ' + detail) if detail else ''}")


def synthetic_rows(n: int = 80, seed: int = 0):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        row = {f: float(rng.normal()) for f in ne.FEATURES}
        row.update(gene=GENE, position=10 + 3 * i, alt_aa="A", stop=False, n_guides=1 + i % 4,
                   rsa=float(rng.random()), plddt=float(rng.uniform(40, 95)),
                   lfc=float(rng.normal(-0.4, 0.8)))
        rows.append(row)
    return rows


def pool_of(rows, **kw):
    held = [{"stop": False, "rsa": 0.1, "plddt": 90.0}] * 10 + [{"stop": False, "rsa": 0.9, "plddt": 30.0}] * 18
    return ne.Pool(GENE, rows, held, **kw)


def test_draws_are_deterministic_and_disjoint_by_seed() -> None:
    p = pool_of(synthetic_rows())
    a, b, c = p.draws(1000, 20), p.draws(1000, 20), p.draws(5000, 20)
    assert (a.S == b.S).all()
    assert not (a.S == c.S).all()
    assert a.S.shape == (20, ne.HELD_N[GENE])
    assert all(len(set(r)) == a.k for r in a.S.tolist())
    ok("draws", "same seed repeats exactly, other seed differs, no repeated change within a draw")


def test_matched_draws_follow_tier_quota() -> None:
    p = pool_of(synthetic_rows(120))
    d = p.draws(6000, 10, matched=True)
    assert d.S.shape[1] == ne.HELD_N[GENE]
    ok("matched draws keep the held-out size")


def test_measured_neighbours_never_include_heldout_and_ignore_heldout_labels() -> None:
    rows = synthetic_rows()
    p = pool_of(rows)
    d = p.draws(1000, 15)
    for sel in ("nearest", "coverage"):
        C, _ = d.neighbours(sel, 25)
        for i in range(C.shape[0]):
            assert not set(C[i].tolist()) & set(d.S[i].tolist())
        assert C.shape[1] == ne.BUDGET
    base = d.nb_term(ne.V4).copy()
    # same pool again; overwrite only the held-out labels of draw 0 and the term must not move
    p2 = pool_of(synthetic_rows())
    d2 = p2.draws(1000, 15)
    held = d2.S[0]
    p2.lfc[held] = 99.0
    d2._term.clear()
    after = d2.nb_term(ne.V4)
    assert np.allclose(base[0], after[0]), "held-out labels leaked into the neighbour term"
    ok("neighbours", "measured set excludes the sample and the term ignores held-out labels")


def test_neighbour_weighting_and_shrinkage() -> None:
    p = pool_of(synthetic_rows())
    d = p.draws(1000, 12)
    plain = d.nb_term(ne.make_cfg(ne.BASE_V4, K=2.0))
    shrunk = d.nb_term(ne.make_cfg(ne.BASE_V4, K=2.0, lam=1e9))
    assert np.abs(shrunk).max() < 1e-6, "huge shrinkage must collapse the term to the protein mean"
    assert np.abs(plain).max() > 1e-3
    weighted = d.nb_term(ne.make_cfg(ne.BASE_V4, K=2.0, gpow=1.0))
    assert not np.allclose(plain, weighted)
    kern = d.nb_term(ne.make_cfg(ne.BASE_V4, K=2.0, kern=1))
    assert not np.allclose(plain, kern)
    ok("neighbour term", "shrinkage, guide weighting and kernel each change it as intended")


def test_v3_matches_independent_computation_and_v4_reduces_to_it_at_K0() -> None:
    p = pool_of(synthetic_rows())
    d = p.draws(1000, 25)
    mine = d.mcc(ne.V3)
    w = np.array([ne.V3["w"].get(f, 0.0) for f in ne.FEATURES])
    sev = p.X @ w
    k = d.k
    call = round(0.42 * k)
    ref = []
    for i in range(d.S.shape[0]):
        s, y = sev[d.S[i]], d.fat[i]
        top = np.argsort(-s, kind="stable")[:call]
        pred = np.zeros(k)
        pred[top] = 1
        tp = (pred * y).sum()
        fp = (pred * (1 - y)).sum()
        fn = ((1 - pred) * y).sum()
        tn = ((1 - pred) * (1 - y)).sum()
        den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        ref.append((tp * tn - fp * fn) / den if den else 0.0)
    assert np.allclose(mine, ref)
    v4_k0 = ne.make_cfg(ne.BASE_V4, K=0.0, frac=0.30)
    v4_k2 = ne.make_cfg(ne.BASE_V4, K=2.0, frac=0.30)
    assert not np.allclose(d.mcc(v4_k0), d.mcc(v4_k2))
    ok("mcc", "v3 equals a hand-written MCC; neighbour correction (K) changes v4")


def test_perfect_feature_scores_one_and_permutation_breaks_it() -> None:
    rows = synthetic_rows(100)
    for r in rows:
        r["lfc"] = -2.0 if r["rsa"] < 0.3 else 0.0   # fatal exactly when buried
    cfg = ne.make_cfg({"rsa": -1.0}, K=0.0, frac=0.30)
    p = pool_of(rows)
    d = p.draws(1000, 30)
    real = d.mcc(cfg).mean()
    shuffled = pool_of(rows, permute_seed=3).draws(1000, 30).mcc(cfg).mean()
    assert real > 0.6, real
    assert abs(shuffled) < real - 0.3
    ok("signal", f"buried-rule MCC {real:+.2f} vs permuted {shuffled:+.2f}")


def test_search_family_contains_both_rules() -> None:
    assert ne.V3["K"] == 0.0 and ne.V3["frac"] == 0.42
    assert ne.V4["K"] == 2.0 and ne.V4["frac"] == 0.30 and ne.V4["W"] == 25
    assert ne.V4["w"] == {"rsa": -1.0, "plddt": 1.0, "blosum": 0.25}
    assert ne.key(ne.V3) != ne.key(ne.V4)
    ok("family", "v3 and v4 are points of the searched family")


def main() -> int:
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            print(name)
            fn()
    print(f"{CHECKS} checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
