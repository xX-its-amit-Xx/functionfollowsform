"""Leakage-safe, multi-seed nested evaluator and rule search for the ffff-proto2 harness.

What this adds over `hillclimb.py` and `learn_rule.py`, which it reuses for features and labels:

  * every optimiser selects on SELECTION draws and is read once on disjoint EVALUATION draws, with
    a fresh seed pair per repetition, so no configuration is ever scored on the draws that chose it;
  * nested leave-one-protein-out for every repetition (choose on two proteins, read on the third);
  * the neighbour budget is 18 everywhere, as the shipped v4 preamble measures, and the held-out
    size is 28 / 26 / 28 per protein;
  * the neighbour estimator is parameterised (window, strength K, kernel, guide-count weighting,
    shrinkage toward the protein mean) so v3 (K = 0) and v4 (K = 2, uniform) are two points of one
    family and the interpolation between them can be searched;
  * a robustness objective, 0.75 * mean + 0.25 * worst protein, so a gain cannot be bought by
    collapsing one protein (v4 on KPNB1) or by ignoring the SF3B1 ceiling;
  * secondary readings that must not regress: draws matched to the held-out tier composition, and a
    denser neighbour regime (half-size held-out set), plus label-permutation nulls;
  * `n_guides` is used ONLY as a weight on neighbours the agent itself measures. It is never a
    feature of a held-out change, because the box does not show it for held-out changes.

Nothing here reads `private/`, `hidden.json`, an evaluator secret or a scored label. Inputs are the
open measurements that `probe_oracle.py` collects (changes the box leaves measurable) and public
structure, plus the held-out case ids the box itself prints, used for composition only.

Sub-commands (all take --targets and --opening):
  diag     distribution match between open and held-out public covariates
  nested   repeated nested LOPO for two search procedures against v3 and v4
  null     label-permutation null for the nested search
  final    select on all proteins, confirm on fresh seeds and under pool subsampling
  adapt    call fraction that follows the measured fatal rate, against a fixed fraction
  paired   v4 minus v3 per simulated draw, to read one scored draw fairly

  uv run --with numpy python -I agent/nested_eval.py nested --targets T.jsonl \
      --opening agent/out/opening-message.txt --out agent/out/nested.json
"""
import argparse
import itertools
import json
import math
import os
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyse_probe as ap  # noqa: E402
import hillclimb as hc  # noqa: E402
from analyse_probe import CUT, TARGETS  # noqa: E402
from simulate_rule import HELD_N  # noqa: E402

BUDGET = 18
BURIED, ORDERED = 0.25, 70.0
FEATURES = hc.FEATURES
WEIGHT_STEPS = (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0)
WINDOWS = (10, 15, 25, 40, 60)
KS = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0)
LAMS = (0.0, 0.5, 1.0, 2.0, 4.0)
GPOWS = (0.0, 0.5, 1.0)
KERNS = (0, 1)
SELS = ("nearest", "coverage")
FRACS = tuple(round(0.20 + 0.025 * i, 3) for i in range(11))   # 0.20 .. 0.45
WORST_WEIGHT = 0.25

BASE_V3 = {"rsa": -1.0, "plddt": 1.0}
BASE_V4 = {"rsa": -1.0, "plddt": 1.0, "blosum": 0.25}


def make_cfg(w, W=25, K=0.0, sel="nearest", lam=0.0, gpow=0.0, kern=0, frac=0.30):
    return {"w": {k: v for k, v in w.items() if v}, "W": W, "K": K, "sel": sel, "lam": lam,
            "gpow": gpow, "kern": kern, "frac": frac}


V3 = make_cfg(BASE_V3, K=0.0, frac=0.42)
V4 = make_cfg(BASE_V4, K=2.0, W=25, frac=0.30)


def key(cfg):
    return (tuple(sorted(cfg["w"].items())), cfg["W"], cfg["K"], cfg["sel"], cfg["lam"],
            cfg["gpow"], cfg["kern"], cfg["frac"])


def tier_of(rsa, plddt):
    buried = rsa is not None and rsa <= BURIED
    ordered = plddt is not None and plddt >= ORDERED
    return "A" if buried and ordered else ("B" if buried or ordered else "C")


# ------------------------------------------------------------------------------------ data


class Draws:
    """D simulated hold-out samples of one protein plus lazily cached neighbour structures."""

    def __init__(self, pool, S):
        self.pool = pool
        self.S = S                       # D x k indices into the pool
        self.k = S.shape[1]
        self.fat = pool.fatal[S].astype(float)
        self._nbr = {}
        self._term = {}

    def neighbours(self, sel, W):
        """(C, d): chosen measured indices (D x B) and their distances to each sample (D x B x k)."""
        k = (sel, W if sel == "coverage" else 0)
        if k in self._nbr:
            return self._nbr[k]
        p, S = self.pool, self.S
        D, N = S.shape[0], len(p.pos)
        B = min(p.budget, N - self.k)
        posS = p.pos[S]                                              # D x k
        if sel == "nearest":
            dmin = np.abs(p.pos[None, :, None] - posS[:, None, :]).min(axis=2).astype(float)
            np.put_along_axis(dmin, S, np.inf, axis=1)
            C = np.argsort(dmin, axis=1, kind="stable")[:, :B]
        else:
            C = np.zeros((D, B), int)
            for i in range(D):
                dist = np.abs(p.pos[:, None] - posS[i][None, :])    # N x k
                avail = np.ones(N, bool)
                avail[S[i]] = False
                covered = np.zeros(self.k, bool)
                for b in range(B):
                    gain = ((dist <= W) & ~covered[None, :]).sum(axis=1) - 1e-3 * dist.min(axis=1)
                    gain = np.where(avail, gain, -np.inf)
                    j = int(np.argmax(gain))
                    C[i, b] = j
                    avail[j] = False
                    covered |= dist[j] <= W
        d = np.abs(p.pos[C][:, :, None] - posS[:, None, :]).astype(float)
        self._nbr[k] = (C, d)
        return self._nbr[k]

    def nb_term(self, cfg):
        """(nb - M) per sampled change, D x k, for the neighbours the agent would measure."""
        tk = (cfg["sel"], cfg["W"], cfg["lam"], cfg["gpow"], cfg["kern"])
        if tk in self._term:
            return self._term[tk]
        p = self.pool
        C, d = self.neighbours(cfg["sel"], cfg["W"])
        W = cfg["W"]
        lfc_c = p.lfc[C]
        within = (d <= W).astype(float)
        if cfg["kern"]:
            within = within * np.clip(1.0 - d / (W + 1.0), 0.0, 1.0)
        gw = np.power(p.ng[C], cfg["gpow"]) if cfg["gpow"] else np.ones_like(lfc_c)
        w = within * gw[:, :, None]
        M = lfc_c.mean(axis=1)[:, None]
        num = (w * lfc_c[:, :, None]).sum(axis=1)
        den = w.sum(axis=1)
        nb = np.where(den > 0, (num + cfg["lam"] * M) / np.maximum(den + cfg["lam"], 1e-12), M)
        self._term[tk] = nb - M
        return self._term[tk]

    def mcc(self, cfg):
        """MCC per draw for one configuration."""
        p = self.pool
        w = np.array([cfg["w"].get(f, 0.0) for f in FEATURES])
        sev = (p.X @ w)[self.S]
        if cfg["K"]:
            sev = sev - cfg["K"] * self.nb_term(cfg)
        k = self.k
        call = max(1, min(k - 1, round(cfg["frac"] * k)))
        order = np.argsort(-sev, axis=1, kind="stable")
        tp = np.take_along_axis(self.fat, order, axis=1)[:, :call].sum(axis=1)
        P = self.fat.sum(axis=1)
        fp, fn = call - tp, P - tp
        tn = k - call - fn
        den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        return np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1.0), 0.0)


class Pool:
    """One protein's open missense changes, z-scored features, and the held-out composition."""

    def __init__(self, gene, rows, held_rows, permute_seed=None, subsample=None):
        rows = [r for r in rows if r["gene"] == gene]
        if subsample is not None:
            rs = random.Random(subsample[0])
            rows = sorted(rs.sample(rows, round(subsample[1] * len(rows))),
                          key=lambda r: (r["position"], r["alt_aa"]))
        self.gene, self.rows = gene, rows
        n = len(rows)
        X = np.zeros((n, len(FEATURES)))
        for j, f in enumerate(FEATURES):
            col = np.array([np.nan if r.get(f) is None else float(r[f]) for r in rows])
            ok = ~np.isnan(col)
            m, s = (col[ok].mean(), col[ok].std() or 1.0) if ok.sum() > 1 else (0.0, 1.0)
            X[:, j] = np.where(ok, (col - m) / s, 0.0)
        self.X = X
        self.pos = np.array([r["position"] for r in rows])
        self.lfc = np.array([r["lfc"] for r in rows], float)
        self.ng = np.array([max(1.0, r.get("n_guides") or 1.0) for r in rows], float)
        if permute_seed is not None:
            self.lfc = np.random.default_rng(permute_seed).permutation(self.lfc)
        self.fatal = self.lfc < CUT
        self.tier = np.array([tier_of(r.get("rsa"), r.get("plddt")) for r in rows])
        hold = [r for r in held_rows if not r["stop"]]
        self.quota = {t: sum(1 for r in hold if tier_of(r["rsa"], r["plddt"]) == t) for t in "ABC"}
        self.n_held = HELD_N[gene]
        self.budget = BUDGET
        if subsample is not None:
            self.n_held = max(4, round(HELD_N[gene] * n / subsample[2]))

    def draws(self, seed, count, scale=1.0, matched=False):
        n = len(self.pos)
        k = max(4, round(self.n_held * scale))
        k = min(k, n - 4)
        rng = np.random.default_rng([seed, TARGETS.index(self.gene), int(scale * 100), matched])
        if not matched:
            S = np.argsort(rng.random((count, n)), axis=1)[:, :k]
            return Draws(self, S)
        want = {t: self.quota[t] * k / max(1, sum(self.quota.values())) for t in "ABC"}
        counts = {t: int(round(want[t])) for t in "ABC"}
        while sum(counts.values()) > k:
            counts[max(counts, key=counts.get)] -= 1
        while sum(counts.values()) < k:
            counts[max("ABC", key=lambda t: want[t] - counts[t])] += 1
        out = []
        for _ in range(count):
            pick = []
            for t in "ABC":
                members = np.flatnonzero(self.tier == t)
                take = min(counts[t], len(members))
                pick += list(rng.choice(members, size=take, replace=False))
            rest = np.setdiff1d(np.arange(n), pick)
            pick += list(rng.choice(rest, size=k - len(pick), replace=False))
            out.append(pick)
        return Draws(self, np.array(out))


ESM_PATH = None


def use_esm(path):
    """Add the zero-shot ESM-2 score (esm_features.py) to the searchable features."""
    global FEATURES, ESM_PATH
    ESM_PATH = path
    if path and "esm" not in FEATURES:
        FEATURES = FEATURES + ("esm",)


def attach_esm(rows):
    llr = json.load(open(ESM_PATH, encoding="utf-8"))["llr"]
    for r in rows:
        r["esm"] = llr[r["gene"]][str(r["canonical"])].get(r["alt_aa"])
    return rows


def load_pools(targets, opening, **kw):
    rows = hc.load_rows(targets)
    if ESM_PATH:
        attach_esm(rows)
    rsa, plddt, seq = ap.structural()
    blosum, grantham, _ = ap.chem()
    ho = ap.held_out(opening)
    for g in TARGETS:
        ap.annotate(ho[g], rsa, plddt, seq, blosum, grantham)
    return {g: Pool(g, rows, ho[g], **kw) for g in TARGETS}, rows, ho


# ------------------------------------------------------------------------------- scoring


def prot_scores(pools, draws, cfg):
    """{gene: mean MCC} for one configuration on one dict of per-protein draws."""
    return {g: float(draws[g].mcc(cfg).mean()) for g in draws}


def objective(draws, cfg):
    v = [float(draws[g].mcc(cfg).mean()) for g in draws]
    return (1 - WORST_WEIGHT) * float(np.mean(v)) + WORST_WEIGHT * min(v)


class Cache:
    def __init__(self):
        self.d = {}

    def obj(self, draws, cfg):
        k = (tuple(id(d) for d in draws.values()), key(cfg))
        if k not in self.d:
            self.d[k] = objective(draws, cfg)
        return self.d[k]


# ------------------------------------------------------------------------------- searches


def mutate(cfg, rng):
    c = make_cfg(cfg["w"], cfg["W"], cfg["K"], cfg["sel"], cfg["lam"], cfg["gpow"], cfg["kern"],
                 cfg["frac"])
    x = rng.random()
    if x < 0.40:
        c["w"][rng.choice(FEATURES)] = rng.choice(WEIGHT_STEPS)
    elif x < 0.55:
        c["K"] = rng.choice(KS)
    elif x < 0.63:
        c["W"] = rng.choice(WINDOWS)
    elif x < 0.68:
        c["sel"] = rng.choice(SELS)
    elif x < 0.76:
        c["lam"] = rng.choice(LAMS)
    elif x < 0.83:
        c["gpow"] = rng.choice(GPOWS)
    elif x < 0.88:
        c["kern"] = rng.choice(KERNS)
    else:
        c["frac"] = rng.choice(FRACS)
    c["w"] = {k: v for k, v in c["w"].items() if v}
    return c


def climb(draws, starts, iters, rng, cache):
    """Stochastic hillclimb with restarts from the best; `starts` seed the search."""
    best = max(starts, key=lambda c: cache.obj(draws, c))
    best_v = cache.obj(draws, best)
    cur, cur_v = best, best_v
    for it in range(iters):
        if it and it % 300 == 0:
            cur = mutate(mutate(best, rng), rng)
            cur_v = cache.obj(draws, cur)
        cand = mutate(cur, rng)
        v = cache.obj(draws, cand)
        if v >= cur_v:
            cur, cur_v = cand, v
            if v > best_v:
                best, best_v = cand, v
    return best, best_v


GRID_BASES = (BASE_V3, BASE_V4, {**BASE_V3, "rsa_win": -0.5, "plddt_win": 0.5})
GRID_AXES = (KS, (10, 25, 40), SELS, (0.0, 1.0, 3.0), (0.0, 1.0), KERNS, (0.25, 0.30, 0.35, 0.40, 0.45))


def grid_search(draws, cache):
    """Exhaustive search of the v3/v4 interpolation family (procedure B)."""
    best, best_v = None, -9.0
    for base in GRID_BASES:
        for K, W, sel, lam, gp, kern, frac in itertools.product(*GRID_AXES):
            if K == 0 and (W != 25 or sel != "nearest" or lam or gp or kern):
                continue
            cfg = make_cfg(base, W, K, sel, lam, gp, kern, frac)
            v = cache.obj(draws, cfg)
            if v > best_v:
                best, best_v = cfg, v
    return best, best_v


def describe(cfg):
    w = ",".join(f"{k}{v:+g}" for k, v in sorted(cfg["w"].items()))
    return (f"w[{w}] K={cfg['K']:g} W={cfg['W']} sel={cfg['sel']} lam={cfg['lam']:g} "
            f"gpow={cfg['gpow']:g} kern={cfg['kern']} frac={cfg['frac']:.3f}")


# --------------------------------------------------------------------------- sub-commands


def cmd_diag(a):
    pools, rows, ho = load_pools(a.targets, a.opening)
    print("Open (measurable) versus held-out missense, public covariates only.\n"
          "smd = standardised mean difference (held minus open, in open SDs); ks = KS statistic.\n")
    out = {}
    for g in TARGETS:
        openm = [r for r in rows if r["gene"] == g]
        held = [r for r in ho[g] if not r["stop"]]
        print(f"-- {g}: {len(openm)} open missense, {len(held)} held-out missense")
        out[g] = {}
        for f in ("rsa", "plddt", "grantham", "blosum", "frac"):
            x = np.array([r[f] for r in openm if r.get(f) is not None], float)
            y = np.array([r[f] for r in held if r.get(f) is not None], float)
            if len(x) < 3 or len(y) < 3:
                continue
            smd = (y.mean() - x.mean()) / (x.std() or 1.0)
            grid = np.sort(np.concatenate([x, y]))
            ks = float(np.abs(np.searchsorted(np.sort(x), grid, side="right") / len(x)
                              - np.searchsorted(np.sort(y), grid, side="right") / len(y)).max())
            out[g][f] = {"smd": float(smd), "ks": ks, "n_open": len(x), "n_held": len(y)}
            print(f"   {f:9s} open mean {x.mean():8.3f}  held mean {y.mean():8.3f}  "
                  f"smd {smd:+.2f}  ks {ks:.2f}")
        tiers_o = {t: sum(1 for r in openm if tier_of(r["rsa"], r["plddt"]) == t) for t in "ABC"}
        tiers_h = pools[g].quota
        print(f"   tiers open {tiers_o}  held {tiers_h}")
        out[g]["tiers_open"], out[g]["tiers_held"] = tiers_o, tiers_h
        pos_h = np.array([r["position"] for r in held])
        pos_o = np.array([r["position"] for r in openm])
        gap = [int(np.abs(pos_o - p).min()) for p in pos_h]
        print(f"   nearest open neighbour of a held-out change: median {np.median(gap):.0f} "
              f"residues, {sum(1 for x in gap if x <= 25)}/{len(gap)} within 25\n")
        out[g]["nearest_open_gap_median"] = float(np.median(gap))
    flagged = [(g, f) for g in out for f, v in out[g].items()
               if isinstance(v, dict) and "smd" in v and abs(v["smd"]) > 0.5]
    print("Gate A (|smd| <= 0.5 on every public covariate):",
          "PASS" if not flagged else f"FLAGGED {flagged}")
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)


def nested_once(pools, rows, ho, seed, a, cache):
    """One repetition: selection and evaluation draws are disjoint seed families."""
    sel = {g: pools[g].draws(1000 + seed, a.sel_draws) for g in TARGETS}
    ev = {g: pools[g].draws(5000 + seed, a.eval_draws) for g in TARGETS}
    ev_m = {g: pools[g].draws(6000 + seed, a.eval_draws, matched=True) for g in TARGETS}
    ev_d = {g: pools[g].draws(7000 + seed, a.eval_draws, scale=0.5) for g in TARGETS}
    rng = random.Random(seed)
    rec = {"seed": seed, "folds": {}}
    for name, cfg in (("v3", V3), ("v4", V4)):
        rec[name] = {"primary": prot_scores(pools, ev, cfg), "matched": prot_scores(pools, ev_m, cfg),
                     "dense": prot_scores(pools, ev_d, cfg)}
    for held in TARGETS:
        train = {g: sel[g] for g in TARGETS if g != held}
        ca, _ = climb(train, [V3, V4], a.iters, rng, cache)
        cb, _ = grid_search(train, cache)
        rec["folds"][held] = {}
        for tag, cfg in (("hill", ca), ("grid", cb)):
            rec["folds"][held][tag] = {
                "cfg": cfg,
                "primary": float(ev[held].mcc(cfg).mean()),
                "matched": float(ev_m[held].mcc(cfg).mean()),
                "dense": float(ev_d[held].mcc(cfg).mean())}
    return rec


def boot_ci(vals, n=4000, seed=0):
    vals = np.asarray(vals, float)
    rng = np.random.default_rng(seed)
    m = np.array([vals[rng.integers(0, len(vals), len(vals))].mean() for _ in range(n)])
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def summarise(recs, tags=("hill", "grid"), regimes=("primary", "matched", "dense")):
    lines, out = [], {}
    for reg in regimes:
        v3 = np.array([[r["v3"][reg][g] for g in TARGETS] for r in recs])
        v4 = np.array([[r["v4"][reg][g] for g in TARGETS] for r in recs])
        lines.append(f"[{reg}] n_seeds={len(recs)}  v3 {v3.mean():+.3f} (sd {v3.mean(1).std():.3f})  "
                     f"v4 {v4.mean():+.3f} (sd {v4.mean(1).std():.3f})  "
                     f"v3 per protein {np.round(v3.mean(0), 3).tolist()}  "
                     f"v4 per protein {np.round(v4.mean(0), 3).tolist()}")
        for tag in tags:
            cand = np.array([[r["folds"][g][tag][reg] for g in TARGETS] for r in recs])
            d3, d4 = (cand - v3), (cand - v4)
            lo3, hi3 = boot_ci(d3.mean(1))
            lo4, hi4 = boot_ci(d4.mean(1))
            wins3 = int((d3.mean(1) > 0).sum())
            lines.append(f"   {tag:4s} nested {cand.mean():+.3f}  d_v3 {d3.mean():+.3f} "
                         f"[{lo3:+.3f},{hi3:+.3f}] wins {wins3}/{len(recs)} "
                         f"per-prot d_v3 {np.round(d3.mean(0), 3).tolist()} | "
                         f"d_v4 {d4.mean():+.3f} [{lo4:+.3f},{hi4:+.3f}] "
                         f"per-prot d_v4 {np.round(d4.mean(0), 3).tolist()}")
            out[f"{reg}/{tag}"] = {"nested": float(cand.mean()), "d_v3": float(d3.mean()),
                                   "ci_v3": [lo3, hi3], "d_v4": float(d4.mean()),
                                   "ci_v4": [lo4, hi4], "wins_v3": wins3,
                                   "per_prot_d_v3": d3.mean(0).tolist(),
                                   "per_prot_d_v4": d4.mean(0).tolist()}
        out[f"{reg}/v3"] = float(v3.mean())
        out[f"{reg}/v4"] = float(v4.mean())
    return lines, out


def cmd_nested(a):
    pools, rows, ho = load_pools(a.targets, a.opening)
    cache = Cache()
    recs, t0 = [], time.time()
    for s in range(a.seed0, a.seed0 + a.seeds):
        recs.append(nested_once(pools, rows, ho, s, a, cache))
        r = recs[-1]
        print(f"[{time.time() - t0:6.0f}s] seed {s}: "
              + " ".join(f"{t} {np.mean([r['folds'][g][t]['primary'] for g in TARGETS]):+.3f}"
                         for t in ("hill", "grid"))
              + f" | v3 {np.mean(list(r['v3']['primary'].values())):+.3f}"
              + f" v4 {np.mean(list(r['v4']['primary'].values())):+.3f}", flush=True)
    lines, summ = summarise(recs)
    print("\n".join(lines))
    json.dump({"args": vars(a), "records": recs, "summary": summ}, open(a.out, "w"), indent=1)


def cmd_null(a):
    pools0, rows, ho = load_pools(a.targets, a.opening)
    res, t0 = [], time.time()
    for i in range(a.perms):
        pools = {g: Pool(g, rows, ho[g], permute_seed=900 + i * 3 + j)
                 for j, g in enumerate(TARGETS)}
        rec = nested_once(pools, rows, ho, 400 + i, a, Cache())
        row = {"hill": float(np.mean([rec["folds"][g]["hill"]["primary"] for g in TARGETS])),
               "grid": float(np.mean([rec["folds"][g]["grid"]["primary"] for g in TARGETS])),
               "v3": float(np.mean(list(rec["v3"]["primary"].values()))),
               "v4": float(np.mean(list(rec["v4"]["primary"].values())))}
        res.append(row)
        print(f"[{time.time() - t0:6.0f}s] perm {i}: " + " ".join(f"{k} {v:+.3f}" for k, v in row.items()),
              flush=True)
    summ = {k: {"mean": float(np.mean([r[k] for r in res])),
                "p95": float(np.percentile([r[k] for r in res], 95)),
                "max": float(max(r[k] for r in res))} for k in res[0]}
    print(json.dumps(summ, indent=1))
    json.dump({"args": vars(a), "perms": res, "summary": summ}, open(a.out, "w"), indent=1)


def pooled_final(pools, seeds, a, cache, tag):
    """Select once on selection draws of every protein and every seed (union of draw families)."""
    rng = random.Random(77)
    best_by = []
    for s in seeds:
        sel = {g: pools[g].draws(1000 + s, a.sel_draws) for g in TARGETS}
        if tag == "hill":
            cfg, _ = climb(sel, [V3, V4], a.iters, rng, cache)
        else:
            cfg, _ = grid_search(sel, cache)
        best_by.append(cfg)
    # stability: rescore every per-seed finalist on every seed's selection draws, keep the best mean
    alls = [{g: pools[g].draws(1000 + s, a.sel_draws) for g in TARGETS} for s in seeds]
    uniq = {key(c): c for c in best_by}
    scored = [(np.mean([cache.obj(d, c) for d in alls]), c) for c in uniq.values()]
    scored.sort(key=lambda t: -t[0])
    return scored[0][1], scored[0][0], len(uniq)


def cmd_final(a):
    """Pooled finalist per procedure, read on fresh draw seeds and on pool subsamples.

    READ THIS BEFORE QUOTING ANY NUMBER FROM THIS COMMAND. The finalist is selected on the open
    changes of all three proteins, and fresh draw seeds and pool subsamples are drawn from those
    SAME changes, so every figure here is in-pool and optimistic: a rule with many free weights
    scores far above its honest level (the 12-feature hillclimb reads +0.54 here and +0.34 nested).
    This command checks that a finalist is stable across draw seeds, and nothing else. The honest
    comparison is `nested` (leave-one-protein-out), never this.
    """
    pools, rows, ho = load_pools(a.targets, a.opening)
    cache = Cache()
    seeds = list(range(a.seed0, a.seed0 + a.seeds))
    result = {"finalists": {}}
    fresh = [9000 + i for i in range(a.fresh)]
    for tag in ("hill", "grid"):
        cfg, v, nuniq = pooled_final(pools, seeds, a, cache, tag)
        print(f"{tag}: pooled finalist (of {nuniq} per-seed winners): {describe(cfg)}  "
              f"select obj {v:+.3f}", flush=True)
        regs = {"primary": [], "matched": [], "dense": []}
        base = {"v3": {k: [] for k in regs}, "v4": {k: [] for k in regs}, tag: {k: [] for k in regs}}
        for s in fresh:
            for reg, kw in (("primary", {}), ("matched", {"matched": True}), ("dense", {"scale": 0.5})):
                d = {g: pools[g].draws(s, a.eval_draws, **kw) for g in TARGETS}
                for name, c in (("v3", V3), ("v4", V4), (tag, cfg)):
                    base[name][reg].append([float(d[g].mcc(c).mean()) for g in TARGETS])
        info = {"cfg": cfg, "select_obj": float(v), "in_pool_optimistic": True, "regimes": {}}
        for reg in regs:
            v3 = np.array(base["v3"][reg])
            v4 = np.array(base["v4"][reg])
            cd = np.array(base[tag][reg])
            lo, hi = boot_ci((cd - v3).mean(1))
            info["regimes"][reg] = {"cand": cd.mean(0).tolist(), "v3": v3.mean(0).tolist(),
                                    "v4": v4.mean(0).tolist(), "d_v3": float((cd - v3).mean()),
                                    "ci_v3": [lo, hi], "d_v4": float((cd - v4).mean()),
                                    "mean_cand": float(cd.mean()), "mean_v3": float(v3.mean()),
                                    "mean_v4": float(v4.mean())}
            print(f"  in-pool fresh[{reg}] cand {cd.mean():+.3f} {np.round(cd.mean(0), 3).tolist()}  "
                  f"v3 {v3.mean():+.3f} {np.round(v3.mean(0), 3).tolist()}  "
                  f"v4 {v4.mean():+.3f} {np.round(v4.mean(0), 3).tolist()}  "
                  f"d_v3 {(cd - v3).mean():+.3f} [{lo:+.3f},{hi:+.3f}]")
        # pool-level uncertainty: subsample 80% of every pool, same held:pool ratio
        dv3, dv4 = [], []
        for r in range(a.subs):
            sp = {g: Pool(g, rows, ho[g], subsample=(31 * r + 5, 0.8,
                                                      sum(1 for x in rows if x["gene"] == g)))
                  for g in TARGETS}
            d = {g: sp[g].draws(8000 + r, 100) for g in TARGETS}
            c = np.mean([d[g].mcc(cfg).mean() for g in TARGETS])
            dv3.append(c - np.mean([d[g].mcc(V3).mean() for g in TARGETS]))
            dv4.append(c - np.mean([d[g].mcc(V4).mean() for g in TARGETS]))
        info["pool_subsample"] = {
            "d_v3_mean": float(np.mean(dv3)), "d_v3_p_pos": float(np.mean(np.array(dv3) > 0)),
            "d_v3_ci": [float(np.percentile(dv3, 2.5)), float(np.percentile(dv3, 97.5))],
            "d_v4_mean": float(np.mean(dv4)), "d_v4_p_pos": float(np.mean(np.array(dv4) > 0))}
        print(f"  in-pool pool-subsample d_v3 {np.mean(dv3):+.3f} P(>0)={np.mean(np.array(dv3) > 0):.2f}  "
              f"d_v4 {np.mean(dv4):+.3f} P(>0)={np.mean(np.array(dv4) > 0):.2f}", flush=True)
        result["finalists"][tag] = info
    json.dump({"args": vars(a), **result}, open(a.out, "w"), indent=1)


def mcc_adaptive_fraction(d, cfg, a, b):
    """MCC when the call fraction moves with the fatal rate the agent measures on its neighbours.

    call = clip(round((a + b * (rate - mean rate over draws)) * k)), where rate is the fraction of
    the agent's own measured neighbours below the fatal cut. b = 0 is the fixed-fraction rule.
    """
    p = d.pool
    w = np.array([cfg["w"].get(f, 0.0) for f in FEATURES])
    sev = (p.X @ w)[d.S]
    if cfg["K"]:
        sev = sev - cfg["K"] * d.nb_term(cfg)
    C, _ = d.neighbours(cfg["sel"], cfg["W"])
    rate = p.fatal[C].mean(axis=1)
    k = d.k
    call = np.clip(np.round((a + b * (rate - rate.mean())) * k), 1, k - 1).astype(int)
    order = np.argsort(-sev, axis=1, kind="stable")
    cs = np.cumsum(np.take_along_axis(d.fat, order, axis=1), axis=1)
    tp = cs[np.arange(len(call)), call - 1]
    P = d.fat.sum(axis=1)
    fp, fn = call - tp, P - tp
    tn = k - call - fn
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return float(np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1.0), 0.0).mean())


def cmd_adapt(a):
    """Does letting the call fraction follow the measured fatal rate beat a fixed fraction?"""
    pools, rows, ho = load_pools(a.targets, a.opening)
    grid = list(itertools.product((0.2, 0.25, 0.3, 0.35, 0.4), (0.0, 0.5, 1.0, 1.5, 2.0, 3.0)))
    res = []
    for s in range(a.seed0, a.seed0 + a.seeds):
        sel = {g: pools[g].draws(1000 + s, a.sel_draws) for g in TARGETS}
        ev = {g: pools[g].draws(5000 + s, a.eval_draws) for g in TARGETS}
        tab = {(x, y, g): mcc_adaptive_fraction(sel[g], V4, x, y) for x, y in grid for g in TARGETS}
        evt = {(x, y, g): mcc_adaptive_fraction(ev[g], V4, x, y) for x, y in grid for g in TARGETS}
        nested, base = [], []
        for h in TARGETS:
            tr = [g for g in TARGETS if g != h]
            best = max(grid, key=lambda ab: np.mean([tab[(ab[0], ab[1], g)] for g in tr]))
            nested.append(evt[(best[0], best[1], h)])
            base.append(evt[(0.3, 0.0, h)])
        res.append((float(np.mean(nested)), float(np.mean(base))))
    r = np.array(res)
    d = r[:, 0] - r[:, 1]
    lo, hi = boot_ci(d)
    print(f"nested adaptive fraction {r[:, 0].mean():+.3f}  v4 fixed 0.30 {r[:, 1].mean():+.3f}  "
          f"delta {d.mean():+.3f} [{lo:+.3f},{hi:+.3f}]  wins {(d > 0).sum()}/{len(d)}")
    if a.out:
        json.dump({"nested": r[:, 0].tolist(), "v4": r[:, 1].tolist(), "delta": float(d.mean()),
                   "ci": [lo, hi], "wins": int((d > 0).sum())}, open(a.out, "w"), indent=1)


def cmd_paired(a):
    """How far apart are v3 and v4 on a single draw, so one scored draw can be read fairly."""
    pools, rows, ho = load_pools(a.targets, a.opening)
    diffs = []
    for s in range(a.seed0, a.seed0 + a.seeds):
        d = {g: pools[g].draws(5000 + s, a.eval_draws) for g in TARGETS}
        per = np.stack([d[g].mcc(V4) - d[g].mcc(V3) for g in TARGETS])   # 3 x D, same draws
        diffs.append(per.mean(axis=0))
    diffs = np.concatenate(diffs)
    scored = -0.047
    print(f"v4 minus v3 per simulated draw: mean {diffs.mean():+.3f}  sd {diffs.std():.3f}  "
          f"P(v4 > v3) {np.mean(diffs > 0):.2f}  P(diff <= {scored:+.3f}) {np.mean(diffs <= scored):.3f}")
    if a.out:
        json.dump({"mean": float(diffs.mean()), "sd": float(diffs.std()),
                   "p_v4_better": float(np.mean(diffs > 0)),
                   "p_at_or_below_scored": float(np.mean(diffs <= scored))}, open(a.out, "w"), indent=1)


def main():
    ap_ = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap_.add_argument("cmd", choices=("diag", "nested", "null", "final", "adapt", "paired"))
    ap_.add_argument("--targets", required=True)
    ap_.add_argument("--opening", required=True)
    ap_.add_argument("--out", default=None)
    ap_.add_argument("--seeds", type=int, default=10)
    ap_.add_argument("--seed0", type=int, default=1)
    ap_.add_argument("--iters", type=int, default=1500)
    ap_.add_argument("--sel-draws", type=int, default=150, dest="sel_draws")
    ap_.add_argument("--eval-draws", type=int, default=300, dest="eval_draws")
    ap_.add_argument("--perms", type=int, default=20)
    ap_.add_argument("--fresh", type=int, default=10)
    ap_.add_argument("--subs", type=int, default=100)
    ap_.add_argument("--esm", default=None, help="esm_features.py output; adds the 'esm' feature")
    a = ap_.parse_args()
    use_esm(a.esm)
    {"diag": cmd_diag, "nested": cmd_nested, "null": cmd_null, "final": cmd_final,
     "adapt": cmd_adapt, "paired": cmd_paired}[a.cmd](a)


if __name__ == "__main__":
    main()
