"""Overnight offline hillclimb of the harness rule, on open (never held-out) changes only.

The scored box reads one fixed held-out set, so tuning against scored runs overfits it. This
searches instead on the measurable missense changes of the three target proteins (probe_oracle.py's
JSONL), simulating held-out-sized draws exactly as learn_rule.py does, and reports a NESTED
leave-one-protein-out estimate: the whole search is rerun on two proteins and read once on the
third. Only that nested number is evidence; the in-sample best is optimistic by construction.

Search space, per config:
  weights over per-protein z-scored public features (structure, AlphaFold, substitution chemistry)
  neighbour window W, neighbour weight K, how the 18 measured neighbours are chosen
  the call fraction

Selection draws and evaluation draws use different seeds, so a config is never read on the draws
that chose it.

  python -I agent/hillclimb.py <targets.jsonl> <out.json> [--iters N] [--draws D] [--seed S]
"""
import argparse
import json
import random
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/hoangdang/Documents/ai-coscientist/agent")
from analyse_probe import CUT, TARGETS, annotate, chem, structural  # noqa: E402
from simulate_rule import HELD_N  # noqa: E402

CHEM = "/Users/hoangdang/Documents/ai-coscientist/knowledge/protein/substitution_chemistry.json"
BUDGET = 18
FEATURES = ("rsa", "plddt", "blosum", "grantham", "dhydro", "dvol", "dcharge", "gly_out",
            "pro_in", "rsa_win", "plddt_win", "pos")
WEIGHT_STEPS = (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0)
WINDOWS = (10, 15, 25, 40, 60)
KS = (0.0, 1.0, 2.0, 3.0, 4.0)
SELECTIONS = ("nearest", "coverage")
FRACS = (0.20, 0.25, 0.30, 0.35, 0.40, 0.45)
# Incumbent: what the v4 preamble ships. Sign convention: severity = sum(w * z), high = fatal.
V4 = {"w": {"rsa": -1.0, "plddt": 1.0, "blosum": 0.25}, "W": 25, "K": 2.0, "sel": "nearest",
      "frac": 0.30}
V3 = {"w": {"rsa": -1.0, "plddt": 1.0}, "W": 25, "K": 0.0, "sel": "nearest", "frac": 0.42}


def load_rows(path):
    rows = [json.loads(l) for l in open(path, encoding="utf-8")]
    rows = [r for r in rows if r["ok"] and r["lfc"] is not None]
    rsa, plddt, seq = structural()
    blosum, grantham, _ = chem()
    annotate(rows, rsa, plddt, seq, blosum, grantham)
    rows = [r for r in rows if not r["stop"]]
    props = json.load(open(CHEM, encoding="utf-8"))["properties"]["by_residue"]
    for r in rows:
        g, c = r["gene"], r["canonical"]
        a, b = props[r["ref_aa"]], props[r["alt_aa"]]
        r["dhydro"] = b["hydropathy_kd"] - a["hydropathy_kd"]
        r["dvol"] = b["volume_A3"] - a["volume_A3"]
        r["dcharge"] = abs(b["charge_ph7"] - a["charge_ph7"])
        r["gly_out"] = float(r["ref_aa"] == "G")
        r["pro_in"] = float(r["alt_aa"] == "P")
        win = [rsa[g].get(i) for i in range(c - 5, c + 6)]
        win = [v for v in win if v is not None]
        r["rsa_win"] = sum(win) / len(win) if win else None
        pw = plddt[g][max(0, c - 11):c + 10]
        r["plddt_win"] = sum(pw) / len(pw)
        r["pos"] = r["frac"]
        r["fatal"] = r["lfc"] < CUT
    return rows


class Protein:
    """One protein's open missense pool, its z-scored feature matrix and its fixed simulated draws."""

    def __init__(self, gene, rows, draws, seed):
        self.gene = gene
        self.rows = [r for r in rows if r["gene"] == gene]
        n = len(self.rows)
        X = np.zeros((n, len(FEATURES)))
        for j, f in enumerate(FEATURES):
            col = np.array([np.nan if r.get(f) is None else float(r[f]) for r in self.rows])
            ok = ~np.isnan(col)
            m, s = (col[ok].mean(), col[ok].std() or 1.0) if ok.sum() > 1 else (0.0, 1.0)
            X[:, j] = np.where(ok, (col - m) / s, 0.0)
        self.X = X
        self.pos = np.array([r["position"] for r in self.rows])
        self.lfc = np.array([r["lfc"] for r in self.rows])
        self.fatal = np.array([r["fatal"] for r in self.rows])
        rng = random.Random(seed)
        k = min(HELD_N[gene], n)
        self.draws = [np.array(rng.sample(range(n), k)) for _ in range(draws)]
        self._nb = {}

    def nb(self, W, sel):
        """Per draw: (nb - M) for each sampled change, from the 18 measured neighbours. Cached."""
        key = (W, sel)
        if key in self._nb:
            return self._nb[key]
        out = []
        all_idx = np.arange(len(self.rows))
        for s in self.draws:
            rest = np.setdiff1d(all_idx, s)
            d = np.abs(self.pos[rest][:, None] - self.pos[s][None, :])   # rest x sample
            if sel == "nearest":
                chosen = rest[np.argsort(d.min(axis=1), kind="stable")[:BUDGET]]
            else:   # coverage: greedily cover the most still-uncovered held-out changes within W
                covered = np.zeros(len(s), bool)
                picked, avail = [], list(range(len(rest)))
                for _ in range(min(BUDGET, len(rest))):
                    gain = [((d[i] <= W) & ~covered).sum() - 1e-3 * d[i].min() for i in avail]
                    i = avail.pop(int(np.argmax(gain)))
                    picked.append(i)
                    covered |= d[i] <= W
                chosen = rest[picked]
            M = self.lfc[chosen].mean()
            dd = np.abs(self.pos[chosen][:, None] - self.pos[s][None, :]) <= W
            cnt = dd.sum(axis=0)
            mean = np.where(cnt > 0, (self.lfc[chosen][:, None] * dd).sum(axis=0) / np.maximum(cnt, 1), M)
            out.append(mean - M)
        self._nb[key] = out
        return out

    def score(self, cfg):
        w = np.array([cfg["w"].get(f, 0.0) for f in FEATURES])
        base = self.X @ w
        nbs = self.nb(cfg["W"], cfg["sel"]) if cfg["K"] else None
        vals = []
        for i, s in enumerate(self.draws):
            sev = base[s] - (cfg["K"] * nbs[i] if nbs is not None else 0.0)
            n = len(s)
            k = max(1, min(n - 1, round(cfg["frac"] * n)))
            order = np.argsort(-sev, kind="stable")
            pred = np.zeros(n, bool)
            pred[order[:k]] = True
            t = self.fatal[s]
            tp = (pred & t).sum(); tn = (~pred & ~t).sum(); fp = (pred & ~t).sum(); fn = (~pred & t).sum()
            den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
            if den:
                vals.append((tp * tn - fp * fn) / den)
        return float(np.mean(vals)) if vals else -1.0


def mutate(cfg, rng):
    c = {"w": dict(cfg["w"]), "W": cfg["W"], "K": cfg["K"], "sel": cfg["sel"], "frac": cfg["frac"]}
    what = rng.random()
    if what < 0.55:
        f = rng.choice(FEATURES)
        c["w"][f] = rng.choice(WEIGHT_STEPS)
    elif what < 0.70:
        c["K"] = rng.choice(KS)
    elif what < 0.80:
        c["W"] = rng.choice(WINDOWS)
    elif what < 0.85:
        c["sel"] = rng.choice(SELECTIONS)
    else:
        c["frac"] = rng.choice(FRACS)
    c["w"] = {k: v for k, v in c["w"].items() if v}
    return c


def climb(proteins, start, iters, rng):
    """Stochastic hillclimb with restarts on the mean score over `proteins`."""
    def obj(c):
        return float(np.mean([p.score(c) for p in proteins]))
    best, best_v = start, obj(start)
    cur, cur_v = best, best_v
    for it in range(iters):
        if it and it % 400 == 0:            # restart from the best, perturbed
            cur = mutate(mutate(best, rng), rng)
            cur_v = obj(cur)
        cand = mutate(cur, rng)
        v = obj(cand)
        if v >= cur_v:
            cur, cur_v = cand, v
            if v > best_v:
                best, best_v = cand, v
    return best, best_v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("targets")
    ap.add_argument("out")
    ap.add_argument("--iters", type=int, default=2000)
    ap.add_argument("--draws", type=int, default=120)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    t0 = time.time()
    rows = load_rows(a.targets)
    sel = {g: Protein(g, rows, a.draws, seed=1000 + a.seed) for g in TARGETS}    # chooses
    ev = {g: Protein(g, rows, 2 * a.draws, seed=5000 + a.seed) for g in TARGETS}  # reads
    rng = random.Random(a.seed)

    report = {"seed": a.seed, "iters": a.iters, "draws": a.draws, "nested": {}}
    for name, ref in (("v3", V3), ("v4", V4)):
        report[name] = {g: ev[g].score(ref) for g in TARGETS}
        report[name]["mean"] = float(np.mean([report[name][g] for g in TARGETS]))
    nested = []
    for held in TARGETS:
        train = [sel[g] for g in TARGETS if g != held]
        best, _ = climb(train, V4, a.iters, rng)
        v = ev[held].score(best)
        nested.append(v)
        report["nested"][held] = {"cfg": best, "held_score": v}
        print(f"[{time.time() - t0:6.0f}s] held {held}: {v:+.3f}  (v4 {report['v4'][held]:+.3f})",
              flush=True)
    report["nested_mean"] = float(np.mean(nested))
    best, v = climb(list(sel.values()), V4, a.iters, rng)
    report["final"] = {"cfg": best, "select_score": v,
                       "eval": {g: ev[g].score(best) for g in TARGETS}}
    report["final"]["eval"]["mean"] = float(np.mean(list(report["final"]["eval"].values())))
    report["seconds"] = time.time() - t0
    json.dump(report, open(a.out, "w"), indent=1)
    print(f"nested {report['nested_mean']:+.3f} | v4 {report['v4']['mean']:+.3f} | "
          f"v3 {report['v3']['mean']:+.3f} | final eval {report['final']['eval']['mean']:+.3f} "
          f"cfg {best}", flush=True)


if __name__ == "__main__":
    main()
