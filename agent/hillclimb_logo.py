"""Rule search with leave-one-GENE-out selection, over every menu gene the box lets anyone measure.

hillclimb.py could only hold out one of three proteins, and its nested estimate showed that harder
search there buys nothing: selection on two proteins does not transfer to the third. This widens
the data to every gene with open measurements (probe_oracle.py over the whole menu) and public
per-residue features (fetch_structures.py: AlphaFold pLDDT, C-alpha contact burial, AlphaMissense),
and selects with a gene held out at a time.

Two numbers per config family matter, and both are read on genes the search did not see:
  logo   mean MCC over held-out genes of the rule chosen without them
  target mean MCC on HNRNPU, KPNB1 and SF3B1 of a rule chosen on the OTHER genes only

Every gene's draws mimic the box: a held-out-sized sample, 18 open neighbours measured, the top
fraction called fatal. No held-out change of the box is used anywhere; the three targets enter only
through their open changes, as before.

  python -I agent/hillclimb_logo.py --targets T.jsonl --others O.jsonl --structures S.json \
      --out out.json [--iters N] [--draws D] [--seed S]
"""
import argparse
import json
import random
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/hoangdang/Documents/ai-coscientist/agent")
from analyse_probe import CUT, chem  # noqa: E402

CHEM = "/Users/hoangdang/Documents/ai-coscientist/knowledge/protein/substitution_chemistry.json"
TARGETS = ("HNRNPU", "KPNB1", "SF3B1")
HELD = 28
HELD_N = {"HNRNPU": 28, "KPNB1": 26, "SF3B1": 28}   # the box's own held-out sizes; 28 elsewhere
BUDGET = 18
FEATURES = ("plddt", "contacts", "am", "blosum", "grantham", "dhydro", "dvol", "dcharge",
            "gly_out", "pro_in", "plddt_win", "contacts_win", "pos")
WEIGHT_STEPS = (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0)
WINDOWS = (10, 25, 40)
KS = (0.0, 1.0, 2.0, 3.0)
FRACS = (0.20, 0.25, 0.30, 0.35, 0.40)
# v4's rule restated on these features: contacts stands in for burial (-RSA).
V4 = {"w": {"contacts": 1.0, "plddt": 1.0, "blosum": 0.25}, "W": 25, "K": 2.0, "frac": 0.30}
AM_ONLY = {"w": {"am": 1.0}, "W": 25, "K": 0.0, "frac": 0.30}


def mean_or_none(vals):
    vals = [v for v in vals if v is not None]
    return sum(vals) / len(vals) if vals else None


def load(targets, others, structures):
    blosum, grantham, _ = chem()
    props = json.load(open(CHEM, encoding="utf-8"))["properties"]["by_residue"]
    st = json.load(open(structures, encoding="utf-8"))
    rows = []
    for path in (targets, others):
        for l in open(path, encoding="utf-8"):
            r = json.loads(l)
            if not r["ok"] or r["lfc"] is None or r["alt_aa"] == "*":
                continue
            g = st.get(r["gene"])
            res = g and g["residues"].get(str(r["position"]))
            if not res:
                continue
            a, b = props[r["ref_aa"]], props[r["alt_aa"]]
            win = [g["residues"].get(str(p)) for p in range(r["position"] - 5, r["position"] + 6)]
            win = [w for w in win if w]
            r.update({
                "plddt": res["plddt"], "contacts": res["contacts"],
                "am": res["am"].get(r["alt_aa"]),
                "blosum": blosum.get(r["ref_aa"], {}).get(r["alt_aa"]),
                "grantham": grantham.get(r["ref_aa"], {}).get(r["alt_aa"]),
                "dhydro": b["hydropathy_kd"] - a["hydropathy_kd"],
                "dvol": b["volume_A3"] - a["volume_A3"],
                "dcharge": abs(b["charge_ph7"] - a["charge_ph7"]),
                "gly_out": float(r["ref_aa"] == "G"), "pro_in": float(r["alt_aa"] == "P"),
                "plddt_win": mean_or_none([w["plddt"] for w in win]),
                "contacts_win": mean_or_none([w["contacts"] for w in win]),
                "pos": res["canonical"] / g["length"],
                "fatal": r["lfc"] < CUT})
            rows.append(r)
    return rows


class Gene:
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
        self.k = min(HELD_N.get(gene, HELD), n - BUDGET)
        self.draws = [np.array(rng.sample(range(n), self.k)) for _ in range(draws)]
        self._nb = {}

    def nb(self, W):
        if W in self._nb:
            return self._nb[W]
        out, idx = [], np.arange(len(self.rows))
        for s in self.draws:
            rest = np.setdiff1d(idx, s)
            d = np.abs(self.pos[rest][:, None] - self.pos[s][None, :])
            chosen = rest[np.argsort(d.min(axis=1), kind="stable")[:BUDGET]]
            M = self.lfc[chosen].mean()
            dd = np.abs(self.pos[chosen][:, None] - self.pos[s][None, :]) <= W
            cnt = dd.sum(axis=0)
            out.append(np.where(cnt > 0, (self.lfc[chosen][:, None] * dd).sum(axis=0)
                                / np.maximum(cnt, 1), M) - M)
        self._nb[W] = out
        return out

    def score(self, cfg):
        w = np.array([cfg["w"].get(f, 0.0) for f in FEATURES])
        base = self.X @ w
        nbs = self.nb(cfg["W"]) if cfg["K"] else None
        vals = []
        for i, s in enumerate(self.draws):
            sev = base[s] - (cfg["K"] * nbs[i] if nbs is not None else 0.0)
            n = len(s)
            k = max(1, min(n - 1, round(cfg["frac"] * n)))
            pred = np.zeros(n, bool)
            pred[np.argsort(-sev, kind="stable")[:k]] = True
            t = self.fatal[s]
            tp = (pred & t).sum(); tn = (~pred & ~t).sum(); fp = (pred & ~t).sum(); fn = (~pred & t).sum()
            den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
            if den:
                vals.append((tp * tn - fp * fn) / den)
        return float(np.mean(vals)) if vals else 0.0


def mutate(cfg, rng):
    c = {"w": dict(cfg["w"]), "W": cfg["W"], "K": cfg["K"], "frac": cfg["frac"]}
    x = rng.random()
    if x < 0.6:
        c["w"][rng.choice(FEATURES)] = rng.choice(WEIGHT_STEPS)
    elif x < 0.75:
        c["K"] = rng.choice(KS)
    elif x < 0.85:
        c["W"] = rng.choice(WINDOWS)
    else:
        c["frac"] = rng.choice(FRACS)
    c["w"] = {k: v for k, v in c["w"].items() if v}
    return c


def climb(genes, start, iters, rng):
    obj = lambda c: float(np.mean([g.score(c) for g in genes]))  # noqa: E731
    best, bv = start, obj(start)
    cur, cv = best, bv
    for it in range(iters):
        if it and it % 300 == 0:
            cur = mutate(mutate(best, rng), rng)
            cv = obj(cur)
        cand = mutate(cur, rng)
        v = obj(cand)
        if v >= cv:
            cur, cv = cand, v
            if v > bv:
                best, bv = cand, v
    return best, bv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True)
    ap.add_argument("--others", required=True)
    ap.add_argument("--structures", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--iters", type=int, default=1500)
    ap.add_argument("--draws", type=int, default=80)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-fatal", type=int, default=5)
    a = ap.parse_args()
    t0 = time.time()
    rows = load(a.targets, a.others, a.structures)
    names = sorted({r["gene"] for r in rows})
    usable = []
    for g in names:
        sub = [r for r in rows if r["gene"] == g]
        nf = sum(r["fatal"] for r in sub)
        if len(sub) >= BUDGET + 15 and nf >= a.min_fatal and len(sub) - nf >= a.min_fatal:
            usable.append(g)
    print(f"{len(rows)} open missense rows over {len(names)} genes; usable for scoring: "
          f"{len(usable)} {usable}", flush=True)
    # Selection and evaluation draws come from disjoint seed families, so no configuration is read
    # on the draws that chose it (hillclimb.py does the same; this script did not before).
    sel_genes = {g: Gene(g, rows, a.draws, 100 + a.seed) for g in usable}
    genes = {g: Gene(g, rows, 2 * a.draws, 5000 + a.seed) for g in usable}   # reads only
    others = [g for g in usable if g not in TARGETS]
    rng = random.Random(a.seed)

    rep = {"usable": usable, "baselines": {}}
    for name, cfg in (("v4", V4), ("am_only", AM_ONLY)):
        rep["baselines"][name] = {g: genes[g].score(cfg) for g in usable}
    # (1) the target test: choose on non-target genes only, read on the three targets
    best, sv = climb([sel_genes[g] for g in others], V4, a.iters, rng)
    tgt = {g: genes[g].score(best) for g in TARGETS if g in genes}
    rep["target_test"] = {"cfg": best, "select_score": sv, "targets": tgt,
                          "targets_mean": float(np.mean(list(tgt.values()))),
                          "v4_targets_mean": float(np.mean([rep["baselines"]["v4"][g] for g in tgt])),
                          "am_targets_mean": float(np.mean([rep["baselines"]["am_only"][g] for g in tgt]))}
    print(f"[{time.time() - t0:5.0f}s] chosen on {len(others)} non-target genes -> targets "
          f"{rep['target_test']['targets_mean']:+.3f} (v4 {rep['target_test']['v4_targets_mean']:+.3f}, "
          f"AlphaMissense alone {rep['target_test']['am_targets_mean']:+.3f}) cfg {best}", flush=True)
    # (2) leave-one-gene-out over the non-target genes
    logo = {}
    for g in others:
        b, _ = climb([sel_genes[o] for o in others if o != g], V4, a.iters // 3, rng)
        logo[g] = genes[g].score(b)
    rep["logo"] = logo
    rep["logo_mean"] = float(np.mean(list(logo.values())))
    rep["v4_logo_mean"] = float(np.mean([rep["baselines"]["v4"][g] for g in others]))
    rep["am_logo_mean"] = float(np.mean([rep["baselines"]["am_only"][g] for g in others]))
    print(f"[{time.time() - t0:5.0f}s] leave-one-gene-out over {len(others)}: search "
          f"{rep['logo_mean']:+.3f}, v4 {rep['v4_logo_mean']:+.3f}, AlphaMissense alone "
          f"{rep['am_logo_mean']:+.3f}", flush=True)
    json.dump(rep, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
