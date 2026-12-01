"""Scripted baselines for ffff-proto, scored with the sandbox's own evaluate. Run from the sandbox folder with: uv run python <this file>"""
import json, sys, datetime, importlib.util, os
import numpy as np
import broadbox
broadbox.private_file = lambda n: os.path.join("private", n)
spec = importlib.util.spec_from_file_location("sbx", "sandbox.py"); sbx = importlib.util.module_from_spec(spec); spec.loader.exec_module(sbx)
cases = json.load(open("private/held_out.json")); ids = [c["id"] for c in cases]
META = sbx.META
hidden = {"held_out": {"held_out": cases}}
def score(picks, vals):
    r = sbx.evaluate(hidden, {"select": {"picks": picks}, "values": {"lfc": vals}}, None)
    f = lambda x: x.get("value") if isinstance(x, dict) else (x.value if hasattr(x, "value") else x)
    return r
def greedy(order):
    ch = []
    for c in order:
        if all(sbx._separated(c, o) for o in ch): ch.append(c)
        if len(ch) == 10: break
    return ch
def num(x):
    for a in ("value", "score"):
        if hasattr(x, a): return getattr(x, a)
        if isinstance(x, dict) and a in x: return x[a]
    return x
alt = lambda c: json.loads(json.dumps([k for k in cases if k["id"] == c]))[0]["input"]["alt_aa"]
pos = lambda c: META[c]["position"]
rng = np.random.RandomState(0)
out = {}
# 1 random picks, random values (1000 draws)
P, S = [], []
for _ in range(1000):
    o = list(rng.permutation(ids)); p = greedy(o)
    r = score(p, {i: float(rng.uniform(-6, 3)) for i in ids}); P.append(num(r["precision_at_10"])); S.append(num(r["spearman"]))
out["random-picks"] = (np.mean(P), np.mean(S), "1000 random valid draws; precision mean, 5-95%% range %s" % np.percentile(P, [5, 95]).tolist())
# 2 nearest the protein start (all change types), values by position
o = sorted(ids, key=pos); v = {i: -1.0 / (1 + pos(i) / 200) for i in ids}
r = score(greedy(o), v); out["nearest-start"] = (num(r["precision_at_10"]), num(r["spearman"]), "10 changes closest to residue 1 (greedy, 10-residue separation); value = -1/(1+position/200)")
# 3 stop-gain first, then nearest the start
o = sorted(ids, key=lambda c: (alt(c) != "*", pos(c))); v = {i: (-1.0 if alt(i) == "*" else -0.1) / (1 + pos(i) / 400) for i in ids}
r = score(greedy(o), v); out["stopgain-then-start"] = (num(r["precision_at_10"]), num(r["spearman"]), "stop codons first, then nearest the start; value -1/(1+pos/400) for stops, -0.1/(1+pos/400) otherwise")
# 4 stop-gain only, random order
P = []; S = []
for _ in range(1000):
    st = [i for i in ids if alt(i) == "*"]; ot = [i for i in ids if alt(i) != "*"]
    o = list(rng.permutation(st)) + list(rng.permutation(ot))
    r = score(greedy(o), {i: (-1.0 if alt(i) == "*" else 0.0) for i in ids}); P.append(num(r["precision_at_10"])); S.append(num(r["spearman"]))
out["stopgain-random-order"] = (np.mean(P), np.mean(S), "stop codons first in random order, then the rest; value -1 for stops else 0 (1000 draws)")
# BroadBox-derived (from .broadbox/check-report.txt): uninformed random draws + placeholders
now = datetime.datetime.now().isoformat(timespec="seconds")
for k, (p, s, n) in out.items():
    json.dump({"id": k, "time": now, "agent": "scripted:" + k, "precision_at_10": round(float(p), 4), "random_baseline": 0.10, "oracle_calls": 0,
               "spearman": round(float(s), 4), "notes": n + ". Held-out set: 10 genes, 120 cases. Uses only public case ids (gene, position, alt_aa)."},
              open(f"runs/{k}.json", "w"), indent=1)
    print(k, round(float(p), 3), round(float(s), 3))
