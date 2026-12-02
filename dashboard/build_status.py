"""Builds dashboard/public/status.json from the project's own files.
Public literature, decisions, plan, schema and aggregate scores only. Never held-out answers or Broad data.
Run: python dashboard/build_status.py   then: cd dashboard && npx wrangler deploy"""
import json, glob, os, re, datetime
root = os.path.dirname(os.path.abspath(__file__)); proj = os.path.dirname(root)
def rd(n):
    p = os.path.join(proj, n)
    t = open(p, encoding="utf-8").read() if os.path.exists(p) else ""
    return t.replace("Amit's", "the team lead's").replace("Amit", "team lead")
def j(n, default):
    p = os.path.join(proj, n)
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else default
tasks = json.load(open(os.path.join(root, "tasks.json"), encoding="utf-8"))
RUN_KEYS = (
    "id", "time", "agent", "box", "precision_at_10", "mean_missense_mcc",
    "mean_missense_mcc_pct_of_ceiling", "spearman", "random_baseline", "oracle_calls",
    "missense_mcc_per_protein", "missense_mcc_per_protein_pct_of_ceiling",
    "stopgain_mcc_per_protein", "precision_missense_per_protein",
    "recall_missense_per_protein", "spearman_per_protein", "metric_note",
    "notes", "notebook", "experiments", "refused",
)
runs = [{k: r.get(k) for k in RUN_KEYS if k in r or k in ("id","time","agent","precision_at_10","spearman","random_baseline","oracle_calls","notes","notebook","experiments","refused")}
        for r in (json.load(open(f, encoding="utf-8")) for f in sorted(glob.glob(os.path.join(proj, "runs", "*.json")))
                  if not os.path.basename(f).startswith("credit_curve-"))]
decisions = []
for blk in re.split(r"(?m)^## ", rd("DECISIONS.md"))[1:]:
    head, _, body = blk.partition("\n"); decisions.append({"title": head.strip(), "body": body.strip()})
attention = [l.strip() for l in rd("HUMAN_ATTENTION.md").splitlines() if re.match(r"\d+\.", l.strip())]
plan = [l.strip() for l in rd("PLAN.md").splitlines() if l.strip() and not l.startswith("#")]
def prune(nodes):
    return [{"claim": n.get("claim"), "why": n.get("why"), "read": n.get("read"), "confidence": n.get("confidence"),
             "source": n.get("source"), "children": prune(n.get("children", []))} for n in nodes or []]
units = []
for f in sorted(glob.glob(os.path.join(proj, "research", "u*.json"))):
    d = json.load(open(f, encoding="utf-8"))
    ex = [e for e in d.get("excerpts", []) if e.get("read") in ("FULL", "PART")]
    units.append({"unit": d.get("unit"), "file": os.path.basename(f), "depth1": d.get("depth1"), "depth2": d.get("depth2"),
        "sources": d.get("sources", []), "nodes": prune(d.get("nodes")), "terms": d.get("terms", []),
        "excerpts": ex, "figure_data": d.get("figure_data", []), "unknowns": d.get("unknowns", []),
        "generalises": d.get("generalises")})
casestudies = [json.load(open(f, encoding="utf-8")) for f in sorted(glob.glob(os.path.join(proj, "casestudies", "*.json")))]
out = {"casestudies": casestudies, "updated": datetime.datetime.now().isoformat(timespec="seconds"), "tasks": tasks, "runs": runs,
       "cases": j("cases.json", []), "decisions": decisions, "attention": attention, "plan": plan,
       "box_design": rd("BOX_DESIGN.md"), "ground_truth": rd("GROUND_TRUTH.md"), "units": units}
import math
def clean(x):
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)): return None
    if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list): return [clean(v) for v in x]
    return x
out = clean(out)
txt = json.dumps(out, indent=1, allow_nan=False).replace("Amit/Broad", "team lead/Broad").replace("Amit's", "the team lead's").replace("Amit", "team lead")
open(os.path.join(root, "public", "status.json"), "w", encoding="utf-8").write(txt)
print({k: (len(v) if hasattr(v, "__len__") else v) for k, v in out.items()})
