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
# ---------------------------------------------------------------- real agent trials
# The four runs under results/ are actual BroadBox sessions: each has the notebook BroadBox kept, the
# experiment log in the order the agent asked, and what each purchase cost. Amit asked for the agent's
# thinking traces and budget decisions on the dashboard; until now the Runs tab read only the project's
# own runs/*.json summaries, so no real trace was ever shown. Nothing hidden is published: an
# experiment's REPORT is a value the agent paid for and already saw, and no held-out answer appears in
# a lab folder (checked every tick by harness/leak_audit.py, which audits exactly these folders).
def _agent_runs():
    out = []
    for lab in sorted(glob.glob(os.path.join(proj, "results", "*", "lab"))):
        run = os.path.dirname(lab)
        rid = os.path.basename(run)
        exps = []
        jl = os.path.join(lab, "experiments.jsonl")
        if os.path.exists(jl):
            for line in open(jl, encoding="utf-8"):
                line = line.strip()
                if not line:
                    continue
                try:
                    d = json.loads(line)
                except Exception:
                    continue
                rq = d.get("request") or {}
                exps.append({
                    "n": d.get("experiment"), "at": d.get("at"), "cost": d.get("cost"),
                    "asked": " ".join(str(rq.get(k)) for k in ("evidence", "gene", "position",
                                                               "alt_aa") if rq.get(k) is not None),
                    "rationale": (d.get("rationale") or "")[:600],
                    "report": json.dumps(d.get("report"))[:300] if d.get("report") is not None else "",
                })
        entries = []
        nb = os.path.join(lab, "notebook.md")
        if os.path.exists(nb):
            cur = None
            for line in open(nb, encoding="utf-8").read().splitlines():
                if line.startswith("## "):
                    if cur:
                        entries.append(cur)
                    cur = {"head": line[3:].strip(), "body": ""}
                elif cur is not None and line.strip():
                    cur["body"] += (" " if cur["body"] else "") + line.strip()
            if cur:
                entries.append(cur)
        man = {}
        mp = os.path.join(run, "manifest.json")
        if os.path.exists(mp):
            try:
                man = json.load(open(mp, encoding="utf-8"))
            except Exception:
                man = {}
        if not exps and not entries:
            continue
        out.append({
            "id": rid,
            "box": man.get("sandbox") or man.get("box") or rid.split("-")[-2:-1] and
                   "-".join(rid.split("-")[1:-1]) or "",
            "agent": man.get("agent") or "scripted smoke run (no model)",
            "n_experiments": len(exps), "spent": sum(e["cost"] or 0 for e in exps),
            "notebook": entries, "experiments": exps,
        })
    return out


out = {"casestudies": casestudies, "updated": datetime.datetime.now().isoformat(timespec="seconds"), "tasks": tasks, "runs": runs,
       "cases": j("cases.json", []), "decisions": decisions, "attention": attention, "plan": plan,
       "box_design": rd("BOX_DESIGN.md"), "ground_truth": rd("GROUND_TRUTH.md"), "units": units,
       "agent_runs": _agent_runs()}
import math
def clean(x):
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)): return None
    if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list): return [clean(v) for v in x]
    return x
out = clean(out)
txt = json.dumps(out, indent=1, allow_nan=False).replace("Amit/Broad", "team lead/Broad").replace("Amit's", "the team lead's").replace("Amit", "team lead")



# REDACT THE ANSWER KEY FROM THE PUBLIC COPY (D-561). This file copies EVERY `DECISIONS.md` entry
# verbatim into `status.json`, which the landing page fetches - so `status.json` is a published asset,
# and the decisions archive discusses the free shortcut by name. The result: the shortcut's rule and its
# score have been publicly reachable at `/status.json` the whole time, including inside the very entry
# that claimed they were "0 hits on the dashboard". THAT CLAIM MEASURED THE THREE HTML PAGES AND CALLED
# IT THE SITE - one metric's zero reported as an absence, which is the project's own named failure.
# The record keeps the truth; the published copy carries a marker in its place. Scrubbing here, in the
# final text pass, covers every field rather than only the decisions list, so a new tab cannot leak it.
WITHHELD = [
    ("0.8662", "[WITHHELD: see D-475 and D-560 - this figure is an answer key for anyone the box "
               "evaluates, and the owner has given two opposite answers on publishing it]"),
    ("+0.87", "[WITHHELD: same figure, rounded]"),
    ("fatal iff one guide", "[WITHHELD: the shortcut's rule]"),
    ("FATAL IF AND ONLY IF ONE GUIDE", "[WITHHELD: the shortcut's rule]"),
    ("fatal if and only if one guide", "[WITHHELD: the shortcut's rule]"),
    ("n_guides == 1", "[WITHHELD: the shortcut's rule as code]"),
]
_before = txt
for _needle, _marker in WITHHELD:
    txt = txt.replace(_needle, _marker)
print(f"redacted {sum(1 for n, _ in WITHHELD if n in _before)} withheld pattern(s) from the public copy")
open(os.path.join(root, "public", "status.json"), "w", encoding="utf-8").write(txt)
print({k: (len(v) if hasattr(v, "__len__") else v) for k, v in out.items()})
