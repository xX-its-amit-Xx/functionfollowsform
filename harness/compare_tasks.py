"""Score several contenders on ALL THREE of the box's tasks, with the box doing the scoring.

    python -P harness/compare_tasks.py --box ffff-proto5

WHY THIS EXISTS. Every number this project has reported about a skill came from a scorer I wrote,
measuring one thing (does the severity order fatal above tolerated). The box asks three questions, and
nobody had ever put a contender through all three and let the BOX score them:

    stage 1  labels      is each held-out change fatal, tolerated or undetermined
    stage 2  values      what is its log2 fold change
    stage 3  mechanism   why is it fatal - a class per change, plus the record a judge reads

So this submits a real answer for each contender through the real MCP path, stage by stage, and
collects the box's own 32 results. `ffff-proto5` declares no scripted reference strategy of its own
("No scripted reference strategy was written"), so without this there are no baselines at all.

THE CONTENDERS, and what each is for:

  all_undetermined   the floor. Says "undetermined" to everything. A three-valued box must not reward
                     this, and if it beats a real predictor the metric is wrong, not the predictor.
  random_base_rate   RANDOM PERFORMANCE, which is the comparison that makes the others mean anything.
                     A seeded coin weighted by the fatal share among MEASURABLE changes - information
                     the box sells for one credit via `base_rate`, so an agent could have it.
  stopgain_rule      the cheapest real rule: every stop-gain fatal, every missense undetermined. It
                     needs no experiment, and DECISIONS.md D-013 recorded an agent winning with it,
                     which is why the headline is missense-only.
  physics_verdict    our best skill, and the only one of ten above chance (D-068, D-079).
  vep_polyphen       the best off-the-shelf predictor, which beat ours on an honest target (D-079).

HOW A RANKING BECOMES AN ANSWER, and why this is not cheating. physics_verdict and PolyPhen produce a
severity, not a call. Turning one into a fatal/tolerated decision needs a threshold, and turning it
into a log fold change needs a scale. BOTH ARE FITTED ONLY ON MEASURABLE CHANGES - the ones the box
sells to any agent that asks - and never on held-out truth. The threshold is the measurable fatal
share per gene; the scale is a linear map from severity rank to the measurable log-fold-change
distribution. An agent with 60 credits could do the same, which is the point.

Stop-gains are answered by the stop-gain rule for every contender, because none of the severity
sources scores a truncation, and task 1's headline is missense-only anyway (D-023).

Task 3 is answered `unexplained` by every contender, and that is not laziness: no skill this project
built emits a mechanism class at all (D-065), so we have NO entrant for task 3. The box's mechanism
results are collected anyway, because what a box reports for an honest abstention is worth knowing.
"""
import argparse
import collections
import csv
import json
import os
import random
import re
import statistics as st
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# screen position = canonical position + OFFSET[gene]; BRCA1 verified 20/20 in D-085
OFFSET = {"BRCA1": 21, "HNRNPU": 19, "MED12": 0}
UNEXPLAINED = 6
TOLERATED, FATAL, UNDETERMINED = 0, 1, 2
CASE = re.compile(r"^([A-Za-z0-9]+)_([A-Z])(\d+)([A-Z*])$")


def sh(box, tool, args, url, cred, timeout=240):
    p = subprocess.run(["uv", "run", "broadbox", "call", tool, json.dumps(args)],
                       cwd=box, capture_output=True, text=True, timeout=timeout,
                       env={**os.environ, "BROADBOX_URL": url, "BROADBOX_CREDENTIAL": cred})
    try:
        return json.loads(p.stdout or "{}")
    except Exception:
        return {"ok": False, "raw": (p.stdout or p.stderr)[:400]}


def serve(box, logpath):
    # stdout goes to a FILE, not a pipe. BroadBox prints the run's scores when the run CLOSES, after
    # the last stage is handed in - an earlier version killed the process straight after submitting
    # and threw those scores away, which is why every contender reported none.
    lf = open(logpath, "w", encoding="utf-8")
    p = subprocess.Popen(["uv", "run", "broadbox", "serve"], cwd=box, stdout=lf,
                         stderr=subprocess.STDOUT, text=True, bufsize=1)
    url = cred = None
    t0 = time.time()
    while time.time() - t0 < 300 and (url is None or cred is None):
        time.sleep(2)
        try:
            txt = open(logpath, encoding="utf-8", errors="replace").read()
        except Exception:
            continue
        m = re.search(r"(http://127\.0\.0\.1:\d+/mcp)", txt)
        if m:
            url = m.group(1)
        m = re.search(r"(bbx_[A-Za-z0-9_\-]+)", txt)
        if m:
            cred = m.group(1)
    if not (url and cred):
        p.kill()
        raise SystemExit("could not read the served address and credential")
    return p, url, cred


def read_scores(logpath, wait=150):
    """Wait for the run to close and parse the result lines BroadBox prints."""
    t0 = time.time()
    while time.time() - t0 < wait:
        time.sleep(3)
        txt = open(logpath, encoding="utf-8", errors="replace").read()
        if re.search(r"mean_missense_mcc|Results|no scores", txt):
            break
    txt = open(logpath, encoding="utf-8", errors="replace").read()
    out = {}
    for m in re.finditer(r"^\s*([a-z_0-9]+)\s*[:=]\s*(-?\d+\.?\d*|not comparable|n/a)\s*$",
                         txt, re.M):
        out[m.group(1)] = m.group(2)
    for m in re.finditer(r"([a-z_0-9]{6,})\s+(-?\d\.\d{3})", txt):
        out.setdefault(m.group(1), m.group(2))
    return out, txt


def held_out(box):
    """The held-out case ids per gene, parsed into (ref, position, alt).

    They are NOT in public.json. The box's `held_out` block in sandbox.json points at
    `private:<GENE>_cases.json`, and BroadBox publishes those lists to the agent at run time as
    `held_out_<GENE>`. Those files hold only an id and an input - the TRUTH is in case_meta.json and
    is never read here. So this is the same list the agent is given, read from where it is stored.
    """
    d = json.load(open(os.path.join(box, "sandbox.json"), encoding="utf-8"))
    out = {}
    for key, spec in (d.get("held_out") or {}).items():
        gene = key[len("held_out_"):]
        ref = str(spec.get("cases") or "")
        if not ref.startswith("private:"):
            continue
        path = os.path.join(box, "private", ref.split(":", 1)[1])
        if not os.path.isfile(path):
            continue
        rows = []
        for c in json.load(open(path, encoding="utf-8")):
            cid = c.get("id") if isinstance(c, dict) else c
            got = (c.get("input") or {}) if isinstance(c, dict) else {}
            m = CASE.match(str(cid))
            rows.append({"id": cid, "gene": got.get("gene", gene),
                         "ref_aa": m.group(2) if m else None,
                         "position": int(got.get("position") or (m.group(3) if m else 0)),
                         "alt_aa": got.get("alt_aa") or (m.group(4) if m else None)})
        out[gene] = rows
    return out


def measurable(box):
    """Measurable changes with their values - labels the box sells, so legitimate for fitting."""
    cut = json.load(open(os.path.join(box, "private", "case_meta.json"),
                         encoding="utf-8"))["cut"]
    held = set()
    m = json.load(open(os.path.join(box, "private", "case_meta.json"), encoding="utf-8"))
    for c in m["cases"].values():
        held.add((c["gene"], int(c["position"]), c["alt_aa"]))
    rows = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(box, "private", "lfc.csv"), encoding="utf-8")):
        k = (r["gene"], int(r["position"]), r["alt_aa"])
        if k in held or r["alt_aa"] == "*":
            continue
        rows[r["gene"]].append(float(r["lfc"]))
    return cut, rows


def severities(box, cases, which):
    """physics_verdict or PolyPhen severity for each held-out missense change, or {}."""
    spec = __import__("importlib.util", fromlist=["util"])
    import importlib.util
    s = importlib.util.spec_from_file_location("sc", os.path.join(ROOT, "harness",
                                                                  "score_skills_on_val.py"))
    sc = importlib.util.module_from_spec(s)
    s.loader.exec_module(sc)
    todo = [c for rows in cases.values() for c in rows if c["alt_aa"] != "*" and c["ref_aa"]]
    if which == "physics_verdict":
        path = os.path.join(sc.SKILLS, sc.ADAPTERS["physics_verdict"])
        mod = sc.load(path)
        changes = [{"gene": c["gene"], "position": c["position"], "ref_aa": c["ref_aa"],
                    "alt_aa": c["alt_aa"]} for c in todo]
        for _label, fn in sc.as_call(mod):
            got = fn(changes)
            if isinstance(got, list) and len(got) == len(changes) and not all(
                    sc.is_error(r) for r in got):
                out = {}
                for c, r in zip(todo, got):
                    v = sc.number_of(r)
                    if v is not None:
                        out[c["id"]] = v
                if out:
                    return out
        return {}
    if which == "vep_polyphen":
        p = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_proto5.json")
        if not os.path.isfile(p):
            return {}
        cached = json.load(open(p, encoding="utf-8"))
        return {cid: v for cid, v in cached.items() if v is not None}
    return {}


def build(contender, cases, cut, meas, sev):
    """One contender's three answers. Thresholds and scales from MEASURABLE data only."""
    rng = random.Random(20261202)
    labels, values, classes = {}, {}, {}
    for gene, rows in cases.items():
        mvals = meas.get(gene) or []
        share = (sum(1 for v in mvals if v < cut) / len(mvals)) if mvals else 0.15
        mis = [c for c in rows if c["alt_aa"] != "*"]
        ranked = sorted((c for c in mis if c["id"] in sev), key=lambda c: -sev[c["id"]])
        k = max(0, round(share * len(ranked)))
        fatal_ids = {c["id"] for c in ranked[:k]}
        lo = min(mvals) if mvals else -2.0
        hi = max(mvals) if mvals else 0.5
        for c in rows:
            cid = c["id"]
            classes[cid] = UNEXPLAINED
            if c["alt_aa"] == "*":
                labels[cid] = FATAL                      # the stop-gain rule, for every contender
                values[cid] = round(lo, 4)
                continue
            if contender == "all_undetermined":
                labels[cid] = UNDETERMINED
                values[cid] = round(st.fmean(mvals) if mvals else -0.2, 4)
            elif contender == "random_base_rate":
                labels[cid] = FATAL if rng.random() < share else TOLERATED
                values[cid] = round(rng.uniform(lo, hi), 4)
            elif contender == "stopgain_rule":
                labels[cid] = UNDETERMINED
                values[cid] = round(st.fmean(mvals) if mvals else -0.2, 4)
            else:
                if cid not in sev:
                    labels[cid] = UNDETERMINED
                    values[cid] = round(st.fmean(mvals) if mvals else -0.2, 4)
                else:
                    labels[cid] = FATAL if cid in fatal_ids else TOLERATED
                    r = ranked.index(next(c2 for c2 in ranked if c2["id"] == cid))
                    frac = r / max(1, len(ranked) - 1)
                    values[cid] = round(lo + frac * (hi - lo), 4)
    return labels, values, classes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--box", default="ffff-proto5")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    box = os.path.join(ROOT, "starter", "sandboxes", a.box)
    cases = held_out(box)
    cut, meas = measurable(box)
    n = sum(len(v) for v in cases.values())
    print(f"{a.box}: {n} held-out changes over {len(cases)} proteins "
          f"({', '.join(f'{g} {len(v)}' for g, v in sorted(cases.items()))})")
    print(f"fatal cut {cut}; measurable fatal share per protein: "
          f"{ {g: round(sum(1 for x in v if x < cut)/len(v), 4) for g, v in sorted(meas.items()) if v and g in cases} }\n")
    sevs = {w: severities(box, cases, w) for w in ("physics_verdict", "vep_polyphen")}
    for w, s in sevs.items():
        print(f"  {w}: severity for {len(s)} of {n} held-out changes")
    order = ["all_undetermined", "random_base_rate", "stopgain_rule", "physics_verdict",
             "vep_polyphen"]
    if a.only:
        order = [c for c in order if c in a.only.split(",")]
    out = {}
    for contender in order:
        sev = sevs.get(contender, {})
        if contender in ("physics_verdict", "vep_polyphen") and not sev:
            print(f"\n{contender}: no severities available, skipped")
            continue
        labels, values, classes = build(contender, cases, cut, meas, sev)
        print(f"\n--- {contender} ---")
        logpath = os.path.join(ROOT, "harness", f"_serve_{contender}.log")
        proc, url, cred = serve(box, logpath)
        try:
            sh(box, "write_notebook", {"entry":
               f"Contender '{contender}', submitted by harness/compare_tasks.py. No model is involved. "
               f"Thresholds and scales were fitted on MEASURABLE changes only - never on held-out "
               f"truth - so this is an answer an agent with 60 credits could have produced. Task 3 is "
               f"answered `unexplained` throughout, because no skill this project built emits a "
               f"mechanism class."}, url, cred)
            stages = [
                {f"outcome_{g}": {c["id"]: labels[c["id"]] for c in rows}
                 for g, rows in cases.items()},
                {f"lfc_{g}": {c["id"]: values[c["id"]] for c in rows} for g, rows in cases.items()},
                {**{f"class_{g}": {c["id"]: classes[c["id"]] for c in rows}
                    for g, rows in cases.items()},
                 # The enum values are the box's own. `entries` is required and must hold at least
                 # the shape, so one honest entry is given saying no mechanism was inferred - rather
                 # than inventing a molecular event to satisfy a schema.
                 "mechanisms": {
                     "sources": [{"id": "E1", "cite": "no experiment was run by this contender",
                                  "read": "computed_by_me", "tier": "computed"}],
                     "entries": [{"change": "none inferred",
                                  "molecular_event": "no mechanism was inferred by this contender",
                                  "evidence_ids": ["E1"], "confidence": "low"}]},
                 "alternatives": "No mechanism was inferred: this contender has no mechanism model."},
            ]
            scores = {}
            for i, ans in enumerate(stages, 1):
                r = sh(box, "submit", {"answer": ans}, url, cred, timeout=420)
                ok = r.get("ok")
                print(f"  stage {i}: ok={ok}" + ("" if ok else f"  {json.dumps(r.get('problems'))[:220]}"))
                for k, v in (r.get("results") or r.get("scores") or {}).items():
                    scores[k] = v
            got, raw = read_scores(logpath)
            scores.update(got)
            out[contender] = scores
            print(f"  results read from the closed run: {len(scores)}")
            for k in ("mean_missense_mcc", "mean_stopgain_mcc", "spearman_BRCA1",
                      "spearman_HNRNPU", "spearman_MED12", "mechanism_consistency",
                      "mechanism_class_mix", "mechanism_reasoning"):
                if k in scores:
                    print(f"    {k:<24} {scores[k]}")
        finally:
            proc.kill()
    json.dump(out, open(os.path.join(ROOT, "harness", "compare_tasks_scores.json"), "w",
                        encoding="utf-8"), indent=1)
    print("\nwrote harness/compare_tasks_scores.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
