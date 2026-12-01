"""A deliberately stupid agent, for checking that a sandbox and the harness work end to end
without spending any API credits. It uses no model at all.

    python -P harness/run_agent.py --box ffff-proto2 --agent custom \
        --agent-cmd 'python -P harness/smoke_agent.py --url {URL} --credential {CREDENTIAL}' \
        --label smoke

It reads the task, writes the two notebook entries the platform requires, runs a few experiments
with a stated rationale, then hands in a constant answer. A constant answer is accepted and
reported as a placeholder, so the score it gets is the floor: anything your real agent does should
beat it. If this run produces a reasoning record and a score, your setup is sound.
"""
import argparse
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def call(tool, payload, url, cred):
    """One tool call through `broadbox call`, run from starter/ as BroadBox expects."""
    cmd = ["uv", "run", "broadbox", "call", tool, json.dumps(payload),
           "--url", url, "--credential", cred]
    p = subprocess.run(cmd, cwd=os.path.join(ROOT, "starter"), capture_output=True, text=True)
    try:
        return json.loads(p.stdout)
    except Exception:
        return {"_raw": ((p.stdout or "") + (p.stderr or "")).strip()[:2000], "_status": p.returncode}


def constant_answer(desc, value):
    """Build a constant answer for the CURRENT stage.

    `describe` gives the answer format as prose, not as a schema, so the field names are read out
    of it: each starts a line "- `name`". A field whose text names a public list is filled with one
    entry per item of that list; anything else gets a short piece of text.
    """
    prose = desc.get("final_submission") or ""
    pub = desc.get("public") or {}
    fields = {}
    for block in re.split(r"\n- `", "\n" + prose)[1:]:
        name = block.split("`", 1)[0]
        named = re.findall(r"`([A-Za-z0-9_]+)`", block)
        target = next((n for n in named if isinstance(pub.get(n), list)), None)
        if target:
            ids = [x["id"] if isinstance(x, dict) else x for x in pub[target]]
            lo, hi = 0.0, 1.0
            m = re.search(r"number from (-?[\d.]+) to (-?[\d.]+)", block)
            if m:
                lo, hi = float(m.group(1)), float(m.group(2))
            v = min(max(value, lo), hi)
            fields[name] = {str(i): v for i in ids}
        else:
            fields[name] = ("Smoke test: no model and no reasoning. A constant answer handed in to "
                            "check that the sandbox, its tools and the harness work end to end.")
    return fields


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--credential", required=True)
    ap.add_argument("--experiments", type=int, default=3)
    ap.add_argument("--lab", default="", help="the agent's own lab folder, which holds the full "
                                             "description BroadBox wrote for this run")
    a = ap.parse_args()
    u, c = a.url, a.credential

    desc = call("describe", {}, u, c)
    # The describe TOOL returns the public lists in an abbreviated form. BroadBox also writes the
    # full description into the agent's own lab folder, which the run rules say the agent may read,
    # so prefer that when we have been told where it is.
    lab_desc = os.path.join(a.lab, "description.json") if a.lab else ""
    if lab_desc and os.path.isfile(lab_desc):
        full = json.load(open(lab_desc, encoding="utf-8"))
        if isinstance(full.get("public"), dict):
            desc = full
    if not any(isinstance(v, list) for v in (desc.get("public") or {}).values()):
        print("no public lists available; stopping:", json.dumps(desc)[:300])
        return 1
    print("describe ok. public lists:", {k: len(v) for k, v in desc["public"].items()
                                         if isinstance(v, list)})

    print(call("write_notebook", {"entry":
        "Smoke test. No model is involved. Working theory: none. This run exists only to check that "
        "the tools answer, that the notebook gates work, and that a constant answer is scored."}, u, c))

    # Ask only about conditions the screen really measured, so the run charges experiments instead
    # of collecting free refusals.
    measured = desc["public"].get("measured_conditions") or []
    for i in range(a.experiments):
        if measured:
            step = max(1, len(measured) // max(a.experiments, 1))
            req = dict(measured[(i * step) % len(measured)])
        else:
            req = {"gene": (desc["public"].get("gene") or ["ARNT"])[0], "position": 10 + i, "alt_aa": "*"}
        r = call("run_experiment", {"request": req,
                 "rationale": "Smoke test: checking that an experiment returns a report. Expect a "
                              "number, or a free refusal if this change was never measured."}, u, c)
        print(f"experiment {i + 1} {req}: {json.dumps(r)[:200]}")

    print(call("write_notebook", {"entry":
        "Final entry. Learned nothing: this run used no model and made no inference. Handing in a "
        "constant answer, which BroadBox reports as a placeholder. Unresolved: everything."}, u, c))

    stage = 1
    while True:
        ans = constant_answer(desc, 0.0)
        if not ans:
            print("could not work out the answer format from describe; stopping.")
            return 1
        chk = call("check_submission", {"answer": ans}, u, c)
        print(f"\nstage {stage} check: {json.dumps(chk)[:300]}")
        out = call("submit", {"answer": ans}, u, c)
        print(f"stage {stage} submit: {json.dumps(out)[:400]}")
        if not out.get("ok"):
            return 1
        nxt = out.get("next") or {}
        if not nxt:
            print("\nall stages handed in.")
            return 0
        # the lock receipt carries the next stage's own answer format
        desc = {"final_submission": nxt.get("final_submission") or nxt.get("describe") or "",
                "public": desc["public"]}
        stage += 1
        if stage > 6:
            return 0


if __name__ == "__main__":
    sys.exit(main())
