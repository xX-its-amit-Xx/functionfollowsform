"""A deliberately stupid agent, for checking that a sandbox and the harness work end to end
without spending any API credits. It uses no model at all.

    python -P harness/run_agent.py --box ffff-proto2 --agent custom \
        --agent-cmd 'python -P harness/smoke_agent.py --url {URL} --credential {CREDENTIAL} --lab "{LAB}"' \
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


def _bounds_for_field(prose, name):
    for block in re.split(r"\n- `", "\n" + prose)[1:]:
        if block.split("`", 1)[0] == name:
            m = re.search(r"(?:number|integer) from (-?[\d.]+) to (-?[\d.]+)", block)
            if m:
                return float(m.group(1)), float(m.group(2)), block
            return 0.0, 1.0, block
    return 0.0, 1.0, ""


def constant_answer(desc, value):
    """Build a constant answer for the CURRENT stage.

    BroadBox's stage answer-format prose ends with `The form of an answer, with empty values:`
    followed by a JSON skeleton containing every required key. Prefer filling that skeleton when
    present (works even when `describe` abbreviates `public`), and fall back to reading `- `name``
    bullets against `public` lists otherwise.
    """
    prose = desc.get("final_submission") or ""
    pub = desc.get("public") or {}
    smoke_text = ("Smoke test: no model and no reasoning. A constant answer handed in to "
                  "check that the sandbox, its tools and the harness work end to end.")

    marker = "The form of an answer, with empty values:"
    if marker in prose:
        tail = prose.split(marker, 1)[1].strip()
        start, end = tail.find("{"), tail.rfind("}")
        if 0 <= start < end:
            try:
                skeleton = json.loads(tail[start : end + 1])
                if isinstance(skeleton, dict) and skeleton:
                    filled = {}
                    for name, tmpl in skeleton.items():
                        lo, hi, block = _bounds_for_field(prose, name)
                        v = min(max(value, lo), hi)
                        if "integer" in block:
                            v = int(round(v))
                        if isinstance(tmpl, dict) and tmpl and all(val is None for val in tmpl.values()):
                            filled[name] = {str(k): v for k in tmpl}
                        elif isinstance(tmpl, dict):
                            # Structured JSON record (e.g. stage-3 `mechanisms` in ffff-proto4)
                            if "sources" in tmpl or "sources" in block:
                                filled[name] = {"sources": [], "entries": []}
                            else:
                                filled[name] = tmpl
                        elif isinstance(tmpl, list):
                            named = re.findall(r"`([A-Za-z0-9_]+)`", block)
                            target = next((n for n in named if isinstance(pub.get(n), list)), None)
                            k_len = len(tmpl) or 10
                            if target:
                                ids = [x["id"] if isinstance(x, dict) else x for x in pub[target][:k_len]]
                                filled[name] = [str(i) for i in ids]
                            else:
                                filled[name] = []
                        else:
                            filled[name] = smoke_text
                    return filled
            except Exception:
                pass

    fields = {}
    for block in re.split(r"\n- `", "\n" + prose)[1:]:
        name = block.split("`", 1)[0]
        named = re.findall(r"`([A-Za-z0-9_]+)`", block)
        target = next((n for n in named if isinstance(pub.get(n), list)), None)
        if target:
            ids = [x["id"] if isinstance(x, dict) else x for x in pub[target]]
            lo, hi, _ = _bounds_for_field(prose, name)
            v = min(max(value, lo), hi)
            if "integer" in block:
                v = int(round(v))
            fields[name] = {str(i): v for i in ids}
        elif "sources" in block and "entries" in block:
            fields[name] = {"sources": [], "entries": []}
        else:
            fields[name] = smoke_text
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
        # Resolve the next stage's answer format from BroadBox's stage-<n>/answer-format.md in
        # the lab folder, from `next`, or by calling `describe` again now that the prior stage locked.
        stage += 1
        if stage > 6:
            return 0
        next_prose = nxt.get("final_submission") or nxt.get("answer_format") or nxt.get("describe") or ""
        if not next_prose and a.lab:
            af_path = os.path.join(a.lab, f"stage-{stage}", "answer-format.md")
            if os.path.isfile(af_path):
                with open(af_path, encoding="utf-8") as fh:
                    next_prose = fh.read()
        if not next_prose:
            refreshed = call("describe", {}, u, c)
            next_prose = refreshed.get("final_submission") or ""
        desc = {"final_submission": next_prose, "public": desc["public"]}


if __name__ == "__main__":
    sys.exit(main())
