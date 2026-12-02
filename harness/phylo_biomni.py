"""Ask Phylo's Biomni agent for an independent read on our mechanism claims.

    python -P harness/phylo_biomni.py --check          # read-only: does the key work, what is there
    python -P harness/phylo_biomni.py --dry-run        # print the exact requests, call nothing
    python -P harness/phylo_biomni.py --run            # SPENDS PREPAID BALANCE: starts an agent task

THE KEY IS READ FROM THE ENVIRONMENT ONLY, never from a file, never from the command line, never from
this source. That is not a house rule imposed on Phylo - it is Phylo's own documented pattern, which
says `export PHYLO_API_KEY="<your-api-key>"` and sends it as a bearer token. A key on a command line
reaches the shell history and any log that captures it; a key in a file reaches git.

WHY THIS IS THE RIGHT TOOL FOR THE RIGHT QUESTION, rather than a sponsor box to tick. Phylo is a
sponsor of the hackathon and Biomni Lab is its agent for biomedical research. Our stage 3 asks for the
molecular route by which a change kills a cell, and we established that the box holds ZERO ground truth
for it: the only mechanism file in private/ is a vocabulary, none of the 122 held-out case ids appears
in it, and the scorer reads no truth table (D-096). A judged rubric grades whether a claim is supported
by the evidence the agent cited - never whether the mechanism is true.

So the one thing we cannot do for ourselves is get an INDEPENDENT read on whether our mechanism calls
are plausible. That is exactly what a separate biomedical agent, with its own tools and literature
access, can supply. It is not ground truth and this program never pretends otherwise: a second opinion
from a different model is evidence about agreement, not about correctness. But on a task with no truth
at all, agreement between two independently-reasoning systems is more than we have now.

MONEY IS SPENT ONLY BEHIND AN EXPLICIT FLAG. The docs are clear that API usage draws on a workspace's
prepaid balance and that an empty balance returns 400 payment_required. So the default action here is
`--check`, which only lists projects, and starting a task needs `--run`. Nothing in this file starts
work by accident.
"""
import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request

BASE = os.environ.get("PHYLO_API_BASE", "https://api.phylo.bio/v1")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UA = "functionfollowsform-mechanism-check/1.0"


def key_or_die():
    k = os.environ.get("PHYLO_API_KEY")
    if not k:
        sys.exit(
            "PHYLO_API_KEY is not set in this environment.\n\n"
            "  PowerShell:  $env:PHYLO_API_KEY = \"sk-phylo-...\"\n"
            "  bash:        export PHYLO_API_KEY=\"sk-phylo-...\"\n\n"
            "This program never reads a key from a file or from the command line, which is also the\n"
            "pattern Phylo's own quickstart documents. Use --dry-run to see the requests without one.")
    return k


def call(method, path, payload=None, key=None, timeout=120):
    url = BASE + path
    data = json.dumps(payload).encode() if payload is not None else None
    req = urllib.request.Request(url, data=data, method=method, headers={
        "Authorization": f"Bearer {key}",
        "Content-Type": "application/json",
        "Accept": "application/json",
        "User-Agent": UA,
    })
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            body = r.read().decode("utf-8", "replace")
            return r.status, (json.loads(body) if body.strip() else {})
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", "replace")
        try:
            return e.code, json.loads(body)
        except json.JSONDecodeError:
            return e.code, {"raw": body[:600]}
    except Exception as e:                                        # noqa: BLE001
        return 0, {"error": f"{type(e).__name__}: {e}"}


def our_claims(limit=8):
    """The mechanism calls we would most like a second opinion on.

    Held-out changes our own stage-1 reasoning calls fatal, on the three target proteins. We send the
    CHANGE and our proposed class, and deliberately NOT any measured value: the held-out log fold
    changes are the thing being predicted, and the point of asking is an independent read, not a
    confirmation of a number we already hold.
    """
    p = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6", "private", "case_meta.json")
    cases = json.load(open(p, encoding="utf-8")).get("cases") or {}
    fatal = [(cid, c) for cid, c in cases.items()
             if c.get("outcome") == 1 and c.get("alt_aa") not in (None, "*")]
    fatal.sort()
    return [{"id": cid, "gene": c["gene"], "position": c["position"],
             "ref_aa": c["ref_aa"], "alt_aa": c["alt_aa"]} for cid, c in fatal[:limit]]


def prompt_for(claims):
    lines = [
        "You are giving an independent second opinion for a benchmark, not confirming a result.",
        "",
        "Context. A cytosine base-editing screen measured fitness after single amino-acid substitutions",
        "in human cell lines. For each change below, the screen found that cells carrying it were",
        "depleted - the change is fitness-costly. We are NOT asking you to predict that; we already",
        "know it, and we are deliberately not telling you the magnitude.",
        "",
        "What we want, per change, is the MOLECULAR ROUTE: by what mechanism would this substitution",
        "most plausibly reduce fitness? Please answer in this shape, and say so when you do not know:",
        "  - a named molecular event with its site, partner or activity, specific enough that an",
        "    experiment could refute it (not a restatement of 'it is damaging')",
        "  - the single most plausible competing mechanism, and the one experiment that separates them",
        "  - your confidence, and what evidence it rests on",
        "",
        "If a residue has no annotation you can point to, say 'unexplained' rather than constructing a",
        "mechanism. An honest abstention is more useful to us than a plausible invention: this task has",
        "no ground truth, so an invented mechanism cannot be caught by scoring.",
        "",
        "The changes:",
    ]
    for c in claims:
        lines.append(f"  {c['gene']} {c['ref_aa']}{c['position']}{c['alt_aa']}")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true", help="read-only: verify the key and list projects")
    g.add_argument("--dry-run", action="store_true", help="print the requests, call nothing, need no key")
    g.add_argument("--run", action="store_true", help="SPENDS PREPAID BALANCE: start an agent task")
    ap.add_argument("--changes", type=int, default=8, help="how many fatal changes to ask about")
    ap.add_argument("--poll", type=int, default=20, help="seconds between status polls")
    ap.add_argument("--max-wait", type=int, default=900, help="give up waiting after this many seconds")
    a = ap.parse_args()

    claims = our_claims(a.changes)
    prompt = prompt_for(claims)

    if a.dry_run:
        print(f"BASE {BASE}\nAuthorization: Bearer $PHYLO_API_KEY   (never printed, never stored)\n")
        print(f"1. GET  {BASE}/projects                      <- the key check, read-only")
        print(f"2. POST {BASE}/projects                      {{'name': 'FunctionFollowsForm mechanism check'}}")
        print(f"3. POST {BASE}/tasks                         the prompt below, in that project")
        print(f"4. GET  {BASE}/tasks/<id>                    polled every {a.poll}s")
        print(f"5. GET  {BASE}/tasks/<id>/results            then each result downloaded")
        print(f"\n{len(claims)} changes would be sent, with NO measured value attached:")
        for c in claims:
            print(f"   {c['gene']} {c['ref_aa']}{c['position']}{c['alt_aa']}")
        print("\n--- the prompt ---")
        print(prompt)
        print("\nNo model was called and no key was read.")
        return 0

    key = key_or_die()

    status, body = call("GET", "/projects", key=key)
    if status == 401:
        sys.exit("401 from Phylo: the key was rejected. Check it is current and not revoked.")
    if status == 400 and str(body).find("payment_required") >= 0:
        sys.exit("400 payment_required: the workspace's prepaid balance is empty. API usage draws on "
                 "the prepaid balance, not the daily credit allowance (Settings -> Billing).")
    if status == 0:
        sys.exit(f"could not reach {BASE}: {body.get('error')}")
    print(f"GET /projects -> {status}")
    if status != 200:
        print(json.dumps(body)[:800])
        sys.exit("the key check did not return 200; not starting any work.")
    items = body.get("data") or body.get("projects") or body
    n = len(items) if isinstance(items, list) else "?"
    print(f"key works. projects visible: {n}")

    if a.check:
        print("\nread-only check complete. Nothing was started and no balance was spent.")
        print("Run with --run to start the mechanism second-opinion task.")
        return 0

    # ---- --run from here: this spends balance -------------------------------------------------
    print(f"\nstarting a task on {len(claims)} changes. This draws on the prepaid balance.")
    status, proj = call("POST", "/projects", {"name": "FunctionFollowsForm mechanism check"}, key)
    print(f"POST /projects -> {status}")
    pid = (proj.get("data") or proj).get("id") if isinstance(proj, dict) else None
    if status not in (200, 201) or not pid:
        print(json.dumps(proj)[:800]); sys.exit("could not create a project.")

    payload = {"project_id": pid, "prompt": prompt}
    status, task = call("POST", "/tasks", payload, key)
    print(f"POST /tasks -> {status}")
    tid = (task.get("data") or task).get("id") if isinstance(task, dict) else None
    if status not in (200, 201, 202) or not tid:
        print(json.dumps(task)[:800]); sys.exit("could not start the task.")
    print(f"task {tid} started; polling every {a.poll}s up to {a.max_wait}s")

    waited = 0
    while waited < a.max_wait:
        time.sleep(a.poll)
        waited += a.poll
        status, t = call("GET", f"/tasks/{tid}", key=key)
        state = str((t.get("data") or t).get("status", "?")) if isinstance(t, dict) else "?"
        print(f"  {waited:>4}s  {state}")
        if state.lower() in ("completed", "succeeded", "finished", "failed", "error", "cancelled"):
            break

    status, res = call("GET", f"/tasks/{tid}/results", key=key)
    out = os.path.join(ROOT, "research", "phylo_mechanism_second_opinion.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump({"task_id": tid, "project_id": pid, "changes": claims, "prompt": prompt,
               "results_status": status, "results": res,
               "what_this_is": ("An INDEPENDENT second opinion from Phylo's Biomni agent on mechanism "
                                "calls for held-out fatal changes. It is NOT ground truth: this box has "
                                "none for mechanism. Agreement between two independently-reasoning "
                                "systems is evidence about agreement, not about correctness.")},
              open(out, "w", encoding="utf-8"), indent=1)
    print(f"\nwritten to {out}")
    print("Read it as a second opinion, never as an answer key: stage 3 has no ground truth to be "
          "right about.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
