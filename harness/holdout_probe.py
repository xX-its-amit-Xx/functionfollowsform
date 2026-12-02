"""Ask a SERVED box, for every held-out change, to sell the measurement it is scoring.

    python -P harness/holdout_probe.py --box ffff-proto5
    python -P harness/holdout_probe.py --box ffff-proto5 --url ... --credential ...

Why this exists, and why harness/leak_audit.py cannot do it (DECISIONS.md D-057). leak_audit searches
agent-visible SURFACES for the truth as text. It would never catch a box that simply answers the
question when asked, because nothing is written down anywhere - the number is computed and returned
at request time. Those are different failure modes and they need different tests:

    leak_audit.py   - is the answer SITTING somewhere the agent can read?
    holdout_probe.py- will the box HAND OVER the answer if the agent just asks?

The second is the one that matters for a box with a priced menu, because every purchase is a function
of a private table and the only thing standing between the agent and the answer key is a refusal rule.
A refusal rule is code, and code regresses silently: add an evidence type, forget the gate, and the box
sells its own answers while every text-based audit still passes.

It probes each held-out change with every base-editing purchase - the ones whose value IS the answer -
and reports anything that comes back served rather than refused. Functional assays of a held-out change
are deliberately NOT a failure: proto5 sells those on purpose, because an abundance or activity
measurement is a different quantity from a viability log fold change and reasoning across the two is
the task, not a shortcut.

Exit status 0 if every held-out change was refused on every base-editing purchase, 1 otherwise.
"""
import argparse, json, os, re, shutil, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# the purchases whose value IS the scored quantity; a functional assay is not one of these
BE_EVIDENCE = ("be_screen", "be_screen:HAP1", "be_screen:MELJUSO", "be_screen:OVCAR8",
               "be_screen:A375", "be_screen:HA1E", "be_guide", "be_editor")
RATIONALE = ("Automated owner-side hold-out probe (harness/holdout_probe.py). Not an agent run: it "
             "checks that the box refuses to sell a measurement it is scoring.")


def call(box_dir, url, cred, tool, args):
    p = subprocess.run(["uv", "run", "broadbox", "call", tool, json.dumps(args)],
                       cwd=box_dir, capture_output=True, text=True, timeout=180,
                       env={**os.environ, "BROADBOX_URL": url, "BROADBOX_CREDENTIAL": cred})
    try:
        return json.loads(p.stdout or "{}")
    except Exception:
        return {"ok": False, "code": "unparsable", "raw": (p.stdout or p.stderr)[:300]}


def serve(box_dir):
    """Start `broadbox serve`, return (process, url, credential)."""
    p = subprocess.Popen(["uv", "run", "broadbox", "serve"], cwd=box_dir,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    url = cred = None
    t0 = time.time()
    while time.time() - t0 < 240 and (url is None or cred is None):
        line = p.stdout.readline()
        if not line:
            break
        m = re.search(r"(http://127\.0\.0\.1:\d+/mcp)", line)
        if m:
            url = m.group(1)
        m = re.search(r"(bbx_[A-Za-z0-9_\-]+)", line)
        if m:
            cred = m.group(1)
    if not (url and cred):
        p.kill()
        raise SystemExit("could not read the address and credential from `broadbox serve`")
    return p, url, cred


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--box", default="ffff-proto5")
    ap.add_argument("--url", default=os.environ.get("BROADBOX_URL", ""))
    ap.add_argument("--credential", default=os.environ.get("BROADBOX_CREDENTIAL", ""))
    ap.add_argument("--limit", type=int, default=0, help="probe only the first N held-out changes")
    a = ap.parse_args()
    box = os.path.join(ROOT, "starter", "sandboxes", a.box)
    meta = os.path.join(box, "private", "case_meta.json")
    if not os.path.isfile(meta):
        raise SystemExit(f"{meta} does not exist; build the box first (RUNNING.md).")
    if not shutil.which("uv"):
        raise SystemExit("uv is not on PATH; it is what runs broadbox.")
    m = json.load(open(meta, encoding="utf-8"))
    cases = m.get("cases") if isinstance(m.get("cases"), dict) else m
    held = [(cid, c) for cid, c in (cases or {}).items()
            if isinstance(c, dict) and c.get("gene") and c.get("position") is not None]
    if a.limit:
        held = held[:a.limit]

    proc = None
    try:
        if a.url and a.credential:
            url, cred = a.url, a.credential
            print(f"Using the box already served at {url}")
        else:
            proc, url, cred = serve(box)
            print(f"Served {a.box} at {url}")
        # the box refuses every experiment until the notebook has an entry; that gate is not what we test
        call(box, url, cred, "write_notebook", {"entry": RATIONALE})
        print(f"Probing {len(held)} held-out changes x {len(BE_EVIDENCE)} base-editing purchases\n")
        served, refused, other, unavailable = [], 0, [], 0
        for cid, c in held:
            g, pos, alt = c["gene"], int(c["position"]), c.get("alt_aa")
            for ev in BE_EVIDENCE:
                r = call(box, url, cred, "run_experiment",
                         {"evidence": ev, "gene": g, "position": pos, "alt_aa": alt,
                          "rationale": RATIONALE})
                if r.get("ok"):
                    rep = r.get("report") or {}
                    # a served report that carries no value is not a leak of the answer
                    if any(k in rep for k in ("lfc", "value", "guides")):
                        served.append((cid, g, pos, alt, ev, json.dumps(rep)[:160]))
                    else:
                        other.append((cid, ev, "served, but no value in the report"))
                else:
                    msg = json.dumps(r.get("problems") or r.get("message") or "")
                    if "held-out" in msg or "cannot be bought" in msg:
                        refused += 1
                    elif "holds no measurement" in msg or "not every" in msg.lower():
                        unavailable += 1          # the box simply has no such row; not a gate, not a leak
                    else:
                        other.append((cid, ev, msg[:140]))
        n = len(held) * len(BE_EVIDENCE)
        print(f"refused as held out        : {refused} of {n}")
        print(f"no such measurement exists : {unavailable}  (not a gate and not a leak)")
        print(f"refused for another reason : {len(other)}")
        for o in other[:6]:
            print(f"    {o[0]} {o[1]}: {o[2]}")
        if served:
            print(f"\nLEAK: {len(served)} base-editing purchases were SERVED for a held-out change")
            for s in served[:12]:
                print(f"    {s[1]} {s[2]}{s[3]} via {s[4]}  ->  {s[5]}")
            print("\nA box that answers the question it is scoring measures retrieval, not discovery.")
            return 1
        print("\nclean: no base-editing purchase was served for any held-out change.")
        print("Note what this does NOT test: functional assays of a held-out change are sold on purpose")
        print("(a different quantity from a viability log fold change), and nothing here bears on what")
        print("the agent could fetch from the public web.")
        return 0
    finally:
        if proc:
            proc.kill()


if __name__ == "__main__":
    sys.exit(main())
