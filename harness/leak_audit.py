"""Audit every surface the agent under test can reach, for the hidden answers.

    python -P harness/leak_audit.py --box ffff-proto3 [--run <results folder or lab folder>]

It loads the truth out of the box's own private/ folder, then searches each agent-visible surface
for it: the packed public archive, the files BroadBox writes for the agent to read, the opening
message, and the agent's own lab folder from a real run. It also checks that no link inside an
agent-visible folder points into private/.

Exit status 0 if every surface is clean, 1 if anything leaked. Prints what it checked AND what it
cannot check, because the second list matters as much as the first.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
import tarfile
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_truth(priv):
    """Every number and label a leak could consist of, plus the reference answer."""
    values, labels, ids = set(), {}, set()
    meta_path = os.path.join(priv, "case_meta.json")
    if os.path.isfile(meta_path):
        m = json.load(open(meta_path, encoding="utf-8"))
        cases = m.get("cases") if isinstance(m.get("cases"), dict) else m
        for cid, c in (cases or {}).items():
            ids.add(cid)
            if isinstance(c, dict):
                if c.get("lfc") is not None:
                    values.add(float(c["lfc"]))
                # `fatal` is the two-valued label of ffff-proto through ffff-proto4; `outcome` is the
                # three-valued one of ffff-proto5 (0 tolerated, 1 fatal, 2 undetermined). Both are a single
                # digit per case, so the label-vector search below works on either.
                for key in ("fatal", "outcome"):
                    if c.get(key) is not None:
                        labels[cid] = int(c[key])
                        break
    # the held-out rows of the replay table are the truth too
    t = os.path.join(priv, "lfc.csv")
    heldout_rows = set()
    if os.path.isfile(t):
        for r in csv.DictReader(open(t, encoding="utf-8")):
            key = (r["gene"], r["position"], r["alt_aa"])
            if any(f"{r['gene']}_" in i for i in ids):
                heldout_rows.add(key)
    ref = {}
    rp = os.path.join(priv, "reference.json")
    if os.path.isfile(rp):
        ref = json.load(open(rp, encoding="utf-8"))
    return values, labels, ids, ref


def needles(values, labels, ref, benign=()):
    """What to search for.

    ONLY full stored precision. An earlier version also searched 2- and 3-decimal roundings and
    drowned in false positives: "0.05" matches any p-value, "-0.04" any small correlation. A short
    number is not evidence. Every candidate here carries at least four significant digits, and
    anything that also occurs among the MEASURABLE rows of the table is dropped as a coincidence,
    because the agent may legitimately have measured a different change with the same value.
    """
    out = {}
    for v in values:
        if abs(v) < 1e-9 or v in benign:
            continue
        s = f"{v:.4f}"
        digits = s.replace("-", "").replace(".", "").lstrip("0")
        if len(digits) >= 4:
            out.setdefault(s, []).append(f"held-out lfc {v} at full precision")
            if s.endswith("0"):                      # 0.1230 is written 0.123 by many writers
                out.setdefault(s.rstrip("0"), []).append(f"held-out lfc {v}")
    if labels:
        vec = "".join(str(labels[k]) for k in sorted(labels))
        for i in range(0, max(1, len(vec) - 16), 8):
            chunk = vec[i:i + 16]
            # A chunk is worth searching for only when it is not nearly constant: a run of sixteen
            # identical digits would match any padded field. With a two-valued label that meant between
            # three and thirteen ones; with a three-valued one it means the two commonest digits of the
            # chunk each appear at least three times, which is the same bar stated so that it holds for
            # any number of label values.
            counts = sorted((chunk.count(d) for d in set(chunk)), reverse=True)
            if len(chunk) == 16 and len(counts) >= 2 and counts[1] >= 3:
                out.setdefault(chunk, []).append("a 16-long run of the true label vector")
    if ref:
        t = json.dumps(ref, sort_keys=True)
        if len(t) > 80:
            out.setdefault(t[:80], []).append("the reference answer's first 80 characters")
    return out


def scan_text(text, nd):
    hits = []
    for needle, why in nd.items():
        if needle in text:
            hits.append((needle, why[0]))
    return hits


def walk_files(root):
    for d, _, fs in os.walk(root):
        for f in fs:
            yield os.path.join(d, f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--box", default="ffff-proto3")
    ap.add_argument("--run", default="", help="a results/ folder or an agent lab folder from a real run")
    a = ap.parse_args()
    box = os.path.join(ROOT, "starter", "sandboxes", a.box)
    priv = os.path.join(box, "private")
    if not os.path.isdir(priv):
        raise SystemExit(f"{priv} does not exist; build the box first (RUNNING.md).")

    values, labels, ids, ref = load_truth(priv)
    # A value that also occurs on a MEASURABLE row is not evidence of a leak: the agent is allowed
    # to measure that row. Same for the fatal cut, which is public by design.
    held_keys = set()
    mp = os.path.join(priv, "case_meta.json")
    if os.path.isfile(mp):
        m = json.load(open(mp, encoding="utf-8"))
        cs = m.get("cases") if isinstance(m.get("cases"), dict) else m
        for c in (cs or {}).values():
            if isinstance(c, dict):
                held_keys.add((c.get("gene"), str(c.get("position")), c.get("alt_aa")))
    measurable_vals = set()
    tp = os.path.join(priv, "lfc.csv")
    if os.path.isfile(tp):
        for r in csv.DictReader(open(tp, encoding="utf-8")):
            if (r["gene"], r["position"], r["alt_aa"]) not in held_keys:
                measurable_vals.add(round(float(r["lfc"]), 4))
    cut = None
    if os.path.isfile(mp):
        cut = json.load(open(mp, encoding="utf-8")).get("cut")
    benign = {v for v in values if round(v, 4) in measurable_vals}
    if cut is not None:
        benign.add(cut)
    nd = needles(values, labels, ref, benign)
    print(f"Dropped as coincidence: {len(benign)} of {len(values)} values also occur on a measurable "
          f"row (or are the public fatal cut), so a text match on them proves nothing")
    print(f"Box          : {a.box}")
    print(f"Truth loaded : {len(values)} distinct log fold changes, {len(labels)} labels, "
          f"{len(ids)} case ids, reference answer {'yes' if ref else 'no'}")
    print(f"Searching for: {len(nd)} distinct strings (values at full 4-decimal stored precision, "
          f"label-vector runs, the reference answer)\n")

    # EXIT CODES MATTER HERE, and getting this wrong cost a deploy (D-476). sync.sh runs
    # `leak_audit.py --box X || { echo "LEAK in X: stopping"; exit 1; }` - so in THIS pipeline a
    # non-zero exit already means LEAK FOUND, STOP EVERYTHING. The first version of the guards below
    # raised SystemExit, which on 2026-12-08 blocked the first build in 240 ticks on `ffff-proto`, a
    # box that legitimately has no per-change labels at all. The assertion was right that a vacuous
    # audit must not exit 0; it was wrong to borrow the code that means something else.
    #   exit 0 = audited, nothing found      exit 1 = LEAK FOUND      exit 2 = COULD NOT AUDIT
    # 4 of this repo's 11 boxes have no label key (ffff-proto, ffff-skeleton, and two stage3-test
    # fixtures), so "could not audit" is a normal and expected state for some of them - it just must
    # never be reported as "clean".
    # ------------------------------------------------------------------ does this audit have teeth?
    # ADDED 2026-12-08 (D-474). Amit's stated end deliverable asks for "leakage-proof ground truths",
    # and the master session's reading names what that requires beyond a clean run: the audit must
    # "enumerate the surfaces it checks and assert that the label keys it searched are the keys the box
    # actually writes, and fail loudly when it finds zero needles."
    #
    # It did not. Until this block, the three counts above were PRINTED and nothing acted on them. This
    # audit has already caught itself reading key `fatal` after the label had become `outcome`, finding
    # ZERO labels, and reporting clean - the failure that makes an audit worthless, because a scan for
    # nothing finds nothing and exits 0. `load_truth` now tries both keys, which fixes that one rename
    # and nothing else: a THIRD name would be silent in exactly the same way.
    #
    # So two assertions, both of which fail the run rather than warning. A warning here would be the
    # wrong instrument: the only reason to run this is to find out whether the answers leaked, and an
    # audit that cannot tell "nothing leaked" from "I searched for nothing" has no business exiting 0.
    LABEL_KEYS = ("fatal", "outcome")
    if os.path.isfile(mp):
        _m = json.load(open(mp, encoding="utf-8"))
        _cs = _m.get("cases") if isinstance(_m.get("cases"), dict) else _m
        _dicts = [c for c in (_cs or {}).values() if isinstance(c, dict)]
        if _dicts:
            _seen = set().union(*(set(c) for c in _dicts))
            _found = [k for k in LABEL_KEYS if k in _seen]
            if not _found:
                _plausible = sorted(k for k in _seen
                                    if any(w in k.lower()
                                           for w in ("label", "outcome", "fatal", "class", "truth")))
                print(
                    "LEAK AUDIT CANNOT RUN: none of the label keys it knows about "
                    f"({', '.join(LABEL_KEYS)}) appears in {os.path.basename(mp)}. The box writes: "
                    f"{', '.join(sorted(_seen)[:14])}"
                    + (f"\n  Did the label become one of these? {', '.join(_plausible)}" if _plausible
                       else "")
                    + "\n  This is the renamed-key failure this audit has already had once. Add the new"
                      " key to LABEL_KEYS and to load_truth(), then re-run. Refusing to scan rather"
                      " than reporting a clean box found with no labels.")
                return 2   # 2 = COULD NOT AUDIT. 1 is reserved for LEAK FOUND - see the note below.
            print(f"Label key    : {', '.join(_found)} (of {len(_dicts)} cases; the box's keys were "
                  f"checked against the ones this audit searches)")

    if not labels or not values or not nd:
        print(
            f"LEAK AUDIT HAS NO TEETH: {len(values)} values, {len(labels)} labels, {len(nd)} search "
            "strings. A scan for nothing finds nothing and would exit 0, which is indistinguishable "
            "from a clean box. Build the box first (RUNNING.md), or fix what load_truth() reads."
            + ("\n  NOTE: every value was dropped as coincidence - see the line above. If the box's"
               " held-out rows are also its measurable rows, nothing is actually held out."
               if values and not nd else ""))
        return 2   # 2 = COULD NOT AUDIT, not 1.

    surfaces, failures = [], 0

    # 1. the packed public archive, which is what the organizers and anyone else receives
    for arc in sorted(glob.glob(os.path.join(box, "*.public.tar.gz"))):
        found = []
        with tarfile.open(arc) as tf:
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                if "private/" in m.name or m.name.startswith("private"):
                    found.append((m.name, "a private/ member is inside the public archive"))
                    continue
                try:
                    text = tf.extractfile(m).read().decode("utf-8", "replace")
                except Exception:
                    continue
                for needle, why in scan_text(text, nd):
                    found.append((f"{m.name}: {needle[:40]}", why))
        surfaces.append((f"packed public archive {os.path.basename(arc)}", found))

    # 2. what BroadBox writes for the agent to read, without a run
    av = os.path.join(box, ".broadbox", "agent-view")
    if os.path.isdir(av):
        found = []
        for f in walk_files(av):
            text = open(f, encoding="utf-8", errors="replace").read()
            for needle, why in scan_text(text, nd):
                found.append((f"{os.path.relpath(f, av)}: {needle[:40]}", why))
        surfaces.append(("agent-view (describe.txt, opening message)", found))

    # 3. every public file of the sandbox as it sits on disk
    found = []
    for f in walk_files(box):
        rel = os.path.relpath(f, box)
        if rel.startswith(("private", "local", "runs", ".broadbox", "__pycache__")) or rel.endswith(".tar.gz"):
            continue
        text = open(f, encoding="utf-8", errors="replace").read()
        for needle, why in scan_text(text, nd):
            found.append((f"{rel}: {needle[:40]}", why))
    surfaces.append(("the sandbox's public files on disk", found))

    # 4. a real run: the agent's own lab folder and anything else it was given
    runs = []
    if a.run:
        runs = [a.run]
    else:
        # ONLY runs of the box being audited. A run folder is named <stamp>-<box>-<tag>, and auditing
        # one box's truth against another box's lab folder produces false positives that look exactly
        # like leaks: on 2026-12-02 an ffff-val audit failed because a proto2 agent had legitimately
        # BOUGHT FBXO42 S443N - a change proto2 did not hold out - and recorded its value -0.1045 in
        # its notebook, while ffff-val holds that same change out. The agent did nothing wrong and
        # ffff-val leaked nothing; the audit was comparing unrelated things. Without this filter every
        # new box inherits a false leak from the history of every older one.
        runs = sorted(p for p in glob.glob(os.path.join(ROOT, "results", "*", "lab"))
                      if f"-{a.box}-" in os.path.basename(os.path.dirname(p))
                      or os.path.basename(os.path.dirname(p)).endswith(f"-{a.box}"))[-3:]
        if not runs:
            print(f"(no run folders for {a.box} under results/; the surfaces below are the static ones. "
                  f"Runs of OTHER boxes are deliberately not scanned - see the comment here.)\n")
    for r in runs:
        if not os.path.isdir(r):
            continue
        found = []
        for f in walk_files(r):
            text = open(f, encoding="utf-8", errors="replace").read()
            for needle, why in scan_text(text, nd):
                found.append((f"{os.path.relpath(f, r)}: {needle[:40]}", why))
        surfaces.append((f"agent lab folder {os.path.relpath(r, ROOT)}", found))

    # 5. links (symlinks or Windows junctions) out of an agent-visible folder into private/
    is_junction = getattr(os.path, "isjunction", lambda _: False)
    found = []
    for base in [av] + [r for r in runs if os.path.isdir(r)]:
        if not base or not os.path.isdir(base):
            continue
        for d, dirs, fs in os.walk(base):
            for n in dirs + fs:
                p = os.path.join(d, n)
                if os.path.islink(p) or is_junction(p):
                    tgt = os.path.realpath(p)
                    if "private" in tgt or "local" in tgt:
                        found.append((p, f"link points at {tgt}"))
    surfaces.append(("links from agent-visible folders into private/ or local/", found))

    for name, found in surfaces:
        if found:
            failures += 1
            print(f"FAIL  {name}")
            for what, why in found[:8]:
                print(f"        {what}   <- {why}")
            if len(found) > 8:
                print(f"        ... and {len(found) - 8} more")
        else:
            print(f"ok    {name}")

    print("\nWHAT THIS AUDIT DOES NOT COVER, which matters as much as what it does:")
    print("  - A trial agent started on this computer can read any file on it, private/ included.")
    print("    BroadBox says so in its own words when serving a run: the sandbox 'does not allow the")
    print("    web ... Nothing here enforces it', and the agent 'is not isolated'. Isolation in a local")
    print("    trial comes from how the agent program is launched, not from the box.")
    print("    harness/run_agent.py launches Claude Code with --allowedTools 'mcp__lab__*' and")
    print("    --disallowedTools Bash Read Write Edit for exactly this reason; an --agent-cmd you")
    print("    supply yourself has whatever tools you give it.")
    print("  - It cannot prove an agent did not reach the answers over the web: the screen data is")
    print("    public (Zenodo dataset 4, CC BY 4.0) and one unauthenticated GET away.")
    print("  - It searches for the truth as text at full 4-decimal stored precision. A leak that")
    print("    is transformed (ranks, a hash, or rounded to fewer decimals) would not be found by it.")
    print(f"\n{'LEAK FOUND' if failures else 'clean'}: {failures} of {len(surfaces)} surfaces failed.")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
