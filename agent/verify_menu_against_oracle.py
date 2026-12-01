"""Ask the ffff-proto2 oracle itself whether the menu is right.

`build_menu.py` already checks the menu against the four totals the box publishes about its replay
table. Totals agreeing is weak evidence that the *members* agree: two different sets can have the
same size. This script tests membership directly, against the live oracle, in both directions:

  in-menu    a change the menu claims is measurable must come back with a measurement
  off-menu   a change the menu does not list must come back refused as never measured
  held out   a change the box holds out must come back refused as held out

Off-menu and held-out calls cost no budget (the box says so and this script reports what it saw),
so only the in-menu sample spends anything. Run it against a throwaway run, never a scored one.

  cd starter/sandboxes/ffff-proto2
  uv run broadbox serve --for-helper --runs-dir /tmp/probe-runs     # note Address and Credential
  BROADBOX_URL=... BROADBOX_CREDENTIAL=... python -I agent/verify_menu_against_oracle.py \
      agent/out/menu.json <opening-message.txt> [n_per_direction]
"""
import json
import random
import re
import subprocess
import sys

STARTER = ("/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/"
           "808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffmain/starter")
ALT_LETTERS = list("*CDEFHIKLMNQRSTWY")
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)


def tool(name, args):
    p = subprocess.run(["uv", "run", "broadbox", "call", name, json.dumps(args)],
                       cwd=STARTER, capture_output=True, text=True)
    return p.returncode == 0, (p.stdout + p.stderr).strip()


def call(gene, position, alt_aa):
    """One run_experiment call, reduced to the box's own verdict on membership.

    Reading the verdict rather than the exit status is what makes this test mean anything. The box
    refuses an experiment before the notebook has an entry, and again when `rationale` is missing,
    and both refusals look exactly like a refusal for an unmeasured change unless the reason is
    read. An earlier version of this script scored ten `notebook_required` refusals as agreement.
    """
    ok, text = tool("run_experiment", {"gene": gene, "position": position, "alt_aa": alt_aa,
                                       "rationale": "Membership check of a derived menu against "
                                                    "the oracle; no answer is submitted."})
    if ok:
        return "measured"
    if '"code":"held_out"' in text:
        return "held_out"
    if "was never measured" in text:
        return "never_measured"
    if "rule\":\"one of" in text and "request.position" in text:
        return "position_not_in_gene"
    return m.group(1) if (m := re.search(r'"code":"([^"]+)"', text)) else "unreadable"


def held_out_ids(path):
    text = open(path, encoding="utf-8").read()
    skeleton = json.loads(SKELETON.search(text).group(1))
    out = set()
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        for cid in cases:
            m = re.match(r"^[A-Z0-9]+_[A-Z](\d+)([A-Z*])$", cid)
            out.add((gene, int(m.group(1)), m.group(2)))
    return out


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    held = held_out_ids(sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    rng = random.Random(7)

    in_menu = [(g, p, a) for g, gg in menu["genes"].items()
               for p, r in gg["residues"].items() for a in r["alt_aa"]]
    in_menu = [(g, int(p), a) for g, p, a in in_menu]
    on = sorted(set(in_menu))
    on_set = set(on)
    askable = [c for c in on if c not in held]

    # Off-menu candidates: a real gene and a real residue number of that gene, but an amino-acid
    # letter the menu does not list there. Those are the requests an agent actually guesses wrong.
    off = []
    while len(off) < n * 3:
        gene = rng.choice(list(menu["genes"]))
        residues = menu["genes"][gene]["residues"]
        pos = int(rng.choice(list(residues)))
        alt = rng.choice(ALT_LETTERS)
        if (gene, pos, alt) not in on_set:
            off.append((gene, pos, alt))
    off = off[:n]

    # The box refuses every experiment until the notebook has an entry. Clear that gate first, or
    # every call below comes back refused for a reason that has nothing to do with the menu.
    ok, text = tool("write_notebook", {"entry": "Membership check of the derived menu against the "
                                                "oracle. No answer is submitted from this run."})
    print(f"notebook entry written: {ok}\n")

    # What the box must say for the menu to be right. Anything else, including a refusal for some
    # other reason, counts as a disagreement rather than as agreement.
    rows, wrong = [], 0
    for label, sample, expect in (
            ("in-menu", rng.sample(askable, n), {"measured"}),
            ("off-menu", off, {"never_measured", "position_not_in_gene"}),
            ("held-out", rng.sample(sorted(held), min(n, len(held))), {"held_out"})):
        for gene, pos, alt in sample:
            code = call(gene, pos, alt)
            agrees = code in expect
            wrong += not agrees
            rows.append((label, f"{gene} {pos}{alt}", code,
                         "ok" if agrees else f"DISAGREES (wanted {'/'.join(sorted(expect))})"))

    width = max(len(r[1]) for r in rows)
    codes = max(len(r[2]) for r in rows)
    for label, change, code, verdict in rows:
        print(f"{label:9s} {change:{width}s} -> {code:{codes}s} {verdict}")
    print(f"\n{len(rows)} membership calls, {len(rows) - wrong} agree with the menu, "
          f"{wrong} disagree.")
    # Whether a refusal was free: the box reports the budget, so read it back.
    p = subprocess.run(["uv", "run", "broadbox", "call", "status", "{}"],
                       cwd=STARTER, capture_output=True, text=True)
    print(f"budget after the run: {p.stdout.strip()[:300]}")
    sys.exit(1 if wrong else 0)


if __name__ == "__main__":
    main()
