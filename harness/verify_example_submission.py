"""Check that the box's own example submission still answers exactly the graded set.

    python -P harness/verify_example_submission.py [box]

WHY. `instructions.md` tells the agent to follow `examples/submission.json`. That example was written
before seven report-schema fields were added, before `no_web` became variant 0, and before several
rounds of edits. If the graded set and the example ever drift apart, an agent that copies the example
faithfully loses marks for changes it was never shown - and nothing in `check` compares the two.

HOW THE FIELDS ARE ACTUALLY GOVERNED, which took four attempts to establish and is the reason this
script exists rather than a one-line assertion:
  1. Only ONE of the eleven fields carries a JSON Schema (`mechanisms`). Validating with `jsonschema`
     therefore checks 1 field in 11 and reports "0 failures", which is vacuous rather than reassuring.
  2. The other ten are governed by BroadBox's own vocabulary: `type`, `keys`, `min`, `max`.
  3. `keys` is not a list of ids. It is a reference - `["public:held_out_BRCA1"]` - and resolving it
     against `sandbox.json`'s `held_out` entry yields a four-key dict (`mode`, `kind`, `cases`,
     `same_case`), which made an earlier version of this script report "required=1, extra=36" for every
     field. Those nine "problems" were the resolver's, not the box's.
  4. The ids live where `cases` points: `private:<GENE>_cases.json`.
So the check that means something is the last one: the example's keys against those files.
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAGES = (("labels", "outcome"), ("values", "lfc"), ("mechanism", "class"))


def main():
    box = sys.argv[1] if len(sys.argv) > 1 else "ffff-proto6"
    bd = os.path.join(ROOT, "starter", "sandboxes", box)
    ex = json.load(open(os.path.join(bd, "examples", "submission.json"), encoding="utf-8"))
    sb = json.load(open(os.path.join(bd, "sandbox.json"), encoding="utf-8"))

    genes = []
    for name, spec in (sb.get("held_out") or {}).items():
        path = (spec or {}).get("cases", "")
        if isinstance(path, str) and path.startswith("private:"):
            genes.append((name.replace("held_out_", ""), path.split(":", 1)[1]))
    if not genes:
        print("no held-out case files found; nothing to compare")
        return 1

    miss_tot = extra_tot = 0
    for gene, fname in sorted(genes):
        cases = json.load(open(os.path.join(bd, "private", fname), encoding="utf-8"))
        ids = set(cases) if isinstance(cases, dict) else {
            c.get("id") if isinstance(c, dict) else c for c in cases}
        print(f"{gene}: {len(ids)} held-out cases in private/{fname}")
        for stage, pref in STAGES:
            got = set((ex.get(stage) or {}).get(f"{pref}_{gene}") or {})
            miss, extra = ids - got, got - ids
            miss_tot += len(miss)
            extra_tot += len(extra)
            mark = "" if not (miss or extra) else "   <-- MISMATCH"
            print(f"   {stage:<10} {pref}_{gene:<7} n={len(got):<4} "
                  f"missing={len(miss):<4} extra={len(extra)}{mark}")
            if miss:
                print(f"        missing e.g. {sorted(miss)[:3]}")
            if extra:
                print(f"        extra   e.g. {sorted(extra)[:3]}")
    print(f"\ntotal missing {miss_tot}, total extra {extra_tot}")
    return 1 if (miss_tot or extra_tot) else 0


if __name__ == "__main__":
    sys.exit(main())
