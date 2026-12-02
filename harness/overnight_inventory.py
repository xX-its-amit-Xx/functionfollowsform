"""Inventory the organizers' overnight runs: who bought what, for how much, and who never started.

    python -P harness/overnight_inventory.py C:/Temp/ffff-overnight

The folder is untrusted downloaded data, so it lives in its own directory, this script lives elsewhere,
and the path arrives as an argument. Run it with -P so the data directory is never on sys.path.

WHAT THIS IS FOR. Amit asked for a branching-tree animation of agents exploring the search space, with
budgets, compared against our own agent. Before any figure, the question is what the 32 runs actually
contain: a tree drawn over runs that never bought anything would be a picture of nothing. This prints the
per-run shape and the per-family roll-up, and it separates runs that WORKED from runs a safety filter
stopped, because the organizers' own README warns that "a run that a model's safety filter stopped may
have little or nothing in either file" and an empty run is not a cautious agent.

The run folders are named by the organizers as "Variant <web|no_web> - <model>, <effort> (<harness>)",
so family, effort and web access are parsed from the folder name and not guessed at.
"""
import json
import os
import re
import sys
from collections import Counter, OrderedDict

FAMILY = (
    ("Claude", "Anthropic"), ("GPT-6", "OpenAI"), ("GPT-", "OpenAI"), ("gpt-oss", "OpenAI (open weights)"),
    ("Gemini", "Google"), ("DeepSeek", "DeepSeek"), ("GLM", "Zhipu"),
)


def parse_name(folder):
    """Variant, model, effort and harness out of the organizers' own folder name."""
    m = re.match(r"Variant (\S+) - (.+?)(?:, (low|maximum) effort)? \(([^)]+)\)(.*)$", folder)
    if not m:
        return {"variant": "?", "model": folder, "effort": "?", "harness": "?", "note": ""}
    variant, model, effort, harness, note = m.groups()
    fam = next((f for key, f in FAMILY if key.lower() in model.lower()), "other")
    return {"variant": variant, "model": model.strip(), "effort": effort or "default",
            "harness": harness, "family": fam, "note": (note or "").strip(" ,")}


def load(root):
    runs = []
    for folder in sorted(os.listdir(root)):
        path = os.path.join(root, folder)
        exp = os.path.join(path, "experiments.jsonl")
        if not os.path.isdir(path) or not os.path.isfile(exp):
            continue
        rows = []
        for line in open(exp, encoding="utf-8"):
            line = line.strip()
            if line:
                try:
                    rows.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
        nb = os.path.join(path, "notebook.md")
        meta = parse_name(folder)
        meta.update({
            "folder": folder,
            "source_file": os.path.join(folder, "experiments.jsonl"),
            "purchases": len(rows),
            "credits": sum(int(r.get("cost") or 0) for r in rows),
            "notebook_bytes": os.path.getsize(nb) if os.path.isfile(nb) else 0,
            "rows": rows,
        })
        runs.append(meta)
    return runs


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    root = sys.argv[1]
    runs = load(root)
    if not runs:
        raise SystemExit(f"no run folders with experiments.jsonl under {root}")

    worked = [r for r in runs if r["purchases"] > 0]
    empty = [r for r in runs if r["purchases"] == 0]
    print(f"{len(runs)} runs: {len(worked)} bought at least one experiment, {len(empty)} bought nothing\n")

    hdr = f"{'model':<28} {'eff':<8} {'web':<7} {'buys':>5} {'cred':>5} {'notebook':>9}  harness"
    print(hdr)
    print("-" * (len(hdr) + 8))
    for r in sorted(runs, key=lambda x: (-x["credits"], x["model"])):
        print(f"{r['model'][:28]:<28} {r['effort'][:8]:<8} {r['variant']:<7} {r['purchases']:>5} "
              f"{r['credits']:>5} {r['notebook_bytes']:>8}B  {r['harness']}")
    print("-" * (len(hdr) + 8))

    print("\nBY FAMILY - the best run of each, by credits spent (NOT by score: scores are in the team's")
    print("Google Doc, not in this folder, so nothing here ranks quality):")
    byfam = {}
    for r in runs:
        byfam.setdefault(r.get("family", "other"), []).append(r)
    for fam, rs in sorted(byfam.items(), key=lambda kv: -max(x["credits"] for x in kv[1])):
        best = max(rs, key=lambda x: x["credits"])
        tot = sum(x["purchases"] for x in rs)
        print(f"  {fam:<22} {len(rs):>2} runs, {tot:>3} purchases total; busiest: "
              f"{best['model']} {best['effort']}/{best['variant']} at {best['credits']} credits")

    if empty:
        print(f"\n{len(empty)} RUN(S) BOUGHT NOTHING. The organizers' README says a run stopped by a")
        print("model's safety filter may hold little or nothing, so an empty run is not evidence of a")
        print("frugal agent and must not be drawn as a short path:")
        for r in empty:
            print(f"  {r['model']} {r['effort']}/{r['variant']}  (notebook {r['notebook_bytes']} bytes)")

    kinds = Counter()
    genes = Counter()
    for r in worked:
        for row in r["rows"]:
            req = row.get("request") or {}
            kinds[str(req.get("evidence", "?"))] += 1
            if req.get("gene"):
                genes[str(req["gene"])] += 1
    print(f"\nEVIDENCE TYPES BOUGHT across every run ({sum(kinds.values())} purchases):")
    for k, v in kinds.most_common():
        print(f"  {k:<22} {v:>4}")
    print(f"\nGENES touched: {len(genes)} distinct; top: "
          f"{', '.join(f'{g}({n})' for g, n in genes.most_common(8))}")

    out = os.path.join(root, "_inventory.json")
    json.dump({"runs": [{k: v for k, v in r.items() if k != "rows"} for r in runs],
               "evidence_counts": dict(kinds), "gene_counts": dict(genes),
               "note": ("Credits and purchases only. No score appears in this folder: the organizers' "
                        "README says scores are listed in the team's Google Doc.")},
              open(out, "w", encoding="utf-8"), indent=1)
    print(f"\nwritten to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
