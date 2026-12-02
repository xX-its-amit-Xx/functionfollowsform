"""Figures for how a run spends its budget, and the branching space of experiments it could have bought.

    python -P harness/figure_budget_traces.py                 # every run under results/
    python -P harness/figure_budget_traces.py --out figures    # where the PNGs go

WHAT AMIT ASKED FOR, on 2026-12-02, in his words: exhaustive figure coverage for budget issues, showing
how different agents use different budgets over time; and a graph search space showing each possible step
and the agent traces, branching towards the end goal, the way a chess search tree looks. Plus: cite the
source file for each piece of data.

WHAT THE DATA ACTUALLY SUPPORTS TODAY, which is far less, and the figures say so on their face rather
than in a caption nobody reads. Every run record under `results/` was inventoried on 2026-12-02:

    20261202-130629-ffff-proto6-tour    8 purchases, 13 credits   HAND-WRITTEN BY THE BOX'S AUTHOR
    20261201-213604-ffff-proto2-smoke   3 purchases               smoke test
    20261201-212210, -213001, -213148, -213355 (proto2 smoke)     0 purchases each

So there are 11 purchases in total, across two runs, and NOT ONE of them was made by a model. The proto6
tour is a script whose own docstring says there is no model in it: every request and rationale was written
by hand in advance. A smoke test is a check that the server answers. Therefore:

  - "how different agents use different budgets over time" cannot be plotted. There are no agents. One
    hand-written path and one smoke test are not a comparison, and presenting them as agent behaviour
    would be the most misleading figure this project could produce.
  - the branching search tree cannot be plotted from traces either: a tree needs many paths through the
    same space, and there are two paths, of 8 steps and 3 steps.

WHAT THIS PROGRAM THEREFORE DOES. It draws the honest version of both figures now - the spend ladder for
each real run, and the purchase space as a tree whose nodes are the box's own 17 evidence types with the
two real paths traced through it - and it labels every series with its provenance and its source file. The
plot is deliberately thin because the data is thin. It exists so that (1) the gap is visible rather than
argued about, and (2) the moment real agent transcripts arrive, the same command draws the real figure
with no new code. Every panel carries the file each point came from, as Amit asked.

PROVENANCE IS DRAWN, NOT CAPTIONED. Each line is annotated with the run directory it came from and
whether a model made the choices. A reader who sees "hand-written, no model" on the line cannot mistake it
for an agent trace, which a legend alone would allow.
"""
import argparse
import json
import os
import sys
from collections import OrderedDict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The box's own evidence menu, in the order public.json lists it: the axis of the search space.
MENU_FALLBACK = ("base_rate", "silent_control", "mechanism_prior", "be_screen", "be_guide", "be_editor",
                 "be_line", "assay:abundance", "assay:activity")
# Which runs were driven by a model. Nothing here was, and that is the point; a run added later must be
# declared, so a model-driven trace can never be plotted as if it were hand-written or the reverse.
MODEL_DRIVEN = {}


def runs(results_dir):
    out = []
    if not os.path.isdir(results_dir):
        return out
    for name in sorted(os.listdir(results_dir)):
        path = os.path.join(results_dir, name, "lab", "experiments.jsonl")
        if not os.path.isfile(path):
            continue
        rows = []
        for line in open(path, encoding="utf-8"):
            line = line.strip()
            if line:
                rows.append(json.loads(line))
        if rows:
            out.append({"run": name, "source_file": os.path.relpath(path, ROOT), "rows": rows,
                        "model": MODEL_DRIVEN.get(name, False)})
    return out


def menu(results_dir, found):
    for r in found:
        p = os.path.join(results_dir, r["run"], "lab", "public", "public.json")
        if os.path.isfile(p):
            pub = json.load(open(p, encoding="utf-8"))
            prices = pub.get("prices") or pub.get("evidence_prices") or {}
            if isinstance(prices, dict) and prices:
                return tuple(prices)
    return MENU_FALLBACK


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(ROOT, "figures"))
    a = ap.parse_args()
    found = runs(a.results)
    if not found:
        raise SystemExit(f"No experiments.jsonl under {a.results}. Nothing to plot, and nothing invented.")

    kinds = menu(a.results, found)
    total_purchases = sum(len(r["rows"]) for r in found)
    model_runs = [r for r in found if r["model"]]
    print(f"{len(found)} run(s) with purchases, {total_purchases} purchases in total")
    print(f"model-driven runs: {len(model_runs)}  <- the number that decides what may be claimed")
    for r in found:
        spend = sum(int(x.get("cost") or 0) for x in r["rows"])
        print(f"  {r['run']:<42} {len(r['rows']):>2} purchases  {spend:>3} credits   "
              f"{'MODEL' if r['model'] else 'hand-written / smoke'}   {r['source_file']}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:                                    # noqa: BLE001
        raise SystemExit(f"matplotlib unavailable ({exc}); the counts above are the whole result.")

    os.makedirs(a.out, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "figure.dpi": 150})

    # ---- panel 1: the spend ladder, one step per purchase ----------------------------------------
    fig, ax = plt.subplots(figsize=(9, 4.6))
    for r in found:
        xs, ys, run_total = [0], [0], 0
        for i, row in enumerate(r["rows"], 1):
            run_total += int(row.get("cost") or 0)
            xs.append(i)
            ys.append(run_total)
        label = f"{r['run']}  ({'model' if r['model'] else 'hand-written, NO MODEL'})"
        ax.step(xs, ys, where="post", marker="o", markersize=3.5, linewidth=1.6, label=label)
        ax.annotate(f"{run_total} credits\n{r['source_file']}", (xs[-1], ys[-1]),
                    textcoords="offset points", xytext=(6, -4), fontsize=6.5, va="top")
    ax.set_xlabel("purchases made, in order")
    ax.set_ylabel("credits spent, cumulative")
    ax.set_title("Budget spent over a run — every run record on disk, 2026-12-02\n"
                 f"{total_purchases} purchases across {len(found)} runs; "
                 f"{len(model_runs)} of them model-driven",
                 fontsize=10)
    ax.legend(fontsize=6.5, loc="upper left")
    ax.grid(alpha=0.25, linewidth=0.5)
    ax.text(0.99, 0.03,
            "Source: results/*/lab/experiments.jsonl (each line annotated with its own file).\n"
            "NO RUN HERE WAS DRIVEN BY A MODEL, so this is not a comparison of agents.",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, style="italic")
    fig.tight_layout()
    p1 = os.path.join(a.out, "budget_spend_ladder.png")
    fig.savefig(p1)
    plt.close(fig)

    # ---- panel 2: the purchase space, with the real paths traced through it ----------------------
    fig, ax = plt.subplots(figsize=(9, 5.4))
    rowy = {k: len(kinds) - i for i, k in enumerate(kinds)}
    for k, y in rowy.items():
        ax.axhline(y, color="0.9", linewidth=0.8, zorder=0)
        ax.text(-0.35, y, k, ha="right", va="center", fontsize=7.5)
    for r in found:
        xs, ys = [], []
        for i, row in enumerate(r["rows"], 1):
            kind = str((row.get("request") or {}).get("evidence", "?"))
            if kind not in rowy:
                rowy[kind] = min(rowy.values()) - 1 if rowy else 0
                ax.text(-0.35, rowy[kind], kind, ha="right", va="center", fontsize=7.5)
            xs.append(i)
            ys.append(rowy[kind])
        ax.plot(xs, ys, marker="o", markersize=5, linewidth=1.5, alpha=0.85,
                label=f"{r['run']} ({'model' if r['model'] else 'no model'})")
        for i, (x, y, row) in enumerate(zip(xs, ys, r["rows"]), 1):
            g = str((row.get("request") or {}).get("gene", ""))
            ax.annotate(g, (x, y), textcoords="offset points", xytext=(0, 7), fontsize=6,
                        ha="center")
    ax.set_xlim(-0.2, max(len(r["rows"]) for r in found) + 0.8)
    ax.set_yticks([])
    ax.set_xlabel("step in the run")
    ax.set_title("The purchase space, and the paths actually taken through it\n"
                 "rows are the box's evidence types; a branching tree needs many paths, and there are "
                 f"{len(found)}", fontsize=10)
    ax.legend(fontsize=6.5, loc="upper right")
    ax.text(0.01, 0.02,
            "Source: results/*/lab/experiments.jsonl; evidence rows from lab/public/public.json prices.\n"
            "This is the honest version of the chess-tree figure: the space is drawn, the traces are real,\n"
            "and with two non-model paths there is no branching to show yet.",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5, style="italic")
    fig.tight_layout()
    p2 = os.path.join(a.out, "purchase_space_paths.png")
    fig.savefig(p2)
    plt.close(fig)

    manifest = OrderedDict()
    manifest["generated"] = "2026-12-02"
    manifest["figures"] = [os.path.relpath(p1, ROOT), os.path.relpath(p2, ROOT)]
    manifest["data_sources"] = [r["source_file"] for r in found]
    manifest["purchases_total"] = total_purchases
    manifest["model_driven_runs"] = len(model_runs)
    manifest["what_cannot_be_claimed"] = (
        "Nothing about how agents differ in budget use, and nothing about a branching search space: no "
        "run on disk was driven by a model. The proto6 tour is hand-written by the box's author and its "
        "own docstring says so; the proto2 runs are smoke tests. These figures are the pipeline and the "
        "gap, not a result.")
    mp = os.path.join(a.out, "figure_manifest.json")
    json.dump(manifest, open(mp, "w", encoding="utf-8"), indent=1)
    print(f"\nwrote {p1}\n      {p2}\n      {mp}")
    print("\nEvery series is labelled with its source file and whether a model drove it. The figures are")
    print("thin because the data is thin: 11 purchases, 0 model-driven runs. Real transcripts make the")
    print("same command draw the real figure.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
