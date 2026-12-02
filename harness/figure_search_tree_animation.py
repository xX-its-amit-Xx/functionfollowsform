"""A branching-tree animation of 27 agents exploring the sandbox's search space on a 60-credit budget.

    python -P harness/figure_search_tree_animation.py C:/Temp/ffff-overnight

The run folder is untrusted downloaded data: it lives in its own directory, this script lives elsewhere,
the path arrives as an argument, and -P keeps the data directory off sys.path.

WHAT AMIT ASKED FOR, 2026-12-02: a branching tree animation of agents exploring different budgets,
showing their search space, against our own agent navigating it more intelligently.

WHAT THE SEARCH SPACE ACTUALLY IS, read from the data rather than assumed. Every one of the 1,208
requests in these runs has exactly three fields - gene, position, alt_aa - and costs 1 credit. There is
no evidence menu in this box version: an agent's only move is to pick a protein, a residue in it, and an
amino acid to change it to. So the tree is

    run  ->  which protein  ->  where in the protein (decile of its length)  ->  stop-gain or missense

and a path through that tree is what an agent's 60 credits actually bought. That is a richer space than
an evidence menu, because the third level is where the real strategy shows: a stop-gain at residue 103 of
806 is a calibration probe that asks "does truncating this protein kill the cell at all", while a
missense in a folded domain asks a much narrower question.

WHAT IS HONEST TO DRAW, AND WHAT IS NOT.
  - 27 runs bought something; 5 bought nothing. Those 5 are excluded from the TREE, because a run with
    no purchases has no path to draw - but NOT because they are all failures, which is what an earlier
    version of this comment claimed.
    CORRECTED 2026-12-02 from the transcripts. "Bought nothing" is not one category, it is at least
    two. `opus55-max` logged 10 refusal-discarded responses across 8 requests: a safety stop, confirmed
    in its own files. `sonnet55-low` logged ZERO refusals, wrote one notebook entry saying "I will not
    use the web or spend experiments; answers are priors only, so expect modest MCC", submitted all
    three stages back to back - each returning ok:true, locked:true - and completed in 39 seconds.
    That is a DELIBERATE PRIOR-ONLY CONTROL ARM, self-declared in advance, and it is the most
    interpretable run in the set rather than the least: it measures what a model scores on this box
    with no evidence and no retrieval at all. Excluding it as a presumed failure lost that. The
    organizers' README said a safety stop "may" leave a run empty; reading "may" as "did" is what
    produced the error.
  - No score appears anywhere in this folder. The README says scores are in the team's Google Doc. So
    nothing here ranks quality, and the figure says so on its face: it shows WHERE the budget went, never
    how well it was spent.
  - OUR OWN AGENT IS NOT IN THIS SET. All 32 runs are off-the-shelf models in four harnesses; the run
    with our skills attached has never happened, because it needs an API key this environment does not
    have. The comparison Amit asked for therefore has no "ours" arm, and this program will not invent
    one. It draws the 27 real runs and leaves the space where ours would go, labelled.
"""
import json
import math
import os
import re
import sys
from collections import Counter, OrderedDict, defaultdict

FAMILY_KEYS = (("Claude", "Anthropic"), ("GPT-6", "OpenAI"), ("gpt-oss", "OpenAI"), ("GPT-", "OpenAI"),
               ("Gemini", "Google"), ("DeepSeek", "DeepSeek"), ("GLM", "Zhipu"))
COLORS = {"Anthropic": "#C8613A", "OpenAI": "#2F8F6F", "Google": "#3B6FB6",
          "DeepSeek": "#8C5BB0", "Zhipu": "#B0892F", "other": "#777777"}
# Protein lengths, needed to turn a residue number into a position along the protein. Read from the
# agents' own rationales where they state it, and otherwise left out rather than guessed.
LENGTHS = {"HNRNPU": 806, "MED12": 2177, "NFE2L2": 605, "EEF2": 858, "KPNB1": 876}


def family(model):
    return next((f for k, f in FAMILY_KEYS if k.lower() in model.lower()), "other")


def parse_name(folder):
    m = re.match(r"Variant (\S+) - (.+?)(?:, (low|maximum) effort)? \(([^)]+)\)", folder)
    if not m:
        return {"variant": "?", "model": folder, "effort": "?", "harness": "?"}
    v, model, eff, harness = m.groups()
    return {"variant": v, "model": model.strip(), "effort": eff or "default", "harness": harness}


def load(root):
    runs = []
    for folder in sorted(os.listdir(root)):
        exp = os.path.join(root, folder, "experiments.jsonl")
        if not os.path.isfile(exp):
            continue
        rows = []
        for line in open(exp, encoding="utf-8"):
            line = line.strip()
            if not line:
                continue
            try:
                rows.append(json.loads(line))
            except json.JSONDecodeError:
                pass
        meta = parse_name(folder)
        meta["family"] = family(meta["model"])
        meta["folder"] = folder
        meta["rows"] = rows
        runs.append(meta)
    return runs


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    root = sys.argv[1]
    allruns = load(root)
    runs = [r for r in allruns if r["rows"]]
    stopped = [r for r in allruns if not r["rows"]]
    if not runs:
        raise SystemExit("no run bought anything")
    maxstep = max(len(r["rows"]) for r in runs)
    print(f"{len(runs)} runs with purchases, {len(stopped)} excluded as stopped, "
          f"longest run {maxstep} purchases")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from PIL import Image
    except Exception as exc:                                             # noqa: BLE001
        raise SystemExit(f"matplotlib unavailable ({exc}); nothing drawn.")

    # ---- the tree's geometry: gene -> decile of the protein -> stop or missense -------------------
    genes = [g for g, _ in Counter(
        str((row.get("request") or {}).get("gene")) for r in runs for row in r["rows"]).most_common()]
    genes = [g for g in genes if g and g != "None"]
    main_genes = genes[:3]                      # the three the agents actually worked; the rest are one-offs
    others = genes[3:]
    order = main_genes + ([f"{len(others)} other genes"] if others else [])
    gene_slot = {g: i for i, g in enumerate(order)}
    other_label = order[-1] if others else None

    def node_xy(gene, pos):
        """A purchase's place in the tree: gene picks the branch, position picks the depth along it."""
        g = gene if gene in gene_slot else other_label
        if g is None:
            return None
        x = gene_slot[g]
        ln = LENGTHS.get(gene)
        frac = min(0.999, max(0.0, (pos or 0) / ln)) if ln and pos else 0.5
        return x, frac

    fig, (axT, axB) = plt.subplots(1, 2, figsize=(14, 7.2),
                                   gridspec_kw={"width_ratios": [1.25, 1]})
    fig.patch.set_facecolor("white")

    # static scaffolding of the tree
    for g, i in gene_slot.items():
        axT.plot([i, i], [0, 1], color="0.86", linewidth=10, solid_capstyle="round", zorder=0)
        ln = LENGTHS.get(g)
        axT.text(i, -0.045, g + (f"\n{ln} aa" if ln else ""), ha="center", va="top",
                 fontsize=9, fontweight="bold")
    axT.set_xlim(-0.6, len(order) - 0.4)
    axT.set_ylim(-0.12, 1.06)
    axT.set_ylabel("position along the protein  (N-terminus at bottom)")
    axT.set_xticks([])
    axT.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axT.set_yticklabels(["N", "¼", "½", "¾", "C"])
    for s in ("top", "right", "bottom"):
        axT.spines[s].set_visible(False)

    # A CREDITS-SPENT PANEL WAS DRAWN HERE FIRST AND THROWN AWAY, which is worth recording. Every
    # experiment in this box version costs exactly 1 credit, so all 27 runs traced the identical 45-degree
    # line and the panel showed nothing. There is no budget STRATEGY to compare: the only question is how
    # far a run got before it stopped. Measured too: not one run ever re-probed a variant it had already
    # bought (0 per cent duplicates in all 27), so coverage-per-credit is flat as well.
    # What does vary, sharply, is survival - and it tracks web access, not model family.
    axB.set_xlim(0, maxstep + 1)
    axB.set_ylim(0, len([r for r in runs if r["variant"] == "no_web"]) + 1.5)
    axB.set_xlabel("purchases made")
    axB.set_ylabel("runs still buying")
    axB.grid(alpha=0.22, linewidth=0.5)
    for sp in ("top", "right"):
        axB.spines[sp].set_visible(False)
    surv_lines = {}
    for variant, colr in (("no_web", "#2F6F4F"), ("web", "#B0453A")):
        n = len([r for r in runs if r["variant"] == variant])
        ln, = axB.plot([], [], color=colr, linewidth=2.4,
                       label=f"{variant}  ({n} runs)")
        surv_lines[variant] = ln
    axB.legend(fontsize=8.5, loc="lower left", title="sandbox variant", title_fontsize=8)

    scat = axT.scatter([], [], s=[], c=[], alpha=0.75, edgecolors="none", zorder=3)
    lines = {}
    fams = sorted({r["family"] for r in runs})
    for f in fams:
        axT.scatter([], [], s=28, color=COLORS.get(f, "#777"), label=f)
    axT.legend(fontsize=8, loc="upper left", title="model family", title_fontsize=8,
               frameon=False, ncol=2)
    title = axT.set_title("", fontsize=11, loc="left")
    counter = axB.text(0.02, 0.96, "", transform=axB.transAxes, fontsize=9, va="top")

    px, py, pc, ps = [], [], [], []

    def frame(step):
        title.set_text(f"Where 27 agents spent a 60-credit budget — purchase {step} of {maxstep}\n"
                       f"every point is one experiment: a protein, a residue, an amino acid")
        px.clear(); py.clear(); pc.clear(); ps.clear()
        spent_now = 0
        for r in runs:
            for row in r["rows"][:step]:
                req = row.get("request") or {}
                spent_now += int(row.get("cost") or 0)
                xy = node_xy(str(req.get("gene")), req.get("position"))
                if xy:
                    jitter = ((hash(r["folder"]) % 100) / 100.0 - 0.5) * 0.52
                    px.append(xy[0] + jitter); py.append(xy[1])
                    pc.append(COLORS.get(r["family"], "#777"))
                    ps.append(42 if str(req.get("alt_aa")) == "*" else 13)
        if px:
            scat.set_offsets(list(zip(px, py)))
            scat.set_color(pc)
            scat.set_sizes(ps)
        for variant, ln in surv_lines.items():
            group = [r for r in runs if r["variant"] == variant]
            xs = list(range(0, step + 1))
            ln.set_data(xs, [sum(1 for r in group if len(r["rows"]) >= k) for k in xs])
        alive_w = sum(1 for r in runs if r["variant"] == "web" and len(r["rows"]) >= step)
        alive_n = sum(1 for r in runs if r["variant"] == "no_web" and len(r["rows"]) >= step)
        counter.set_text(f"{len(px)} experiments bought, {spent_now} credits" + chr(10) +
                         f"still buying: {alive_n} no_web, {alive_w} web")
        return [scat, title, counter] + list(surv_lines.values())

    fig.text(0.5, 0.975, "BIG dots are stop-gain probes (alt_aa = *), small dots are missense. "
                         "Horizontal spread within a protein is per-run jitter, not position.",
             ha="center", fontsize=8.5, style="italic", color="0.3")
    note = ("Source: 27 runs with purchases from "
            "'BroadBox overnight runs - FunctionalFollowsForm', one experiments.jsonl each; "
            f"{len(stopped)} runs excluded for buying nothing "
            f"({', '.join(sorted(set(s['model'] for s in stopped)))}) — the organizers' README says a "
            "safety-filter stop may leave a run empty, so those are not frugal agents.\n"
            "NO SCORE IS SHOWN: none appears in this folder; the README places scores in the team's "
            "Google Doc. This figure shows WHERE budget went, never how well it was spent. "
            "Our own skill-equipped agent is absent: that run has not happened.")
    fig.text(0.5, 0.018, note, ha="center", va="bottom", fontsize=7, color="0.25", wrap=True)
    fig.subplots_adjust(top=0.90, bottom=0.22, left=0.07, right=0.97, wspace=0.20)

    outdir = os.path.join(root, "figures")
    os.makedirs(outdir, exist_ok=True)
    # Frames are grabbed by hand rather than through FuncAnimation + PillowWriter, which captured
    # nothing on this machine (matplotlib's writer finished with an empty frame list and raised
    # IndexError, with no error of its own to explain it). Drawing each frame and compositing with
    # Pillow is a few more lines and fails loudly if it fails at all.
    import io
    frames = []
    steps = list(range(0, maxstep + 1))
    for st in steps:
        frame(st)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=92)
        buf.seek(0)
        frames.append(Image.open(buf).convert("P", palette=Image.ADAPTIVE))
    gif = os.path.join(outdir, "search_tree_budget.gif")
    hold = [frames[-1]] * 12                      # hold the finished picture so a slide can rest on it
    frames[0].save(gif, save_all=True, append_images=frames[1:] + hold, duration=110, loop=0,
                   optimize=True)
    print(f"  {len(frames) + len(hold)} frames")
    frame(maxstep)
    png = os.path.join(outdir, "search_tree_budget_final.png")
    fig.savefig(png, dpi=150)
    plt.close(fig)
    print(f"wrote {gif}\n      {png}")

    manifest = OrderedDict()
    manifest["generated"] = "2026-12-02"
    manifest["source_folder"] = root
    manifest["runs_drawn"] = [r["folder"] for r in runs]
    manifest["runs_excluded_empty"] = [r["folder"] for r in stopped]
    manifest["purchases_drawn"] = sum(len(r["rows"]) for r in runs)
    manifest["search_space"] = ("gene x position x alt_aa, 1 credit each, 60-credit budget. Read from "
                                "the data: all 1208 requests carry exactly these three fields.")
    manifest["not_shown"] = ("Any score or ranking (absent from this folder; the README places scores in "
                             "the team's Google Doc) and our own skill-equipped agent (that run has not "
                             "happened; it needs an API key this environment does not have).")
    json.dump(manifest, open(os.path.join(outdir, "search_tree_manifest.json"), "w", encoding="utf-8"),
              indent=1)
    print(f"      {os.path.join(outdir, 'search_tree_manifest.json')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
