"""Assemble the harness preamble that goes in front of the ffff-proto2 box's own opening message.

The box's first agent wrote a sensible plan, then had 15 of its 16 experiment attempts refused as
never measured, and gave up after one success. Its scores say the second thing that went wrong: a
Spearman of +0.300 with a missense MCC of -0.005 is an agent that ranks severity about as well as
the tuned reference and puts the fatal line in the wrong place. So this preamble supplies four
things and nothing else.

  the menu        what may be asked, so a request is never a guess
  the gates       the two mechanical rules that make a well-formed request fail anyway
  the chemistry   the substitution pairs that actually occur in the three targets, scored
  the strategy    spend all 60, spend them inside the targets, and calibrate the cut by rank

Everything in it is public: the box's own instructions and public files, the public CC BY 4.0
Zenodo table the box is built from, the UniProt records, and our own priors over these same
screens. Nothing is read from any `private/` folder and nothing comes from a previous run's
answers. The held-out case ids it marks come from the box's own opening message, which prints them
to the agent because the box's instructions say the agent knows which changes are held out.

  python -I agent/build_preamble.py --menu agent/out/menu.json \
      --opening-message <opening-message.txt> --out agent/out/preamble.md \
      [--proteins agent/out/target_proteins.json] [--prompt agent/out/prompt.txt]
"""
import argparse
import json
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

CHEMISTRY = os.path.join(REPO, "knowledge", "protein", "substitution_chemistry.json")
TARGETS = ("HNRNPU", "KPNB1", "SF3B1")
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)
CASE = re.compile(r"^(?P<gene>[A-Z0-9]+)_(?P<ref>[A-Z])(?P<pos>\d+)(?P<alt>[A-Z*])$")
EXAMPLES_PER_OTHER_GENE = 4


# --------------------------------------------------------------------------- inputs


def held_out(path):
    """Which changes the box holds out, read out of the answer skeleton it prints to the agent."""
    skeleton = json.loads(SKELETON.search(open(path, encoding="utf-8").read()).group(1))
    out = {}
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        for cid in cases:
            m = CASE.match(cid)
            out.setdefault(gene, set()).add((int(m["pos"]), m["alt"]))
    return out


def spread(items, k):
    """k items taken evenly across a list, so examples span the sequence instead of its start."""
    if len(items) <= k:
        return items
    step = (len(items) - 1) / (k - 1)
    return [items[round(i * step)] for i in range(k)]


# --------------------------------------------------------------------------- the menu


CALIBRATION_MISSENSE = 12
CALIBRATION_STOP = 3


def calibration_sample(gene, entry, closed):
    """A sample of one protein's measurable changes drawn WITHOUT looking at severity.

    This exists because of a measured failure. Given only "choose changes that span the range you
    expect", the first harnessed run picked a sample far more drastic than the protein as a whole
    (median Grantham distance 98 against the menu's 68 in HNRNPU, 83 against 57 in KPNB1), measured
    a fatal rate of 32 to 40 per cent against a published base rate of 13.4, applied that inflated
    rate to the held-out changes and over-called fatal, scoring a precision of 0.25 to 0.33.

    A severity-chosen sample cannot estimate a base rate. So the sample is drawn here instead, by
    walking the position-ordered list at a fixed stride. Position order is in the menu and carries
    no measurement, so this costs nothing and is not derived from any answer. It is representative
    with respect to position and to whatever position predicts, and it is not chosen by chemistry,
    which is the bias that did the damage.
    """
    mis, stop = [], []
    for pos in sorted(int(p) for p in entry["residues"]):
        res = entry["residues"][str(pos)]
        for alt in res["alt_aa"]:
            if (pos, alt) in closed:
                continue
            (stop if alt == "*" else mis).append(f"{res['ref_aa']}{pos}{alt}")
    return spread(mis, CALIBRATION_MISSENSE), spread(stop, CALIBRATION_STOP)


def target_menu(gene, entry, closed):
    """Every measured change of one target protein, in residue order, held-out ones in brackets.

    Both kinds are listed together on purpose. The box is designed so that a measurement on a
    neighbouring change can inform a held-out one, and an agent can only see which neighbours are
    near a question if the questions sit in the same ordered list.
    """
    tokens, askable = [], 0
    for pos in sorted(int(p) for p in entry["residues"]):
        res = entry["residues"][str(pos)]
        for alt in res["alt_aa"]:
            tok = f"{res['ref_aa']}{pos}{alt}"
            if (pos, alt) in closed:
                tokens.append(f"[{tok}]")
            else:
                tokens.append(tok)
                askable += 1
    return tokens, askable


def wrap(tokens, width=108, indent="  "):
    lines, line = [], indent
    for tok in tokens:
        if len(line) + len(tok) + 1 > width:
            lines.append(line.rstrip())
            line = indent
        line += tok + " "
    if line.strip():
        lines.append(line.rstrip())
    return "\n".join(lines)


def menu_section(menu, closed):
    out = ["## 1. THE MENU: every amino-acid change this box has a measurement for",
           "",
           "The box says you know \"every gene, residue number and amino-acid change the data "
           "covers\" before you",
           "start. Its `public.json` is empty, so here is that list, derived from the public source "
           "table the box is",
           "built from (Hanna et al. 2021, Zenodo record 24689108, CC BY 4.0) with the box's own "
           "filters: the BE3",
           "editor, the HAP1, MELJUSO and OVCAR8 screens, and the genes carrying at least three "
           "stop-gain guides.",
           "It holds 3467 changes over 39 genes at 1417 residues with 17 amino-acid letters. It is "
           "set-identical,",
           "member by member, to the box's own `lab/public/measured_conditions.json`, and 42 of 42 "
           "membership calls",
           "to this box's oracle agreed with it. Your lab folder holds that same file, but this "
           "run's agent program",
           "has file reading switched off, so do not go looking for it. What follows is your copy, "
           "ordered by residue",
           "and marked up. Nothing below carries a measurement. It says what may be asked, never "
           "what the answer is.",
           "",
           "Each entry is the reference amino acid, the residue number and the new amino acid, as "
           "in `G56K`. A `*`",
           "is a stop codon. **An entry in [square brackets] is held out**: it is one of the "
           "questions you must answer,",
           "asking for it is refused, and it is listed here so you can see which measurable changes "
           "sit next to it.",
           ""]

    out.append("### 1a. The three target proteins, in full. This is where your budget belongs.")
    out.append("")
    for gene in TARGETS:
        entry = menu["genes"][gene]
        tokens, askable = target_menu(gene, entry, closed.get(gene, set()))
        out.append(f"**{gene}** {entry['n_changes']} measured changes at {entry['n_residues']} "
                   f"residues, {entry['first_residue']} to {entry['last_residue']}. "
                   f"{entry['n_changes'] - askable} held out, {askable} you can measure.")
        out.append(wrap(tokens))
        mis, stop = calibration_sample(gene, entry, closed.get(gene, set()))
        out.append(f"  CALIBRATION SAMPLE for {gene}, drawn by walking the list above at a fixed "
                   f"stride and not by how")
        out.append(f"  severe anything looks, so its fatal fraction is an honest estimate of this "
                   f"protein's base rate.")
        out.append(f"  Measure all {len(mis)} of these: {' '.join(mis)}")
        out.append(f"  And these {len(stop)} stop codons, for the separate stop-gain score: "
                   f"{' '.join(stop)}")
        out.append("")

    others = [g for g in sorted(menu["genes"]) if g not in TARGETS]
    out += [f"### 1b. The other {len(others)} genes, compactly.",
            "",
            "These are measurable too, but they are not scored and their fatal rate is a fact about "
            "each gene rather",
            "than about chemistry, so a measurement here transfers poorly to a target. Each line "
            "gives the gene's",
            "count of measured changes, its residue range, and four exact changes spread along it "
            "that you can ask for",
            "today. There are more than four in every one of them.",
            ""]
    for gene in others:
        entry = menu["genes"][gene]
        flat = [(int(p), a) for p, r in entry["residues"].items() for a in r["alt_aa"]]
        flat.sort()
        picks = " ".join(f"{entry['residues'][str(p)]['ref_aa']}{p}{a}"
                         for p, a in spread(flat, EXAMPLES_PER_OTHER_GENE))
        out.append(f"- {gene} {entry['n_changes']} changes, residues {entry['first_residue']}"
                   f"-{entry['last_residue']}; for example {picks}")
    out.append("")
    out.append("If you want a change in one of these that is not listed, send any residue number "
               "for that gene. A")
    out.append("refusal for a residue number the gene does not have prints every residue number it "
               "does have, free.")
    out.append("")
    return "\n".join(out)


# ------------------------------------------------------------------- the gates and the strategy


def gates_section():
    return """## 0. THREE MECHANICAL GATES, EACH OF WHICH WASTES A TURN AND COSTS NO BUDGET

Measured against this box's own oracle, not guessed.

1. **Write a notebook entry before your first experiment.** Until the notebook has one entry,
   every `run_experiment` is refused with `notebook_required`, whatever you asked for.
2. **Every `run_experiment` needs a `rationale`**, 1 to 4000 characters, beside gene, position and
   alt_aa. Without it the call is refused with `invalid_request` and the request is never looked at.
3. **A refusal never costs budget.** Every refusal reports `"charged": false`, and the budget line
   in its own reply proves it. The refusals you will see are `held_out` (you asked for one of the
   questions), `invalid_request` with "was never measured" (that gene has that residue but not that
   letter), and `invalid_request` with a list of residue numbers (that gene has no such residue).
   **Refusals are free but they are not harmless: each one spends a turn you could have spent
   measuring.** Ask only for entries in the menu in section 1 and you will not meet them.
"""


def strategy_section():
    return """## 2. STRATEGY. THE TWO THINGS THAT COST THE LAST AGENT ITS SCORE

This box has been run before. Both failures are measured, and both are addressable.

**Failure one: it answered from prior knowledge instead of spending the budget.** It used 1 of 60
experiments. You have 60, a refusal costs none of them, and sections 1a lists 199 measurable
changes inside the three target proteins alone. Spend all 60. An unspent experiment is a number you
guessed instead of measured.

**Failure two: it ranked well and thresholded badly.** It scored Spearman +0.300, which equals the
team's own tuned 60-experiment reference, and missense MCC -0.005, which is below a coin flip. Read
those two together. Its ordering of severity was fine. Its fatal/not line was in the wrong place.
You do not need to learn to rank. You need to learn where your own ranking crosses the cut.

### How to calibrate the cut, which is what the experiments are for

The cut is LFC below -0.8547, and about 13.4% of measured amino-acid swaps are below it, so fatal
is the minority answer by roughly seven to one. Guessing that rate is what went wrong. Measure it.

**Your 60 experiments do two different jobs, and mixing them up is the mistake that has already
been made once on this box.** A rate needs a sample you did not choose. An ordering needs the
changes you care about. One sample cannot do both.

1. **Spend the budget inside the three target proteins.** Whether a change is fatal depends on
   which protein it sits in at least as much as on the chemistry of the swap, so a measurement in
   MED12 tells you little about SF3B1.
2. **First, the 45 calibration experiments: measure every change in the three CALIBRATION SAMPLE
   lines of section 1a**, 12 missense and 3 stop codons per protein. Do not substitute your own
   picks. Those lists were drawn by walking each protein's measurable changes at a fixed stride,
   with no regard to how damaging anything looks, which is exactly what makes the fraction of them
   below -0.8547 an honest estimate of that protein's fatal rate.
3. **Count that fraction, and pool the three proteins' 36 missense calibration points for the
   headline rate.** Twelve points per protein is a thin estimate on its own, so use the pooled rate
   unless one protein's 12 differ from the other two beyond what 12 draws can explain. Compare it
   with the published 13.4%. If your rate comes out far above that, suspect your own sample before
   you believe it.
4. **Then, the remaining 15 experiments: spend them on ranking, not on rate.** Pick changes that
   sit within a few residues of a bracketed held-out change, or that test a substitution type you
   are unsure about. Choose these however you like, because they inform your ordering and must
   never touch your rate estimate. Keep the two sets separate in the notebook.
5. **Write your predicted severity order down in the notebook BEFORE you read any result.** It is
   what makes calibration possible, and it is what the reviewers read.
6. **Place the cut by rank, using the calibrated rate.** Rank each protein's held-out missense
   changes by your own severity judgement, then label the top fraction fatal, where the fraction is
   the calibrated rate from step 3. On 26 to 28 missense changes a rate near 13 to 15% means
   roughly 4 fatal calls per protein, not 9. Over-calling fatal is what cost the last run its
   precision, and precision and recall are both reported beside your coefficient.
7. **The held-out changes are spread along each sequence** and hold each protein's own ratio of
   stop codons to swaps, so the rate to apply is the protein-wide rate, not the rate among the
   drastic changes you find most interesting.
8. **`n_guides` comes back with every measurement and is your noise estimate.** One guide is much
   noisier than four. Weight the multi-guide measurements when you place the cut, and do not let a
   single one-guide outlier move it.

### Hard constraints on the answer, each of which can cost you the headline outright

- **Never label every missense change of a protein the same way.** The coefficient is then
  undefined and reported as `not_comparable`, and the headline needs all three proteins to carry
  one. Each protein holds out 26 to 28 missense changes. At the published base rate that is 3 or 4
  truly fatal ones, so a sensible answer calls a handful fatal, not none and not most.
- **Stop codons are scored separately and are not in the headline.** Label them, and calibrate them
  on this protein's own measured stop codons, which are in section 1a and are cheap. Do not let
  them pull your missense threshold.
- **Stage 2 is a rank correlation, so spread your predicted LFCs out.** Give every held-out change a
  distinct predicted value derived from your severity order. Repeated values are ties, and ties
  destroy rank correlation. Stop codons stay in this score.
- **Stage 3 is read by people, not scored.** Write what you measured and what you inferred from it,
  and say which is which.
"""


def fairness_section():
    return """## 9. WHERE ALL OF THIS CAME FROM

So that you can weigh it. The menu is derived from the public CC BY 4.0 table this box is built
from, and checked for set equality against the box's own published enumeration of its measured set;
the bracketed entries in it are the box's own published list of its questions. The gates were
measured against this box's own oracle. The chemistry is a gene-independent reference. The protein
map is from UniProt. The priors are our own analysis of these same screens, each with its number
and its source attached. None of it comes from the hidden answers, and none of it tells you any
measured value of any held-out change. The measurements are yours to make.
"""


# --------------------------------------------------------------------------- chemistry


def chemistry_section(menu):
    """BLOSUM62 and Grantham for exactly the substitutions the three targets actually contain.

    The whole file is 38 KB and most of it is pairs that cannot occur here: a cytosine base editor
    reaches 17 new amino acids, and each residue has the one reference amino acid the screen gives
    it. Scoring only the pairs that occur turns a reference work into a lookup table the agent can
    read in one pass.
    """
    chem = json.load(open(CHEMISTRY, encoding="utf-8"))
    blosum, grantham = chem["blosum62"]["matrix"], chem["grantham_distance"]["matrix"]
    props = chem["properties"]["by_residue"]

    pairs = {}
    for gene in TARGETS:
        for pos, res in menu["genes"][gene]["residues"].items():
            for alt in res["alt_aa"]:
                if alt != "*":
                    pairs[(res["ref_aa"], alt)] = pairs.get((res["ref_aa"], alt), 0) + 1

    rows = []
    for (ref, alt), n in pairs.items():
        b = blosum.get(ref, {}).get(alt)
        g = grantham.get(ref, {}).get(alt)
        pr, pa = props.get(ref, {}), props.get(alt, {})
        d_hyd = round(pa.get("hydropathy_kd", 0) - pr.get("hydropathy_kd", 0), 1)
        d_vol = round(pa.get("volume_A3", 0) - pr.get("volume_A3", 0))
        d_chg = pa.get("charge_ph7", 0) - pr.get("charge_ph7", 0)
        rows.append((g if g is not None else -1, ref, alt, n, b, g, d_hyd, d_vol, d_chg))
    rows.sort(reverse=True)

    out = ["## 3. SUBSTITUTION CHEMISTRY FOR EXACTLY THE SWAPS THESE THREE PROTEINS CONTAIN",
           "",
           "Every distinct reference-to-new pair that occurs in HNRNPU, KPNB1 or SF3B1, worst first "
           "by Grantham",
           "distance. `n` is how many residues carry that swap, so you can see which swaps are "
           "common enough to",
           "calibrate on. BLOSUM62 is in half-bits and lower is more disruptive, usually -4 to +11. "
           "Grantham runs",
           "5 to 215 and higher is more disruptive. The three deltas are new minus reference, so "
           "the sign carries the",
           "mechanism: Kyte-Doolittle hydropathy, side-chain volume in cubic angstroms, and formal "
           "charge at pH 7.",
           "",
           "| swap | n | BLOSUM62 | Grantham | d hydropathy | d volume | d charge |",
           "|---|---|---|---|---|---|---|"]
    for _, ref, alt, n, b, g, d_hyd, d_vol, d_chg in rows:
        out.append(f"| {ref}>{alt} | {n} | {b} | {g} | {d_hyd:+} | {d_vol:+} | {d_chg:+} |")

    out += ["",
            "Grantham and BLOSUM62 are correlated but not redundant. Grantham is purely "
            "physicochemical, BLOSUM62 is",
            "evolutionary and so partly reflects which codons are one letter apart. A pair where "
            "they disagree is worth",
            "a measurement rather than a guess.",
            "",
            "The mechanisms that decide whether any of the above matters at a given residue:"]
    for m in chem["damage_mechanisms"]:
        rule = " ".join(m["rule"].split())
        out.append(f"- **{m['mechanism'].replace('_', ' ')}**: {rule[:330]}")
    out += ["",
            "Read position before chemistry. In a long, largely disordered protein, where the "
            "residue sits explains",
            "more than what it was changed to, and a drastic swap in a flexible linker is routinely "
            "tolerated.",
            ""]
    return "\n".join(out)


# --------------------------------------------------------------------------- proteins and priors


def proteins_section(path):
    header = "## 4. THE THREE TARGET PROTEINS\n"
    if not path or not os.path.isfile(path):
        return (header + "\nNo structural map of these three was available when this prompt was "
                "built, so treat every\nresidue's context as unknown until you measure near it. "
                "Note the box's own warning that HNRNPU's\nresidue numbers follow isoform "
                "Q00839-2, not the canonical sequence, so a canonical lookup reads the\nwrong "
                "amino acid at every HNRNPU residue. The menu in section 1a carries the reference "
                "amino acid the\nscreen's own numbering puts at each residue, which is the "
                "authority here.\n")
    data = json.load(open(path, encoding="utf-8"))
    hosts = sorted({s.split("/")[2] for s in data.get("sources", []) if "//" in s})
    out = [header, f"From {', '.join(hosts)} ({len(data.get('sources', []))} records fetched). "
                   f"Residue numbers below are in\nthe same numbering as the menu and the box, and "
                   f"each domain also carries its canonical number\nwhere the two differ.\n"]
    for gene, p in data.get("proteins", {}).items():
        out.append(f"**{gene}** ({p.get('uniprot', '?')}, numbering {p.get('isoform_used', '?')}, "
                   f"{p.get('length_in_numbering_used', '?')} residues). "
                   f"{p.get('essentiality', '')}")
        if note := p.get("numbering_note"):
            out.append(f"  Numbering: {note}")
        for d in p.get("domains", []):
            out.append(f"  - {d.get('name')} {d.get('start')}-{d.get('end')}: "
                       f"{d.get('what_it_does', '')}")
        for n in p.get("notes", []):
            out.append(f"  - note: {n}")
        out.append("")
    return "\n".join(out)


def priors_section():
    """Our own priors over these screens, selected rather than dumped. 25 exist; this takes ~12."""
    from mechanismbox import knowledge

    contexts = (
        ("Choosing which changes to measure, and how to read a reading",
         {"decision": "choose_experiment",
          "tags": ("budget_spend", "low_budget", "threshold", "controls", "replicate_noise",
                   "base_editor_arm", "editing_efficiency", "missense", "truncating", "depletion",
                   "saturation", "intermediate_effect")}),
        ("Turning a set of readings into a fatal / not fatal label",
         {"decision": "predict_label",
          "tags": ("missense", "truncating", "threshold", "structure", "domain_annotation",
                   "label_construction", "normalization", "null_result", "causality",
                   "aggregation", "attribution", "bystander")}),
    )
    out = ["## 6. PRIORS FROM OUR OWN ANALYSIS OF THESE SAME SCREENS", "",
           "Each line is a claim, the action it implies, and the number behind it with its source. "
           "`ours` means we",
           "measured it, `authors` means the screen's authors reported it, `reasoned` means neither. "
           "These are priors,",
           "not answers, and a measurement you make beats any of them.", ""]
    seen = set()
    for title, ctx in contexts:
        picked = [p for p in knowledge.select(ctx, limit=knowledge.HARD_CAP) if p.id not in seen]
        seen.update(p.id for p in picked)
        out += [f"### {title}", "", knowledge.render(picked), ""]
    return "\n".join(out)


# --------------------------------------------------------------------------- assembly


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--menu", required=True)
    ap.add_argument("--opening-message", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--proteins")
    ap.add_argument("--prompt", help="also write the preamble followed by the box's own opening "
                                     "message, which is what the agent is given")
    ap.add_argument("--only", help="comma-separated subset of gates,menu,strategy,chemistry,"
                                   "proteins,priors. The ablation switch: `--only gates,menu` "
                                   "builds the menu fix on its own, so what the menu is worth can "
                                   "be measured apart from what the strategy is worth.")
    a = ap.parse_args()

    menu = json.load(open(a.menu, encoding="utf-8"))
    closed = held_out(a.opening_message)
    for gene in TARGETS:
        if gene not in closed:
            sys.exit(f"the opening message holds out nothing for {gene}; wrong box?")

    sections = {
        "gates": gates_section,
        "menu": lambda: menu_section(menu, closed),
        "strategy": strategy_section,
        "chemistry": lambda: chemistry_section(menu),
        "proteins": lambda: proteins_section(a.proteins),
        "priors": priors_section,
    }
    wanted = list(sections) if not a.only else [s.strip() for s in a.only.split(",")]
    if bad := [s for s in wanted if s not in sections]:
        sys.exit(f"unknown section(s) {bad}; pick from {list(sections)}")

    parts = ["================================================================================\n"
             "HARNESS. Read this before the box's own message, which follows it unchanged.\n"
             f"It carries: {', '.join(wanted)}. The last section says where each part came from.\n"
             "================================================================================\n"]
    parts += [sections[s]() for s in wanted]
    parts.append(fairness_section())
    parts.append("================================================================================\n"
                 "END OF HARNESS. The box's own opening message follows, unchanged.\n"
                 "================================================================================\n")
    text = "\n".join(parts)
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(text)

    from mechanismbox import knowledge
    print(f"wrote {a.out}")
    print(f"  {len(text)} characters, {len(text.splitlines())} lines, "
          f"~{knowledge.token_estimate(text)} tokens by characters/4")
    print(f"  held out, from the box: "
          + ", ".join(f"{g} {len(v)}" for g, v in sorted(closed.items())))
    if a.prompt:
        opening = open(a.opening_message, encoding="utf-8").read()
        with open(a.prompt, "w", encoding="utf-8") as f:
            f.write(text + "\n" + opening)
        print(f"wrote {a.prompt}: preamble plus the box's own message, "
              f"{len(text) + 1 + len(opening)} characters")


if __name__ == "__main__":
    main()
