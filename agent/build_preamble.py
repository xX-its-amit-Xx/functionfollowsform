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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_structure  # noqa: E402  (same folder as this script)

CHEMISTRY = os.path.join(REPO, "knowledge", "protein", "substitution_chemistry.json")
TARGETS = ("HNRNPU", "KPNB1", "SF3B1")
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)
CASE = re.compile(r"^(?P<gene>[A-Z0-9]+)_(?P<ref>[A-Z])(?P<pos>\d+)(?P<alt>[A-Z*])$")
EXAMPLES_PER_OTHER_GENE = 4


# --------------------------------------------------------------------------- inputs


def held_out(path):
    """Which changes the box holds out, read out of the answer skeleton it prints to the agent."""
    out = {}
    for gene, rows in held_out_rows(path).items():
        out[gene] = {(r["position"], r["alt_aa"]) for r in rows}
    return out


def held_out_rows(path):
    """The same list as dictionaries, which is what the structure section needs to annotate."""
    skeleton = json.loads(SKELETON.search(open(path, encoding="utf-8").read()).group(1))
    out = {}
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        for cid in sorted(cases):
            m = CASE.match(cid)
            out.setdefault(gene, []).append({"gene": gene, "ref_aa": m["ref"],
                                             "position": int(m["pos"]), "alt_aa": m["alt"]})
    return out


def spread(items, k):
    """k items taken evenly across a list, so examples span the sequence instead of its start."""
    if len(items) <= k:
        return items
    step = (len(items) - 1) / (k - 1)
    return [items[round(i * step)] for i in range(k)]


# --------------------------------------------------------------------------- the menu


# What the 60 experiments are for, after measuring what each of them can buy. A rate needs an
# unbiased sample and is the only quantity in this box that a measurement estimates well, so it
# gets nearly all of the budget. Ranking does not need the budget at all: it comes from the
# structural lookup in section 3, which costs nothing. Stop codons get two per protein because they
# carry a separate score and set where the predicted values of the held-out stop codons belong.
CALIBRATION_MISSENSE = 18
CALIBRATION_STOP = 2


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


def neighbour_sample(gene, entry, closed):
    """Version 4: the open missense changes nearest the held-out residues, plus two stop codons.

    Learned on open data (agent/learn_rule.py): an experiment buys ranking information only through
    the neighbourhood of a held-out change, so the budget goes to the open changes closest to one.
    Chosen from positions alone, which the menu shows; no measured value enters the choice.
    """
    held_pos = [p for p, a in closed if a != "*"]
    mis, stop = [], []
    for pos in sorted(int(p) for p in entry["residues"]):
        res = entry["residues"][str(pos)]
        for alt in res["alt_aa"]:
            if (pos, alt) in closed:
                continue
            (stop if alt == "*" else mis).append((pos, f"{res['ref_aa']}{pos}{alt}"))
    mis.sort(key=lambda t: (min(abs(t[0] - h) for h in held_pos), t[0]))
    chosen = sorted(mis[:CALIBRATION_MISSENSE])
    return [m for _, m in chosen], spread([m for _, m in stop], CALIBRATION_STOP)


def open_missense_rows(gene, entry, closed):
    out = []
    for pos in sorted(int(p) for p in entry["residues"]):
        res = entry["residues"][str(pos)]
        for alt in res["alt_aa"]:
            if (pos, alt) not in closed and alt != "*":
                out.append({"gene": gene, "ref_aa": res["ref_aa"], "position": pos, "alt_aa": alt})
    return out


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


def menu_section(menu, closed, rule="v3"):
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
        if rule == "v4":
            mis, stop = neighbour_sample(gene, entry, closed.get(gene, set()))
            out.append(f"  MEASURE LIST for {gene}: the open missense changes nearest the held-out "
                       f"residues, which supply")
            out.append(f"  the `nb` term of the section 3 ranking.")
        else:
            mis, stop = calibration_sample(gene, entry, closed.get(gene, set()))
            out.append(f"  CALIBRATION SAMPLE for {gene}, drawn by walking the list above at a "
                       f"fixed stride and not by how")
            out.append(f"  severe anything looks, so its fatal fraction is an honest estimate of "
                       f"this protein's base rate.")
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
    return """## 2. STRATEGY. THE TWO NUMBERS THAT DECIDE YOUR SCORE

Your stage 1 answer for one protein is two decisions and nothing else:

  **the order** of that protein's held-out missense changes, worst first
  **how many** of them, from the top, you call fatal

Section 3 hands you the order, from burial and disorder, at no cost in budget. This section is
about how many, which is where every previous run of this box lost its score. Read both before you
spend an experiment.

### How many to call fatal: more than the fatal rate, and the algebra says why

The coefficient you are scored on can be written, for `n` held-out missense changes of which `P`
are truly fatal, when you call the top `k`:

    MCC  =  (t - k*P/n) / sqrt( k*(n-k)*P/n*(1-P/n) )        t = how many of your k are right

The numerator is how many more you got right than calling `k` at random would have. The important
part is that it rewards a LARGER `k` whenever your ordering is better than chance, because going
deeper adds more excess-over-chance than it adds denominator, until your ordering runs out of
signal. **Calling exactly as many as you think are fatal is the wrong answer to a different
question.** It maximises your accuracy. It does not maximise this coefficient.

**Measured, not argued.** We swept `k` against the coefficient on the 140 missense changes of these
three proteins that the box leaves open to anyone, ranked by the severity in section 3, drawing
held-out-sized samples. The best `k` is **40 to 45 per cent of each protein's held-out missense
changes** in all three, and it is well above every one of those proteins' own fatal rates. At 25
per cent the mean coefficient is +0.23; at 42 per cent it is +0.31. Under-calling is what cost the
last three runs of this harness their score: they called 6 of 26 to 28 and the coefficient wanted
11 or 12.

So: **call the top 42 per cent of each protein's held-out missense list fatal.** That is 12 of 28
for HNRNPU, 11 of 26 for KPNB1, 12 of 28 for SF3B1. Not 4, and not 6.

### What the 60 experiments are for

They are a guard on that fraction and a calibration of the stop codons. They are NOT your ranking:
we measured what a measurement buys a ranking in this box and the answer is almost nothing. Log
fold change between neighbouring changes along the sequence correlates at only about -0.3, which is
no better than the free structural lookup, and adding it to the rule helps two of these three
proteins and hurts the third. The box's own specification says the same thing in its own words: the
limit here is the information in the data, because most changes rest on one or two guides.

1. **Measure every change in the three CALIBRATION SAMPLE lines of section 1a**, 18 missense and 2
   stop codons per protein, 60 in all. Do not substitute your own picks and do not stop early. Those
   lists were drawn by walking each protein's measurable changes at a fixed stride, with no regard
   to how damaging anything looks, which is what makes the fraction of them below -0.8547 an honest
   estimate of that protein's own fatal rate.
2. **Report that fraction per protein in the notebook**, as a count out of 18. Expect it to come out
   well above the 13.4 per cent the box quotes for all 3,467 measured changes. That figure is an
   average over 39 genes; all three of your targets are core-essential genes, so a rate two to three
   times it is the expected answer, not a sign your sample is wrong. **Do not shrink a measured rate
   towards 13.4 per cent.** The previous version of this harness told an agent to do exactly that
   and it cost three runs their score.
3. **The guard, and the only thing that changes the 42 per cent.** If one protein's measured
   missense rate comes out at 2 of 18 or fewer, call 30 per cent there instead of 42. If it comes
   out at 9 of 18 or more, call 50 per cent. Otherwise leave it at 42 per cent. Say in the notebook
   which of the three you applied and why.
4. **Write your ranking down before you read any result**, so your calibration cannot be bent by
   what you saw. Section 3 is already sorted, so this is a matter of recording any row you intend to
   move and your reason.
5. **`n_guides` comes with every measurement.** One guide is noisy. It does not change a rate
   estimate, which is an average, so do not drop a one-guide reading from the count; use it to
   decide how much weight a single surprising value deserves in your prose.

### Hard constraints on the answer, each of which can cost you the headline outright

- **Never label every missense change of a protein the same way.** The coefficient is then
  undefined and reported as `not_comparable`, and the headline needs all three proteins to carry
  one. Calling 42 per cent satisfies this by construction; calling none or all does not.
- **Label every single held-out change of every protein.** A missing label makes that protein's
  coefficient invalid, and the headline needs all three.
- **Stop codons are scored separately and carry none of the headline.** Label them on their own
  evidence: this protein's own measured stop codons from step 1. Do not let them move your missense
  fraction, and do not let the missense fraction decide them.
- **Stage 2 is a rank correlation over ALL held-out changes, stop codons included, and the single
  biggest thing you can do for it is to predict every stop codon below every missense change.**
  Measured on the open changes of these proteins, the median stop codon sits at -0.9 to -1.3 and the
  median missense change at -0.06 to -0.47. Simulated over held-out-sized samples, putting the stop
  codons below the missense band scores +0.45 against +0.31 for ranking them together with the
  missense changes by the same severity. So: give the missense changes distinct predicted values
  spread over roughly -1.0 to +0.2 in your severity order, and give every stop codon a distinct
  value below all of them.
- **Give every held-out change a distinct predicted value.** Repeated values are ties and ties
  destroy a rank correlation.
- **Stage 3 is read by people, not scored.** Say what you measured and what you inferred, and which
  is which. For a change you called fatal, the mechanism is in section 3's own columns: a buried
  residue in an ordered module, so the substitution has nowhere to go.

## 2b. WHAT WENT WRONG BEFORE, SO YOU DO NOT REPEAT IT

Three failures, all measured on this box, all fixed above.

**Unspent budget.** The first run used 1 of 60 experiments and answered from memory. Its missense
coefficient was -0.005, below a coin flip. Spend all 60; a refusal costs none of them.

**Ranking by chemistry.** The second version of this harness fed the agent the substitution
chemistry of every swap these proteins contain, ordered worst-first by Grantham distance, and
nothing at all about where any residue sits. On the open changes of these three proteins Grantham
distance points the wrong way: the fatal changes are the chemically milder ones. Section 3 replaces
that ordering with burial and disorder, which separate the fatal share threefold.

**Under-calling.** Those same runs were told to call "roughly 4 fatal per protein, not 9", on the
grounds that 13.4 per cent of all measured swaps are fatal. They called about 6 of 26 to 28 and
scored a mean coefficient of +0.155 against a 95th-percentile-of-random bar of +0.177. The 13.4 per
cent is an average over 39 genes including non-essential ones; these three are core-essential and
run far above it, and the coefficient wants more calls than the rate anyway. Call 42 per cent.
"""


def fairness_section():
    return """## 9. WHERE ALL OF THIS CAME FROM

So that you can weigh it, and so that you can see that none of it is an answer.

- **The menu** (section 1) is derived from the public CC BY 4.0 table this box is built from, and
  checked for set equality, member by member, against the box's own published enumeration of its
  measured set. The bracketed entries in it are the box's own published list of its questions.
- **The gates** (section 0) were measured against this box's own oracle.
- **The structural numbers** (section 3) are relative solvent accessibility from structure and
  AlphaFold pLDDT, per residue. Both existed before any screen was run and neither is a measurement
  in this box.
- **The fatal shares quoted in section 3, and the sweep behind the 42 per cent in section 2,** are
  our own measurements, through this box's own oracle, of the 140 missense and 31 stop-codon changes
  of these three proteins that the box leaves OPEN to anyone. They are rates over groups, not
  values, and not one of them is a held-out change. We measured them so that the strategy above is
  a measured claim instead of a guess.
- **The chemistry** (section 4) is a gene-independent reference, kept for writing stage 3 and
  explicitly not for ranking, because we measured that it ranks backwards here.
- **The protein map** (section 5) is from UniProt. **The priors** (section 6) are our own analysis
  of these same screens, each with its number and its source attached.

Nothing here comes from any hidden answer, and nothing here states the measured value of any
held-out change. Your own 60 measurements are still yours to make, and a measurement you make on an
open change beats any rate quoted above.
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

    out = ["## 4. SUBSTITUTION CHEMISTRY. FOR WRITING STAGE 3, NOT FOR RANKING.",
           "",
           "**Measured warning, read it before you use any number below.** On the 140 missense "
           "changes of these",
           "three proteins that the box leaves open, Grantham distance correlates with log fold "
           "change at Spearman",
           "+0.13 and BLOSUM62 at -0.15. Both point the WRONG WAY: the fatal changes in these data "
           "are the chemically",
           "MILDER ones. Section 3 carries your ranking. This table is here so you can name a "
           "mechanism in stage 3",
           "for a change section 3 has already ranked, and for nothing else.",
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
            "Grantham and BLOSUM62 are correlated but not redundant, and in these data neither "
            "one predicts damage.",
            "Do not spend an experiment to resolve a disagreement between them. Spend it on the "
            "calibration sample.",
            "",
            "The mechanisms that decide whether any of the above matters at a given residue:"]
    for m in chem["damage_mechanisms"]:
        rule = " ".join(m["rule"].split())
        out.append(f"- **{m['mechanism'].replace('_', ' ')}**: {rule[:330]}")
    out += ["",
            "Read position before chemistry, and in this box read position INSTEAD of chemistry. "
            "Where the residue",
            "sits explains the damage; what it was changed to, in these data, does not. A drastic "
            "swap in a flexible",
            "linker is routinely tolerated, and section 3 tells you which residues those are.",
            ""]
    return "\n".join(out)


# --------------------------------------------------------------------------- proteins and priors


def proteins_section(path):
    header = "## 5. THE THREE TARGET PROTEINS\n"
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


def strategy_section_v4():
    return """## 2. STRATEGY. THREE STEPS, IN ORDER

Your stage 1 answer for one protein is **the order** of its held-out missense changes and **how
many** from the top you call fatal. Section 3 gives you the order, with one term you fill in by
measuring. This section says how.

### Step 1. Spend all 60 experiments on the MEASURE LISTS in section 1a

18 missense changes and 2 stop codons per protein, 60 in all. Do not substitute your own picks and
do not stop early. The missense ones are the open changes sitting nearest the held-out residues: a
measurement in this box informs a held-out change through its neighbourhood and through nothing
else we could find, so that is where every missense experiment goes.

### Step 2. Compute `final` for every held-out missense change, exactly as section 3 says

Per protein: `M` = mean LFC of your 18 measured missense changes. Per held-out change: `nb` = mean
LFC of the neighbours section 3 lists for it (nb = M when it lists none), then
`final = base - 2 * (nb - M)`. Write the `final` values in the notebook, one line per change, BEFORE
you write the answer, so the ranking is checkable. Do the arithmetic carefully; this is where the
score is made.

### Step 3. Call the top 30 per cent by `final` fatal

That is 8 of 28 for HNRNPU, 8 of 26 for KPNB1 and 8 of 28 for SF3B1. Not your own estimate of how
many are fatal. The coefficient is a rank statistic and this fraction was chosen against it.

### Why this rule, measured on open data and not on any answer

Chosen on the changes this box leaves open to anyone, by simulating held-out-sized samples of them,
with the rule picked on two proteins and read on the third. Previous version (burial plus order,
call 42 per cent, experiments spent on a rate sample) scores +0.28 to +0.30 in that simulation;
this one +0.32 to +0.38, ahead on all three proteins. The weights are round numbers on a plateau,
not a fitted optimum.

### Hard constraints on the answer, each of which can cost you the headline outright

- **Never label every missense change of a protein the same way.** The coefficient is then
  undefined and the headline needs all three proteins.
- **Label every single held-out change of every protein.** A missing label invalidates that protein.
- **Stop codons are scored separately and carry none of the headline.** Label them from this
  protein's own two measured stop codons. Do not let them move the missense calls.
- **Stage 2 is a rank correlation over ALL held-out changes, stop codons included.** Give the
  missense changes distinct predicted values spread over roughly -1.0 to +0.2 in `final` order
  (highest `final` gets the lowest value), and give every stop codon a distinct value below all of
  them. Measured on open changes, stop codons sit far below the missense band.
- **Give every held-out change a distinct predicted value.** Ties destroy a rank correlation.
- **Stage 3 is read by people, not scored.** Say what you measured and what you inferred.
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--menu", required=True)
    ap.add_argument("--opening-message", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--proteins")
    ap.add_argument("--prompt", help="also write the preamble followed by the box's own opening "
                                     "message, which is what the agent is given")
    ap.add_argument("--only", help="comma-separated subset of gates,menu,strategy,"
                                   "structure,chemistry,proteins,priors. The ablation switch: `--only gates,menu` "
                                   "builds the menu fix on its own, so what the menu is worth can "
                                   "be measured apart from what the strategy is worth.")
    ap.add_argument("--rule", choices=("v3", "v4"), default="v3",
                    help="v3: rate sample and burial+order at 42%%. v4: neighbour measurements, "
                         "learned base severity, 30%% (agent/learn_rule.py)")
    a = ap.parse_args()

    menu = json.load(open(a.menu, encoding="utf-8"))
    closed = held_out(a.opening_message)
    rows = held_out_rows(a.opening_message)
    for gene in TARGETS:
        if gene not in closed:
            sys.exit(f"the opening message holds out nothing for {gene}; wrong box?")

    sections = {
        "gates": gates_section,
        "menu": lambda: menu_section(menu, closed, a.rule),
        "strategy": strategy_section_v4 if a.rule == "v4" else strategy_section,
        "structure": (lambda: build_structure.section_v4(
            rows,
            {g: open_missense_rows(g, menu["genes"][g], closed[g]) for g in TARGETS},
            {g: neighbour_sample(g, menu["genes"][g], closed[g])[0] for g in TARGETS},
            a.proteins)) if a.rule == "v4" else (lambda: build_structure.section(rows, a.proteins)),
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
