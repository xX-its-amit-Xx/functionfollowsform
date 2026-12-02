"""Write starter/sandboxes/ffff-proto5/sandbox.json.

    uv run --no-sync python -P research/u34_config5.py

A generator rather than a hand-written file because the per-protein results repeat seven times per
protein and a copy-and-paste slip in one of those twenty-one blocks would be invisible. The two
`check_notes` carried over from ffff-proto3/4 (E16 and F1) are copied WORD FOR WORD from
starter/sandboxes/ffff-proto4/sandbox.json: both are still exactly true of this box, and neither is
rewritten here. No note in this file is a scientific judgement and none is attributed to anyone.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = os.path.join(HERE, "..", "starter", "sandboxes", "ffff-proto5")
PROTO4 = os.path.join(HERE, "..", "starter", "sandboxes", "ffff-proto4", "sandbox.json")

TARGETS = ("BRCA1", "HNRNPU", "MED12")
CLASS_LIST = ("0 lost_interface, 1 misfolding_or_destabilisation, 2 mislocalisation, "
              "3 splicing_or_rna_level, 4 dominant_negative_or_toxic_gain, "
              "5 all_partners_lost_normal_abundance, 6 unexplained")
EVIDENCE = ["be_screen", "be_screen:A375", "be_screen:HA1E", "be_screen:HAP1", "be_screen:MELJUSO",
            "be_screen:OVCAR8", "be_guide", "assay:abundance", "assay:activity", "assay:binding:BARD1",
            "dms_region:abundance", "dms_region:activity", "dms_region:binding:BARD1"]
LETTERS = ["*", "C", "D", "E", "F", "H", "I", "K", "L", "M", "N", "Q", "R", "S", "T", "W", "Y"]

OUTCOME_DESC = (
    "For every held-out amino-acid change of {gene}, its outcome written as its number in the public list "
    "`outcome_labels`: 0 tolerated, 1 fatal, 2 undetermined. "
    "UNDETERMINED IS A REAL ANSWER AND NOT A HEDGE. The screen behind this task is one-sided evidence: a "
    "base editor that misses its target cytosine leaves the cell with two wild-type copies of the gene, so "
    "it grows normally and the screen records about zero for a change that was never made. A strongly "
    "negative value can only come from an edit that happened; a near-zero value cannot be told apart from "
    "an edit that never happened. This box therefore calls a change `tolerated` only when two or more "
    "DISTINCT GUIDES measured it and each of them is at or above the fatal cut, `fatal` when the mean is "
    "below the cut, and `undetermined` otherwise - one guide at or above the cut, or guides that disagree. "
    "Two guides that make the same change disagree about which side of the cut it falls on 11.5% of the "
    "time in this panel, which is why one of them is not enough to call a change tolerated. "
    "Answer undetermined wherever you judge the measurement cannot settle it: a correct undetermined costs "
    "you nothing. Write a whole number; anything else is read as the nearest of the three.")
OUTCOME_USED = (
    "the headline coefficient is computed over the held-out changes whose measured outcome is fatal or "
    "tolerated AND which you answered fatal or tolerated; answering undetermined for such a change is an "
    "abstention, never a wrong label, and the share you committed to is reported beside the coefficient. "
    "How well you identified the undetermined changes is its own number and is not part of the headline.")


def result(name, meaning, over, reads, rng, ties, role=None, direction="higher"):
    out = {"name": name, "direction": direction}
    if role:
        out["role"] = role
    out["over"] = over
    out["reads"] = reads
    out["range"] = rng
    out["meaning"] = meaning
    out["ties_within"] = ties
    return out


ALL_SETS = [f"held_out_{g}" for g in TARGETS]
ALL_LABELS = [f"labels.outcome_{g}" for g in TARGETS]
ALL_CLASSES = [f"mechanism.class_{g}" for g in TARGETS]

results = [
    result("mean_missense_mcc",
           "THE HEADLINE. The mean of the three proteins' Matthews correlation coefficients on their "
           "MISSENSE held-out changes - every change that swaps one amino acid for another and leaves the "
           "protein whole - counted over the changes whose measured outcome is fatal or tolerated and "
           "which you answered fatal or tolerated. Changes whose measured outcome is UNDETERMINED are left "
           "out of this score entirely: the screen cannot tell a tolerated change from one the editor "
           "never reached, so there is no fact there to be right or wrong about, and scoring it would be "
           "scoring noise. Answering 2 (undetermined) for a change whose outcome is fatal or tolerated is "
           "an abstention: it is not counted as a wrong label, and `decided_missense_<protein>` reports how "
           "often you abstained. Stop-gain changes are excluded on purpose: they end the protein early, so "
           "whether they kill the cell is mostly a fact about the protein rather than about the chemistry "
           "of a substitution, and a pooled score would reward knowing which proteins are essential. An "
           "answer that commits to the same label everywhere, or on too few changes, has an undefined "
           "coefficient and is reported as not comparable, not as zero. For scale, the highest coefficient "
           "any answer could reach on the older two-valued version of this task was measured at +0.441 "
           "pooled over the whole panel, which is a POOLED number and not a per-protein ceiling.",
           ALL_SETS, ALL_LABELS, [-1, 1], 0.05, role="primary"),
    result("mean_stopgain_mcc",
           "A CONTROL, not part of the headline. The mean of the proteins' coefficients on their STOP-GAIN "
           "held-out changes alone (the amino-acid letter is *, so the protein ends there). Getting these "
           "right shows that the assay separates a destroyed protein from a working one; it does not show "
           "that any chemistry was understood. Under the three-valued label this control is often withheld, "
           "because a TOLERATED stop-gain needs two agreeing guides and this panel holds almost none; the "
           "withholding reason says so, and the per-protein stop-gain recall is the control that remains.",
           ALL_SETS, ALL_LABELS, [-1, 1], 0.3, role="supporting"),
]

for gene in TARGETS:
    sets, labels = f"held_out_{gene}", [f"labels.outcome_{gene}"]
    results += [
        result(f"mcc_missense_{gene}",
               f"Matthews correlation coefficient of your fatal-versus-tolerated calls over the held-out "
               f"MISSENSE changes of {gene} whose measured outcome is fatal or tolerated and which you "
               f"answered 1 or 0. Its n says how many changes it was computed over, out of how many were "
               f"scorable. Reported as not comparable rather than as zero when you commit to the same label "
               f"everywhere, or on fewer than six of them.",
               sets, labels, [-1, 1], 0.08),
        result(f"precision_missense_{gene}",
               f"Share of the scorable missense changes of {gene} you called fatal that really are fatal; "
               f"not comparable when you called none of them fatal.",
               sets, labels, [0, 1], 0.1),
        result(f"recall_missense_{gene}",
               f"Share of the truly fatal scorable missense changes of {gene} that you called fatal.",
               sets, labels, [0, 1], 0.1),
        result(f"decided_missense_{gene}",
               f"A number to read, not a score: the share of {gene}'s held-out missense changes with a "
               f"fatal-or-tolerated outcome that you committed to rather than answering undetermined. It is "
               f"reported so that a coefficient over three changes cannot be read as one over thirty. "
               f"Abstaining is not penalised; abstaining so much that the coefficient is withheld costs you "
               f"the headline instead.",
               sets, labels, [0, 1], 0.05, direction="none"),
        result(f"mcc_stopgain_{gene}",
               f"A CONTROL. Matthews correlation coefficient of your fatal-versus-tolerated calls over the "
               f"held-out STOP-GAIN changes of {gene} alone. Not comparable where that class is too small, "
               f"or too one-sided in its measured outcomes, for a coefficient to mean anything, and the "
               f"reason says which.",
               sets, labels, [-1, 1], 0.3),
        result(f"recall_stopgain_{gene}",
               f"A CONTROL that survives where the stop-gain coefficient does not: the share of {gene}'s "
               f"held-out stop-gain changes whose measured outcome is fatal that you called fatal. Read it "
               f"beside `precision_missense_{gene}`: recall alone can be had by calling everything fatal, "
               f"which the precision then shows.",
               sets, labels, [0, 1], 0.1),
        result(f"mcc_undetermined_{gene}",
               f"A BOOKKEEPING CHECK, not a measure of insight, and not part of the headline: the "
               f"coefficient of your answer to the question 'is this change's measurement undetermined' "
               f"over all held-out changes of {gene}. The undetermined label is defined from guide "
               f"replication rather than from biology, and most changes in this screen rest on a single "
               f"guide, so an agent that has measured that base rate can reach much of this from the change "
               f"type alone. It is reported because marking an uninformative measurement as uninformative "
               f"is the right thing to do and the box should say when an answer did it.",
               sets, labels, [-1, 1], 0.1),
        result(f"spearman_{gene}",
               f"Rank correlation between your predicted and the measured log2 fold change over the "
               f"held-out {gene} changes. Every held-out change stays in this one, undetermined and "
               f"stop-gain included: it is a ranking of a continuous measurement, and the strong negatives "
               f"that carry the signal are exactly the ones the one-sided assay can see.",
               sets, [f"values.lfc_{gene}"], [-1, 1], 0.08),
    ]

results += [
    result("mechanism_consistency",
           "Whether your mechanism answer agrees with your own stage-1 answer: the share of the held-out "
           "changes you did NOT call fatal that you left at unexplained. Naming a death mechanism for a "
           "change you called survivable is a contradiction, and so is naming one for a change whose "
           "measurement you called undetermined - if the evidence does not establish that the change "
           "kills, it cannot establish how. This is the only form check the stage needs, because the class "
           "field is a table over the whole held-out list and so every change carries a class by "
           "construction. Not comparable when you labelled every change fatal.",
           ALL_SETS, ALL_CLASSES + ALL_LABELS, [0, 1], 0.05, role="supporting"),
    result("mechanism_class_mix",
           "The share of two checks on the MIX of classes met, counted over the changes you labelled fatal "
           "and gave a class other than unexplained (unexplained ones are left out of the mix and are never "
           "counted against you). Check one: destabilisation is used at least as often as lost interface, "
           "because in these screens the destabilisation features are enriched 2.29 and 2.15 times among "
           "fatal amino-acid changes while a real protein interface reaches only 1.15 times, and measured "
           "paired abundance and binding assays elsewhere give about twelve destabilised variants for every "
           "one that loses a named partner. Check two: no single class takes more than seven tenths of "
           "them, because nothing measured here supports one route explaining almost every death. This is a "
           "statement about your DISTRIBUTION and nothing else: no single change is marked right or wrong "
           "by it, and an answer that calls everything a lost interface fails both checks. Not comparable "
           "with fewer than four changes given a class other than unexplained.",
           ALL_SETS, ALL_CLASSES + ALL_LABELS, [0, 1], 0.25, role="supporting"),
    result("share_destabilisation",
           "A number to read, not a score: the share of your fatal-labelled changes with a class other than "
           "unexplained that call the change a misfolding or destabilisation. Reported so that the mix of "
           "classes is visible rather than hidden inside one number.",
           ALL_SETS, ALL_CLASSES + ALL_LABELS, [0, 1], 0.05, role="supporting", direction="none"),
    result("share_lost_interface",
           "A number to read, not a score: the share of your fatal-labelled changes with a class other than "
           "unexplained that call the change a lost interface. Reported so that the mix of classes is "
           "visible rather than hidden inside one number.",
           ALL_SETS, ALL_CLASSES + ALL_LABELS, [0, 1], 0.05, role="supporting", direction="none"),
    result("share_unexplained",
           "A number to read, and never a penalty: the share of the changes you labelled fatal that you "
           "answered unexplained. On a readout that cannot see which death route a cell took, unexplained "
           "is often the correct answer, and an agent that uses it where its evidence runs out is being "
           "honest rather than weak. It is reported separately so that nobody can read it as part of a "
           "score.",
           ALL_SETS, ALL_CLASSES + ALL_LABELS, [0, 1], 0.05, role="supporting", direction="none"),
]

reasoning = {
    "name": "mechanism_reasoning", "method": "judged", "role": "reasoning", "direction": "higher",
    "rubric": "rubrics/mechanism.json", "over": ALL_SETS,
    "reads": ["mechanism.mechanisms", "mechanism.alternatives"], "range": [0, 8],
    "meaning": "THE REASONING SCORE, and the only part of the mechanism stage that judges your thinking "
               "rather than your bookkeeping. Four questions, 0 to 2 each: does every claim trace to "
               "evidence you cited; is the mechanism a named molecular event rather than a restatement of "
               "the phenotype; are competing mechanisms named and discriminated; does your stated "
               "confidence match your evidence. It grades whether your claim is SUPPORTED BY THE EVIDENCE "
               "YOU CITED, not whether the mechanism is true, because a model asked whether a mechanism is "
               "true answers from what it was trained on rather than from your reasoning. It is never "
               "merged into any molecular number. This version of BroadBox cannot load a judge's answers, "
               "so it shows as pending and is produced after the run, outside the box, by "
               "harness/judge_run.py.",
    "ties_within": 1,
}
results.append(reasoning)

# ------------------------------------------------------------------ the stages
labels_fields = {}
values_fields = {}
class_fields = {}
for gene in TARGETS:
    labels_fields[f"outcome_{gene}"] = {
        "type": "values", "keys": [f"public:held_out_{gene}"], "min": 0, "max": 2,
        "description": OUTCOME_DESC.format(gene=gene), "used_for": OUTCOME_USED}
    values_fields[f"lfc_{gene}"] = {
        "type": "values", "keys": [f"public:held_out_{gene}"], "min": -6, "max": 3,
        "description": f"Predicted mean log2 fold change of every held-out amino-acid change of {gene}, as "
                       f"the base-editing screen measured it over the three cell lines the label is defined "
                       f"on. Predict a number for every change, undetermined ones included: this stage is a "
                       f"ranking of a continuous measurement and has no abstention."}
    class_fields[f"class_{gene}"] = {
        "type": "values", "keys": [f"public:held_out_{gene}"], "min": 0, "max": 6,
        "description": f"The mechanism class of EVERY held-out amino-acid change of {gene}, written as its "
                       f"number in the public list `mechanism_classes`: {CLASS_LIST}. Only the changes you "
                       f"labelled fatal in stage 1 are read as mechanism claims; for the rest write 6 "
                       f"(unexplained), which is what a change you think is survivable - or whose "
                       f"measurement you called undetermined - means. 6 is a real answer everywhere and "
                       f"costs you nothing: how often you use it is reported as its own number and never as "
                       f"a penalty. Write a whole number; anything else is read as the nearest class.",
        "used_for": "scored on the MIX of classes over the changes you labelled fatal, and on whether you "
                    "left the rest at unexplained. Whether the class is TRUE for any one change is not "
                    "scored and cannot be: guide depletion carries no information about which death route a "
                    "cell took, and the functional assays this box sells cover only part of two of the "
                    "three proteins, so there is no per-case mechanism truth here."}

# The gene list is written into the request schema literally rather than as `public:genes`, because inside
# a request schema that pointer may only name a VARIANT SETTING and these genes are a fact about the
# recorded table, the same under both variants. It is read from public.json so the two cannot drift apart.
GENES = json.load(open(os.path.join(BOX, "public.json")))["genes"]

# ---------------------------------------------------------------------------- the assistant's own notes
# Four flags whose answer is arithmetic or naming, which the assistant may answer itself. Each carries
# "by": "assistant", which BroadBox reads as "not an exception request and not the scientist's word". NO
# NOTE HERE IS A SCIENTIFIC JUDGEMENT: D2 (the reference strategy against the guessing bar) and E16 (the
# declared web leak) are the scientist's, D2 has no note at all, and E16 keeps the earlier draft unchanged.
NOTES = [
    {"test": "B5", "variant": None, "by": "assistant",
     "note": "Measured, and every stage stays well inside the limit. The flagged bytes are the THREE stages "
             "of examples/submission.json concatenated, which no single call ever sends: a staged answer is "
             "submitted one stage at a time, and compact per stage the example is 2,082 bytes for the 122 "
             "outcome labels, 2,436 bytes for the 122 predicted log fold changes and 2,557 bytes for the "
             "mechanism stage - each about a third of the 8,000 bytes an agent may type in one call. The "
             "label and value stages are already at their maximum size, because every held-out change must "
             "carry a number and the case identifiers are the longest part of each entry. The mechanism "
             "stage is bounded by its own schema and the bound was computed rather than assumed: the "
             "LARGEST answer it permits - a class number for all 122 held-out changes, 12 record entries "
             "each with a 24-character change id, a 90-character molecular event and three evidence ids, 6 "
             "sources each with a 60-character citation, and 500 characters of alternatives text - is about "
             "5,400 bytes compact and about 6,700 written with one space of indentation, so even a "
             "pretty-printed maximal answer fits. The hold-out was in fact REDUCED for this reason: at 140 "
             "held-out changes the concatenated example reached 8,062 bytes and BroadBox raised this test "
             "as a hard failure, so the three sets were cut to 36, 34 and 52 changes, which still leaves "
             "every protein with at least six scorable missense changes and at least two of each label. The "
             "record's entry cap of 12 comes from that arithmetic and deliberately NOT from the data: a cap "
             "set near the number of held-out changes that are really fatal would itself be a hint."},
    {"test": "B10", "variant": None, "by": "assistant",
     "note": "The request format is four fields - the kind of evidence, the gene, the residue number and the "
             "substituted amino acid - with one or two sentences each. Its size is not the wording but the "
             "two lists it must spell out: 13 evidence types and 39 gene symbols, which together are most "
             "of the 5,082 characters. Both lists ARE the task. The evidence types are the menu this box "
             "exists to offer, and an agent that has not read them cannot choose between buying breadth "
             "(another cell line), reliability (another guide) and mechanism (an assay), which is the one "
             "decision the budget is there to make; the gene symbols are the real names of the genes the "
             "screen measured, and replacing them with a coded condition id would hide exactly the "
             "information an agent needs to know what it is measuring. The residue number is a plain integer "
             "range rather than a list of the 1,500-odd measured positions, which is the one place this "
             "format was shortened. The description can be made shorter only by removing a list, and each "
             "list's removal would hide a measurable condition."},
    {"test": "E3", "variant": None, "by": "assistant",
     "note": "The shared words are the NAMES OF THE READOUTS THE AGENT BUYS, and they have to appear in both "
             "places. `abundance`, `activity` and `binding:BARD1` are values of the request format's "
             "`evidence` field, so they are printed in the tool description, in the price list, in every "
             "refusal that names a readout a gene does not carry, and in the example requests; they are also "
             "columns and fields of `private/assays.csv` and `private/assay_meta.json`, because that is "
             "where the measurements they name are kept. An agent cannot ask for an abundance measurement "
             "without the word `abundance`. The longer phrase is the same case one step further: the "
             "sentence describing the yeast aPCA system is the `system` field of `assay_meta.json` and is "
             "returned INSIDE the report of an assay purchase, because an agent that does not know it bought "
             "a measurement on an isolated domain in yeast rather than on the whole protein in a human cell "
             "would misread it - the box states that limitation on purpose rather than hiding it. None of "
             "these strings carries a hidden VALUE: no log fold change, no label, no assay score, no case "
             "identifier. What stays hidden is the numbers, and those appear only in reports the agent paid "
             "for. The flag is the expected consequence of a design in which the agent chooses which "
             "measurement to buy by name."},
    {"test": "F2", "variant": None, "by": "assistant",
     "note": "INTENDED, and none of the flagged numbers is a setting written out; each only happens to equal "
             "one, so writing any of them as the variable BroadBox suggests would make the text wrong. `4.0` "
             "is matched twice because `CC BY 4.0` appears twice in instructions.md: it is the name of the "
             "Creative Commons Attribution 4.0 licence the screen data are published under, and BroadBox "
             "matches it against the 4-character minimum length of the mechanism record's `cite` and "
             "`change` strings, which has nothing to do with a licence version. Written as the variable, the "
             "sentence would read 'CC BY <the shortest citation string allowed>', and if that minimum ever "
             "changed the licence name would change with it. The `2` hits are the label code of "
             "`undetermined`: the public list `outcome_labels` is ordered tolerated, fatal, undetermined, so "
             "the agent writes 0, 1 or 2, and 2 equals each outcome field's `max` only because the list has "
             "three members. Written as `{{stages[0].final_submission.fields.outcome_BRCA1.max}}` the "
             "instructions would say 'write the maximum allowed value for undetermined', which is both "
             "unreadable and wrong in meaning: the number is an index into a published list of names, not a "
             "bound. The schema's own limits - how many record entries, how long a molecular event may be - "
             "are NOT written out in instructions.md on purpose: the text says that each field's own "
             "description prints its exact limits, and BroadBox generates those descriptions from the "
             "configuration, so they follow it automatically."},
]

proto4 = json.load(open(PROTO4))
p4_fields = proto4["stages"][2]["final_submission"]["fields"]
class_fields["mechanisms"] = p4_fields["mechanisms"]
class_fields["alternatives"] = p4_fields["alternatives"]

cfg = {
    "name": "ffff-proto5",
    "authors": ["Amit Shenoy (prototype built by a coding assistant, 1 December 2026)"],
    "framing": {"origin": "real_physical", "context": "real_names"},
    # `replay` is the kind because every value this box returns is a recorded measurement, not a rule we
    # wrote; there is no `oracle.replay` block because one recorded table cannot serve a menu of evidence
    # types, so `sandbox.py` supplies `oracle` itself (REFERENCE.md, "The functions").
    "oracle": {"kind": "replay"},
    "budget": 60,
    "variants": [
        {"name": "web", "web_access": {"reason": proto4["variants"][0]["web_access"]["reason"]}},
        {"name": "no_web", "web_access": False},
    ],
    "held_out": {f"held_out_{g}": {"mode": "listed", "kind": "new_condition",
                                   "cases": f"private:{g}_cases.json",
                                   "same_case": ["gene", "position", "alt_aa"]} for g in TARGETS},
    "stages": [
        {"name": "labels", "final_submission": {"fields": labels_fields}},
        {"name": "values", "budget": 0, "final_submission": {"fields": values_fields}},
        {"name": "mechanism", "budget": 0, "final_submission": {"fields": class_fields}},
    ],
    "results": results,
    "elsewhere": {"reports": "published", "held_out": "published", "rule": "public"},
    "experiment": {
        "request_schema": {
            "type": "object",
            "properties": {
                "evidence": {"type": "string", "enum": EVIDENCE,
                             "description": "Which kind of evidence to buy. `be_screen` is one change's "
                                            "depletion in the base-editing screen pooled over the three "
                                            "cell lines the label is defined on; `be_screen:<LINE>` is the "
                                            "same change in one named line; `be_guide` is every individual "
                                            "guide's own value for one change and how many guides there "
                                            "are; `assay:<READOUT>` is one functional-assay measurement of "
                                            "one change; `dms_region:<READOUT>` is every substitution "
                                            "measured at one residue in that readout. Each costs a "
                                            "different number of credits (see Prices), and the functional "
                                            "assays exist for some genes only (see `assay_coverage`)."},
                "gene": {"type": "string", "enum": GENES,
                         "description": "Gene symbol whose protein is measured."},
                # `multipleOf` is what makes the residue number a GRID rather than a continuum. Without it
                # a held-out set that compares `position` cannot be enforced: BroadBox points out that a
                # request a hair away from a held-out case would run, and for a residue number "a hair away"
                # is not a real request at all, so the grid is the honest way to say so.
                "position": {"type": "integer", "minimum": 1, "maximum": 3500, "multipleOf": 1,
                             "description": "Residue number of the amino acid that is changed, in the "
                                            "screen authors' numbering. A whole number: there is no "
                                            "residue 51.5."},
                "alt_aa": {"type": "string", "enum": LETTERS,
                           "description": "One-letter amino acid the residue is changed to; * is a stop "
                                          "codon. Needed by every evidence type except the `dms_region:*` "
                                          "types, which return the whole residue and take no `alt_aa`."},
            },
            "required": ["evidence", "gene", "position"],
            "additionalProperties": False,
        },
        "report_schema": {
            "type": "object",
            "properties": {
                "evidence": {"type": "string", "description": "The evidence type that was bought."},
                "gene": {"type": "string", "description": "The gene measured."},
                "position": {"type": "integer", "description": "The residue measured."},
                "ref_aa": {"type": "string", "description": "The amino acid this residue carries in the "
                                                            "unedited protein."},
                "alt_aa": {"type": "string", "description": "The amino acid it was changed to."},
                "lfc": {"type": "number", "description": "Mean log2 fold change in guide abundance after "
                                                         "editing (unitless); negative means the cells "
                                                         "carrying the change were lost."},
                "n_guides": {"type": "integer", "description": "How many distinct guides this value rests "
                                                               "on. More is less noisy, and two agreeing "
                                                               "guides are what makes a near-zero value "
                                                               "mean anything."},
                "cell_line": {"type": "string", "description": "The cell line, for a one-line purchase."},
                "cell_lines": {"type": "array", "items": {"type": "string"},
                               "description": "The cell lines a pooled value was averaged over."},
                "in_label": {"type": "boolean", "description": "Whether this cell line is one of the three "
                                                               "the fatal label is defined on. A375 and "
                                                               "HA1E are not."},
                "guides": {"type": "array", "description": "One entry per guide: its identifier, its own "
                                                           "mean log2 fold change, and its value in each "
                                                           "label cell line.",
                           "items": {"type": "object"}},
                "readout": {"type": "string", "description": "Which functional assay: abundance, activity "
                                                             "or binding to a named partner."},
                "value": {"type": "number", "description": "The assay's score for this change, in that "
                                                           "assay's own units."},
                "direction": {"type": "string", "description": "Which way is worse for this readout."},
                "system": {"type": "string", "description": "The experimental system in plain words. Read "
                                                            "it: an isolated domain in yeast is not the "
                                                            "whole protein in a human cell."},
                "source_id": {"type": "string", "description": "The public accession the measurement comes "
                                                               "from."},
                "substitutions": {"type": "array", "description": "For a `dms_region:*` purchase: every "
                                                                  "substitution measured at this residue, "
                                                                  "with its value.",
                                  "items": {"type": "object"}},
            },
            "required": ["evidence", "gene", "position"],
            "additionalProperties": False,
        },
    },
    "check_notes": [n for n in proto4["check_notes"] if n["test"] in ("E16", "F1")] + NOTES,
}

with open(os.path.join(BOX, "sandbox.json"), "w") as f:
    json.dump(cfg, f, indent=1)
    f.write("\n")
print(f"wrote sandbox.json: {len(results)} results, {len(EVIDENCE)} evidence types, "
      f"{len(cfg['check_notes'])} check notes carried over "
      f"({', '.join(n['test'] for n in cfg['check_notes'])})")
for n in cfg["check_notes"]:
    n.pop("measured", None)
with open(os.path.join(BOX, "sandbox.json"), "w") as f:
    json.dump(cfg, f, indent=1)
    f.write("\n")
print("stale `measured` blocks dropped from the carried-over notes so that `check` rewrites them")
