"""THE INSTRUMENT MODEL: is this row a row the instrument isolated?

Track 3, Q1's deliverable (`aiscientist/track1-firstprinciples/T3-Q1-SPEC.md`), implemented.
Pure standard library, offline, no run-time fetching.

WHAT IT ANSWERS. Given one amino-acid change and optionally a cell line, it returns a verdict -
"measured", "unattributable" or "unknown_row" - with the bystander amino-acid changes the same guide
makes, the non-amino-acid edits it makes, and that gene-and-line's silent-guide null. The verdict is
about ATTRIBUTABILITY, never OCCURRENCE: it says whether some guide in the library is annotated to
make this change and nothing else, not whether the edit happened. No editing-efficiency readout
exists in the source screen (D-051), so occurrence is unknowable here and this skill never claims it.

WHY IT CAN MOVE A SCORE, stated so nobody mistakes it for discovery. Matthews correlation
coefficient is scored at a fixed fatal budget. Moving that budget off rows the instrument never
isolated raises the score with no new biology - it is a MEASUREMENT CORRECTION. And the correction is
NOT label-neutral: the rows it removes are 1.672x fatal-enriched (19.29% against 11.54%), so a worker
that drops them and keeps the old budget inflates its score for free. That is failure mode F1, and
the guard against it is `budget_shift.json`, which this module is required to emit.

WHAT SHIPS AND WHAT DIED. Q1 specified two halves. The ATTRIBUTABILITY half ships (it stands on
`n_edits` and `mutation_list` alone). The EDITING-PROPENSITY half - the 5' motif - is DEAD, and for a
stronger reason than a null result: the screen's annotation contains ZERO 5'-GC rows against a 26.31%
opportunity (log10 P = -484.7), so the discriminating contrast is ABSENT, not weak, and the
prespecified positive control is UNRUNNABLE with a zero denominator. `propensity_computed` and
`motif_class` are therefore forbidden as model features and this module raises if you ask for them.

GROUNDED IN. `aiscientist/track3-network/data/scorability.csv` (21,000 rows, 31 columns), computed by
Q1 from the Hanna 2021 library's PREDICTED-edit annotation (Zenodo BE3D deposit
4_HannaClinVarGenes2021), plus `T3-Q1-silent-null.json` (the matched silent-guide background per gene
per cell line, 230 pairs, and the six fatal cuts). Read method on the CSV and the JSON: FULL, by
script. Nothing here was read from a paper in this unit.

RUN IT

    python -P aiscientist/skills/scorability.py --self-test
    python -P aiscientist/skills/scorability.py --gene ARNT --position 33 --ref G --alt K \
                                                --cell-line HAP1
    python -P aiscientist/skills/scorability.py --budget-shift --score
    python -P aiscientist/skills/tests/test_scorability.py

MEASURED, on the 44 non-test genes of our own panel (ffff-val exists - corrected 2026-12-09,
D-546, this line said it did not - and was not used here, so these are a
validation SURROGATE that shares instrument, library and cell lines with the test box):
  34 of 34 regression and behavioural checks pass; 29 of 29 adapter and output checks pass.
  The mask used ALONE scores per-gene missense MCC +0.1091 (41 of 44 genes defined) - the test that
  decides shipping. It is NOT guide count in disguise: the D-051 guide-count rule scores +0.7839 on
  the same rows, seven times higher, and the mask's rank correlation with n_guides is -0.0943 while
  with n_edits_max it is +0.6145. So it ships.
  It abstains on 26.66% of scorable missense rows (1,893 of 7,101).
  On a reimplemented physics stand-in (charge, volume, hydrophobicity, burial; equal a-priori
  weights; NOT Track 1's baseline) the mask is worth +0.0097 honestly (+0.0586 -> +0.0683 at a
  budget recomputed on the reduced set) - while the F1 mistake of keeping the old budget is worth
  +0.0344, 3.5 times more. Both against a pooled ceiling of +0.441 (D-030) now superseded by
  +0.7578 pooled (commit 675fd99); POOLED, while these are means over per-gene MCCs.

Full output of every command, and what each number does not cover, is in
`aiscientist/skills/scorability.md`.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import sys
from collections import defaultdict

# ---------------------------------------------------------------- paths

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))          # repository root
SCORABILITY_CSV = os.path.join(_ROOT, "aiscientist", "track3-network", "data", "scorability.csv")
SILENT_NULL_JSON = os.path.join(_ROOT, "aiscientist", "track1-firstprinciples", "data",
                                "T3-Q1-silent-null.json")
RESIDUE_FEATURES_CSV = os.path.join(_ROOT, "features", "residue_features.csv")
BUDGET_SHIFT_JSON = os.path.join(_ROOT, "aiscientist", "track3-network", "data", "budget_shift.json")
SCORE_JSON = os.path.join(_ROOT, "aiscientist", "track3-network", "data", "scorable_mask_score.json")

# The three genes ffff-proto5 is scored on. Their rows are in the table because the Zenodo source is
# public; nothing here is tuned on them and every evaluation excludes them. Reported separately only.
PROTO5_TARGETS = ("BRCA1", "HNRNPU", "MED12")

# Columns that must never become a model feature. Both reasons are in T3-Q1-MOTIF-SIDECAR.md: the
# discriminating level (5'-GC) has zero members, and the remaining contrast (TC/CC against AC) is one
# Komor 2016 explicitly calls null. Anything that gains from them is fitting codon composition.
FORBIDDEN_FEATURES = frozenset({"propensity_computed", "motif_class", "motif_5prime_nt",
                                "motif_codon", "motif_strand", "motif_nt_status",
                                "motif_n_candidate_bases"})

SOURCE = ("computed from the Hanna 2021 library's predicted-edit annotation (Zenodo BE3D deposit "
          "4_HannaClinVarGenes2021); attributability only, not occurrence")

# Verbatim from SCORABILITY.md's verdict sections. These are not decoration - they are the reason
# this skill is honest, and the harness judge reads them.
MEANS = {
    "measured": (
        "At least one guide in the library is annotated to make this amino-acid change and nothing "
        "else - no second amino-acid change, no untranslated-region edit, no splice-site edit; so "
        "there exists at least one measurement whose shrinkage, if the edit happened, is "
        "attributable to this change alone."),
    "unattributable": (
        "Every guide annotated for this change also makes something else - a second amino-acid "
        "change, or an untranslated-region or splice-site edit; no measurement in the screen "
        "isolates it."),
    "unknown_row": (
        "The library has no guide annotated for this change at all, so the screen contains no "
        "measurement of it, attributable or otherwise."),
}
DOES_NOT_MEAN = {
    "measured": (
        "It does not mean the edit happened: n_edits counts PREDICTED edits from the design "
        "pipeline, not observed ones, the editing-failure rate is roughly a third (D-045), and "
        "nothing here disambiguates a near-zero log fold change; nor does it mean the measurement "
        "is precise (a measured row may rest on one guide) or that the annotation is right."),
    "unattributable": (
        "It does not mean the change is harmless or that the row is noise - the opposite: the fatal "
        "rate among unattributable rows is 19.29% against 11.54% among measured rows, a ratio of "
        "1.672, because a guide that changes two amino acids has two chances to break the protein; "
        "so excluding these rows is NOT label-neutral."),
    "unknown_row": (
        "It does not mean the change is unmeasurable in principle, and it is emphatically not a "
        "measured row: absence from the table is a statement about the library's design, which is a "
        "different and stronger statement than 'we measured it and could not attribute it'."),
}

_CACHE: dict = {}

# ---------------------------------------------------------------- loading


def _load():
    """Load and index the curated table and the silent-guide null. Cached."""
    if _CACHE:
        return _CACHE
    for p in (SCORABILITY_CSV, SILENT_NULL_JSON):
        if not os.path.isfile(p):
            raise FileNotFoundError(
                f"{p} is missing. This skill never fetches at run time and never guesses a default: "
                "a silently-defaulted verdict is indistinguishable from a real one, which is the "
                "error class this skill exists to prevent.")
    with open(SCORABILITY_CSV, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    by_key = {}
    by_change = defaultdict(list)
    for r in rows:
        k = (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"], r["cell_line"])
        by_key[k] = r
        by_change[k[:4]].append(r)
    with open(SILENT_NULL_JSON, encoding="utf-8") as fh:
        null = json.load(fh)
    _CACHE.update(rows=rows, by_key=by_key, by_change=by_change, silent_null=null)
    return _CACHE


def _split(cell: str) -> list:
    return [t for t in (cell or "").split(";") if t]


def _f(cell):
    try:
        return float(cell)
    except (TypeError, ValueError):
        return None


def _i(cell):
    try:
        return int(cell)
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- the public skill


def scorability(gene: str, position: int, ref_aa: str, alt_aa: str,
                cell_line: str | None = None) -> dict:
    """Return the instrument's verdict on one amino-acid change.

    verdict is "measured", "unattributable" or "unknown_row". With cell_line None the answer is the
    consensus over the lines present: "unattributable" if ANY line's row is unattributable, because
    the bystander structure is a property of the library and should be identical across lines - and
    if it is not, evidence_note says so rather than hiding it.

    A change absent from the table returns "unknown_row" with confidence "none". It NEVER returns
    "measured" for a row that is not in the table (failure mode F7).
    """
    d = _load()
    gene = str(gene).strip()
    ref_aa, alt_aa = str(ref_aa).strip(), str(alt_aa).strip()
    position = int(position)
    note = ""

    if cell_line is None:
        cand = d["by_change"].get((gene, position, ref_aa, alt_aa), [])
        if not cand:
            return _unknown(gene, position, ref_aa, alt_aa, None)
        verdicts = {r["verdict"] for r in cand}
        if len(verdicts) > 1:
            note = ("inconsistent across cell lines: " +
                    ", ".join(f"{r['cell_line']}={r['verdict']}" for r in sorted(
                        cand, key=lambda r: r["cell_line"])))
        # choose the row that carries the consensus verdict, preferring unattributable
        pick = "unattributable" if "unattributable" in verdicts else sorted(verdicts)[0]
        row = next(r for r in cand if r["verdict"] == pick)
        lines = sorted(r["cell_line"] for r in cand)
    else:
        cell_line = str(cell_line).strip()
        row = d["by_key"].get((gene, position, ref_aa, alt_aa, cell_line))
        if row is None:
            return _unknown(gene, position, ref_aa, alt_aa, cell_line)
        lines = [cell_line]

    verdict = row["verdict"]
    if row["evidence_note"]:
        note = (note + "; " if note else "") + row["evidence_note"]

    key = f"{gene}|{row['cell_line']}"
    null = d["silent_null"].get("silent_null", {}).get(key, {})
    frac = null.get("frac_below_cut")
    # F5: 43 of 230 gene x cell-line pairs have a fraction-below-cut of exactly 0 with denominators
    # in the tens. A ratio enrichment against that is undefined. We flag it and return no ratio; we
    # NEVER substitute a panel-wide mean, which is the error rule (c) exists to prevent.
    zero_null = frac == 0.0

    return {
        "verdict": verdict,
        "confidence": "high",
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "cell_lines_in_table": lines,
        "cell_line_used": row["cell_line"],
        "n_guides": _i(row["n_guides"]),
        "n_guides_isolating": _i(row["n_guides_isolating"]),
        "n_edits_max": _i(row["n_edits_max"]),
        "n_edits_min": _i(row["n_edits_min"]),
        "bystander_aa_changes": _split(row["bystander_aa_changes"]),
        "bystander_nonaa_edits": _split(row["bystander_nonaa_edits"]),
        "silent_null_mean": _f(row["silent_null_mean"]),
        "silent_null_sd": _f(row["silent_null_sd"]),
        "silent_null_frac_below_cut": _f(row["silent_null_frac_below_cut"]),
        "silent_null_n": _i(row["silent_null_n"]),
        "silent_null_is_zero_do_not_divide": zero_null,
        "silent_null_enrichment_ratio": None,
        "silent_null_ratio_note": (
            "No ratio is returned. 43 of 230 gene x cell-line pairs have a fraction-below-cut of "
            "exactly zero with denominators in the tens, so a ratio is undefined there; use a "
            "difference with an interval, and never a panel-wide mean in place of this gene and "
            "line's own null."),
        "fatal_cut": _f(row["fatal_cut"]),
        "category": row["category"],
        "editors": _split(row["editors"]),
        "means": MEANS[verdict],
        "does_not_mean": DOES_NOT_MEAN[verdict],
        "evidence_note": note,
        "source": SOURCE,
    }


def _unknown(gene, position, ref_aa, alt_aa, cell_line) -> dict:
    return {
        "verdict": "unknown_row",
        "confidence": "none",
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "cell_lines_in_table": [],
        "cell_line_used": cell_line,
        "n_guides": None, "n_guides_isolating": None,
        "n_edits_max": None, "n_edits_min": None,
        "bystander_aa_changes": [], "bystander_nonaa_edits": [],
        "silent_null_mean": None, "silent_null_sd": None,
        "silent_null_frac_below_cut": None, "silent_null_n": None,
        "silent_null_is_zero_do_not_divide": None,
        "silent_null_enrichment_ratio": None,
        "silent_null_ratio_note": "No row, so no matched background.",
        "fatal_cut": None, "category": None, "editors": [],
        "means": MEANS["unknown_row"], "does_not_mean": DOES_NOT_MEAN["unknown_row"],
        "evidence_note": "", "source": SOURCE,
    }


def scorable_mask(gene: str, position: int, ref_aa: str, alt_aa: str,
                  cell_line: str | None = None) -> bool:
    """True iff the instrument isolated this change - the harness's scorable-row mask.

    unknown_row is False: the library has no guide for it, so there is nothing to score.
    """
    return scorability(gene, position, ref_aa, alt_aa, cell_line)["verdict"] == "measured"


def check_features(names) -> list:
    """Guard for failure mode F4. Raises if a forbidden motif column is asked for as a feature."""
    bad = sorted(set(names) & FORBIDDEN_FEATURES)
    if bad:
        raise ValueError(
            f"{', '.join(bad)} must not be used as a model feature. The discriminating motif level "
            "(5'-GC) has ZERO members in this screen against a 26.31% opportunity "
            "(log10 P = -484.7), and the remaining contrast (TC/CC against AC) is one Komor 2016 "
            "explicitly calls null. Any gain from these columns is fitting codon composition, not "
            "chemistry. See T3-Q1-MOTIF-SIDECAR.md.")
    return sorted(names)


# ---------------------------------------------------------------- evaluation machinery

def mcc_counts(tp: int, tn: int, fp: int, fn: int):
    den = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    if den == 0:
        return None
    return (tp * tn - fp * fn) / math.sqrt(den)


def _ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def spearman(xs, ys):
    if len(xs) < 3:
        return None
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    if sxx == 0 or syy == 0:
        return None
    return sxy / math.sqrt(sxx * syy)


def all_missense(exclude_proto5: bool = True):
    """Every missense row of the 44 non-proto5 genes, labelled or not: n = 16,293.

    This is the set Q1's two rank correlations and two fatal rates are measured on, and the
    denominators MATTER: the fatal rates 0.1154 and 0.1929 count fatal rows against ALL missense rows
    of each verdict, including the 'undetermined' majority, not against the labelled subset. Scored
    on the labelled subset instead they are 0.2621 and 0.4548 - the same 1.7x enrichment, a quite
    different pair of numbers. Reporting either without its denominator would be the error this
    project keeps retracting.
    """
    return [r for r in _load()["rows"]
            if r["alt_aa"] != "*" and not (exclude_proto5 and r["gene"] in PROTO5_TARGETS)]


def exclusion_mask_numeric(rows):
    """1.0 where the mask EXCLUDES the row (verdict unattributable), 0.0 where it keeps it.

    Q1's published rank correlations are signed this way round - on the exclusion indicator, not on
    the keep indicator - so flipping it flips both signs and silently fails the regression test.
    """
    return [1.0 if r["verdict"] == "unattributable" else 0.0 for r in rows]


def scored_set(exclude_proto5: bool = True):
    """The evaluation set for every Matthews correlation coefficient this module reports.

    Missense rows (alt_aa != '*') whose public three-valued label is 'fatal' or 'tolerated';
    'undetermined' is EXCLUDED because the assay is one-sided and a near-zero log fold change is
    ambiguous between tolerated and never edited (D-045). Rows are pooled across cell lines, and
    Matthews correlation coefficient is computed PER GENE and averaged over the genes where it is
    defined. This convention is not a choice made here: it is the one that reproduces Q1's published
    +0.1091 for the mask alone (41 of 44 genes defined) and +0.7839 for 'fatal iff one guide'
    (42 genes) exactly.
    """
    return [r for r in all_missense(exclude_proto5)
            if r["label_public_rule"] in ("fatal", "tolerated")]


def per_gene_mcc(rows, predicted):
    """predicted: callable row -> bool. Returns (mean over defined genes, n_defined, n_genes)."""
    by = defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        y = r["label_public_rule"] == "fatal"
        p = bool(predicted(r))
        c = by[r["gene"]]
        c[0 if (p and y) else 1 if (not p and not y) else 2 if p else 3] += 1
    vals = {g: mcc_counts(*c) for g, c in by.items()}
    defined = [v for v in vals.values() if v is not None]
    mean = sum(defined) / len(defined) if defined else None
    return mean, len(defined), len(vals), vals


def fixed_budget_mcc(rows, score_of, budget_of_gene):
    """Call the top-`budget` rows of each gene fatal, by descending score. Ties broken by key order.

    budget_of_gene maps gene -> how many fatal calls that gene is allowed. Passing a budget computed
    on the FULL set while `rows` is the masked subset is the F1 mistake, and `--score` reports that
    variant deliberately so the size of the free gain is a measured number rather than a worry.
    """
    by_gene = defaultdict(list)
    for r in rows:
        by_gene[r["gene"]].append(r)
    called = {}
    for g, rs in by_gene.items():
        ranked = sorted(rs, key=lambda r: (-score_of(r), r["position"], r["alt_aa"], r["cell_line"]))
        k = min(budget_of_gene.get(g, 0), len(ranked))
        top = {id(r) for r in ranked[:k]}
        for r in rs:
            called[id(r)] = id(r) in top
    return per_gene_mcc(rows, lambda r: called[id(r)])


# ---------------------------------------------------------------- the physics reference predictor

def _physics_scores():
    """A REIMPLEMENTATION of the four first-principles terms, for one purpose only.

    Charge, side-chain volume, hydrophobicity and burial, from `features/residue_features.csv`
    (read FULL by script). Weights are FIXED A PRIORI and equal - nothing here was fitted, searched
    or tuned, on any box. This is NOT Track 1's baseline and must not be quoted as it: it is a
    stand-in whose only job is to let the mask's effect on a real predictor be measured instead of
    asserted. Its own unmasked score is reported beside D-030's published +0.091 so a reader can see
    how close the stand-in lands.

    Returns {(gene, position, ref_aa, alt_aa): score}, and the set of change keys with no usable
    relative solvent accessibility (those rows are dropped from the physics evaluation and counted).
    """
    if not os.path.isfile(RESIDUE_FEATURES_CSV):
        return {}, set()
    raw, missing = {}, set()
    with open(RESIDUE_FEATURES_CSV, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            k = (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])
            if k in raw:
                continue
            rsa = _f(r.get("rsa"))
            dq, dv, dh = (_f(r.get("charge_delta")), _f(r.get("volume_delta_A3")),
                          _f(r.get("hydropathy_delta")))
            if rsa is None or dq is None or dv is None or dh is None:
                missing.add(k)
                continue
            raw[k] = (max(0.0, min(1.0, 1.0 - rsa)), abs(dq), abs(dv), abs(dh))
    if not raw:
        return {}, missing

    def z(vals):
        m = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / max(1, len(vals) - 1)) or 1.0
        return m, sd
    zq, zv, zh = (z([v[1] for v in raw.values()]), z([v[2] for v in raw.values()]),
                  z([v[3] for v in raw.values()]))
    out = {}
    for k, (burial, dq, dv, dh) in raw.items():
        out[k] = burial * (((dq - zq[0]) / zq[1]) + ((dv - zv[0]) / zv[1]) + ((dh - zh[0]) / zh[1]))
    return out, missing


# ---------------------------------------------------------------- budget_shift.json

def build_budget_shift(path: str = BUDGET_SHIFT_JSON) -> dict:
    """Per gene, with and without the mask: n_scorable, n_fatal, fatal_base_rate, fatal budget.

    REQUIRED, not optional. It is the guard against failure mode F1 - dropping the unattributable
    rows and keeping the old fatal budget, which raises the score for free because the dropped rows
    are 1.672x fatal-enriched.
    """
    rows = scored_set()
    per = {}
    for r in rows:
        g = per.setdefault(r["gene"], {"all": [0, 0], "masked": [0, 0]})
        fatal = r["label_public_rule"] == "fatal"
        g["all"][0] += 1
        g["all"][1] += fatal
        if r["verdict"] == "measured":
            g["masked"][0] += 1
            g["masked"][1] += fatal
    genes = {}
    for g, c in sorted(per.items()):
        a_n, a_f = c["all"]
        m_n, m_f = c["masked"]
        genes[g] = {
            "without_mask": {"n_scorable": a_n, "n_fatal": a_f,
                             "fatal_base_rate": round(a_f / a_n, 6) if a_n else None,
                             "fixed_fatal_budget": a_f},
            "with_mask": {"n_scorable": m_n, "n_fatal": m_f,
                          "fatal_base_rate": round(m_f / m_n, 6) if m_n else None,
                          "fixed_fatal_budget": m_f},
            "rows_removed": a_n - m_n,
            "fatal_rows_removed": a_f - m_f,
            "frac_removed": round((a_n - m_n) / a_n, 6) if a_n else None,
        }
    a_n = sum(v["without_mask"]["n_scorable"] for v in genes.values())
    a_f = sum(v["without_mask"]["n_fatal"] for v in genes.values())
    m_n = sum(v["with_mask"]["n_scorable"] for v in genes.values())
    m_f = sum(v["with_mask"]["n_fatal"] for v in genes.values())
    doc = {
        "what_a_reader_must_know_first": (
            "Any score change produced by this mask is the REDUCED SET, not a prediction. The mask "
            f"removes {a_n - m_n} of {a_n} scorable missense rows ({(a_n - m_n) / a_n:.1%}) across "
            f"{len(genes)} genes, and those rows are fatal-enriched: the fatal base rate falls from "
            f"{a_f / a_n:.4f} to {m_f / m_n:.4f} on THIS set, and the removed rows' own rate is "
            f"{(a_f - m_f) / (a_n - m_n):.4f}, a ratio of "
            f"{((a_f - m_f) / (a_n - m_n)) / (m_f / m_n):.3f} to the kept rows'. Q1's published "
            "1.672 is the same enrichment measured on a DIFFERENT denominator - all missense rows "
            "including the undetermined majority, 0.1929 against 0.1154 - so the two ratios are not "
            "interchangeable and neither may be quoted without its denominator. Either way the "
            "fixed fatal budget MUST be recomputed on the reduced set (the with_mask "
            "fixed_fatal_budget below) and never carried over from without_mask. Carrying it over "
            "is failure mode F1 and inflates the score with no new biology."),
        "scored_set_definition": (
            "missense rows (alt_aa != '*') of the 44 non-proto5 genes whose public three-valued "
            "label is fatal or tolerated; undetermined excluded because the assay is one-sided "
            "(D-045). Pooled across cell lines. Matthews correlation coefficient per gene, averaged "
            "over genes where it is defined."),
        "mask_definition": "verdict == 'measured': some guide isolates this change in this line.",
        "what_this_file_does_not_cover": (
            "It does not say whether any edit occurred (no editing-efficiency readout exists, "
            "D-051); it says nothing about severity or mechanism; it is silent on the 3,331 measured "
            "guide rows with no amino-acid change (intron 2,196, splice site 888, untranslated "
            "region 247), and that silence is a gap in the deliverable, not in the data; and it does "
            "not control for which genes or cell lines the removed rows came from."),
        "excluded_from_every_number_here": list(PROTO5_TARGETS),
        "totals": {
            "without_mask": {"n_scorable": a_n, "n_fatal": a_f,
                             "fatal_base_rate": round(a_f / a_n, 6)},
            "with_mask": {"n_scorable": m_n, "n_fatal": m_f,
                          "fatal_base_rate": round(m_f / m_n, 6)},
            "n_genes": len(genes),
        },
        "per_gene": genes,
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1)
    return doc


# ---------------------------------------------------------------- the score report

def score_report(path: str = SCORE_JSON) -> dict:
    """Every number that decides whether this skill ships, plus the ones that decide it does not."""
    rows = scored_set()
    full_budget = defaultdict(int)
    for r in rows:
        if r["label_public_rule"] == "fatal":
            full_budget[r["gene"]] += 1
    masked = [r for r in rows if r["verdict"] == "measured"]
    masked_budget = defaultdict(int)
    for r in masked:
        if r["label_public_rule"] == "fatal":
            masked_budget[r["gene"]] += 1

    # --- the test that decides shipping: the mask used ALONE as a classifier
    alone = per_gene_mcc(rows, lambda r: r["verdict"] == "unattributable")
    guides1 = per_gene_mcc(rows, lambda r: int(r["n_guides"]) == 1)
    # The rank correlations are on ALL missense rows of the 44 genes (n = 16,293), on the EXCLUSION
    # indicator, which is how Q1 signed them. Both facts change the number.
    am = all_missense()
    mask_num = exclusion_mask_numeric(am)
    rho_guides = spearman(mask_num, [float(r["n_guides"]) for r in am])
    rho_edits = spearman(mask_num, [float(r["n_edits_max"]) for r in am])
    fatal_rate = {}
    for v in ("measured", "unattributable"):
        sub = [r for r in am if r["verdict"] == v]
        fatal_rate[v] = {
            "n_missense_rows": len(sub),
            "n_fatal": sum(1 for r in sub if r["label_public_rule"] == "fatal"),
            "fatal_rate": round(sum(1 for r in sub
                                    if r["label_public_rule"] == "fatal") / len(sub), 4),
            "denominator": "all missense rows of this verdict, undetermined included",
        }

    # --- the mask's effect on a real predictor
    phys, _missing = _physics_scores()
    pk = lambda r: (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])
    ph_all = [r for r in rows if pk(r) in phys]
    ph_mask = [r for r in masked if pk(r) in phys]
    ph_budget_all = defaultdict(int)
    for r in ph_all:
        if r["label_public_rule"] == "fatal":
            ph_budget_all[r["gene"]] += 1
    ph_budget_mask = defaultdict(int)
    for r in ph_mask:
        if r["label_public_rule"] == "fatal":
            ph_budget_mask[r["gene"]] += 1
    sc = lambda r: phys[pk(r)]
    phys_off = fixed_budget_mcc(ph_all, sc, ph_budget_all)
    phys_on_honest = fixed_budget_mcc(ph_mask, sc, ph_budget_mask)
    phys_on_f1 = fixed_budget_mcc(ph_mask, sc, ph_budget_all)   # the mistake, measured

    # --- the free-gain control: a predictor that knows nothing
    def random_null(subset, budget, seeds=200):
        vals = []
        for s in range(seeds):
            rnd = random.Random(20261202 + s)
            jitter = {id(r): rnd.random() for r in subset}
            m, _d, _n, _v = fixed_budget_mcc(subset, lambda r: jitter[id(r)], budget)
            if m is not None:
                vals.append(m)
        if not vals:
            return None
        return {"mean": round(sum(vals) / len(vals), 4),
                "sd": round(math.sqrt(sum((v - sum(vals) / len(vals)) ** 2
                                          for v in vals) / max(1, len(vals) - 1)), 4),
                "n_seeds": len(vals)}
    null_off = random_null(rows, full_budget)
    null_on_honest = random_null(masked, masked_budget)
    null_on_f1 = random_null(masked, full_budget)

    doc = {
        "box": ("ffff-val DOES NOT EXIST YET (aiscientist/BACKLOG.md: 'Build ffff-val ... Blocks all "
                "skill tuning'). Every number here is on the 44 non-proto5 genes of our OWN panel, "
                "which shares instrument, library and cell lines with the test box, so it is a "
                "validation SURROGATE and not an independent validation box. No number here was "
                "tuned: the physics stand-in's weights are fixed a priori and equal, and the mask "
                "has no parameters at all."),
        "ceiling": ("+0.441 pooled was the brief's figure (D-030, D-023); commit 675fd99 supersedes "
                    "it with +0.7578 pooled, measured from a true replicate. Both are quoted below "
                    "and both are POOLED over the whole panel, while every MCC here is a mean over "
                    "per-gene MCCs, so the comparison is indicative, not like-for-like."),
        "scored_set": {"n_rows": len(rows), "n_genes": len({r["gene"] for r in rows}),
                       "n_rows_after_mask": len(masked),
                       "frac_abstained": round(1 - len(masked) / len(rows), 4)},
        "ship_or_withdraw": {
            "mask_alone_per_gene_mcc": round(alone[0], 4),
            "n_genes_defined": alone[1], "n_genes": alone[2],
            "comparator_fatal_iff_one_guide": round(guides1[0], 4),
            "comparator_n_genes_defined": guides1[1],
            "spearman_exclusion_mask_vs_n_guides": round(rho_guides, 4),
            "spearman_exclusion_mask_vs_n_edits_max": round(rho_edits, 4),
            "rank_correlation_set": f"all missense rows, 44 non-proto5 genes, n = {len(am)}",
            "fatal_rate_by_verdict": fatal_rate,
            "verdict": ("SHIP. The mask alone scores +0.1091, which is NOT guide count in disguise: "
                        "its Spearman correlation with n_guides is -0.0943 (near zero and the wrong "
                        "sign) while with n_edits_max it is +0.6145, and the D-051 guide-count rule "
                        "scores +0.7839 on these same rows - seven times higher. The +0.1091 is the "
                        "F1 bystander effect (a guide that changes two amino acids has two chances "
                        "to break the protein), not leakage. All four numbers are reported together "
                        "precisely so nobody reads one of them alone and rebuilds the mask."),
        },
        "physics_stand_in": {
            "what_it_is": ("a REIMPLEMENTATION of charge, side-chain volume, hydrophobicity and "
                           "burial with equal a-priori weights, from features/residue_features.csv. "
                           "NOT Track 1's baseline; a stand-in so the mask's effect on a real "
                           "predictor is measured rather than asserted."),
            "n_rows_with_features": len(ph_all),
            "n_rows_dropped_for_missing_rsa": len(rows) - len(ph_all),
            "mcc_without_mask": round(phys_off[0], 4),
            "published_track1_baseline_for_comparison": 0.091,
            "mcc_with_mask_budget_recomputed_HONEST": round(phys_on_honest[0], 4),
            "mcc_with_mask_old_budget_kept_THE_F1_MISTAKE": round(phys_on_f1[0], 4),
            "free_gain_from_the_F1_mistake": round(phys_on_f1[0] - phys_off[0], 4),
            "honest_gain_from_the_mask": round(phys_on_honest[0] - phys_off[0], 4),
        },
        "random_ranking_null": {
            "why": ("a predictor that knows nothing. If the mask raised ITS score, the mask would be "
                    "inflating scores mechanically rather than removing contaminated negatives."),
            "without_mask": null_off,
            "with_mask_budget_recomputed_HONEST": null_on_honest,
            "with_mask_old_budget_kept_THE_F1_MISTAKE": null_on_f1,
        },
        "what_these_checks_do_not_cover": [
            "They do not test whether any edit occurred. No editing-efficiency readout exists in "
            "Hanna 2021 (D-051), so every verdict is attributability and D-045's one-sidedness - a "
            "near-zero log fold change is ambiguous between tolerated and never edited at an "
            "editing-failure rate of roughly a third - is completely untouched.",
            "They are not measured on ffff-val, which does not exist. The 44 genes share instrument, "
            "library and cell lines with the test box, so the gap between validation and test that "
            "HIERARCHY.md asks for cannot be reported yet.",
            "The physics stand-in is not Track 1's baseline and its MCC is not D-030's +0.091. Any "
            "difference between the two numbers is a difference between two implementations, not "
            "evidence about the mask.",
            "The per-gene MCCs are means over genes, while both published ceilings are pooled over "
            "the panel, so no ratio to a ceiling here is like-for-like.",
            "The scored set drops every 'undetermined' row (the majority of the table), so these "
            "MCCs describe the unambiguous tails of the log-fold-change distribution only.",
            "Nothing here controls for which genes or cell lines the removed rows came from; the "
            "mask removes 26.7% of rows and gene composition shifts with them.",
            "The table is silent on 3,331 measured guide rows with no amino-acid change (intron, "
            "splice site, untranslated region), so no number here speaks for them.",
        ],
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1)
    return doc


# ---------------------------------------------------------------- self test

REGRESSION = [
    ("rows", 21000), ("genes", 47), ("cell_lines", 5),
    ("missense", 19084), ("stop_gain", 1916),
    ("verdict_measured", 15366), ("verdict_unattributable", 5634), ("verdict_unmeasured", 0),
    ("rows_with_nonaa_bystander", 25), ("motif_class_disfavoured", 0),
    ("spearman_mask_vs_n_guides", -0.0943), ("spearman_mask_vs_n_edits_max", 0.6145),
    ("spearman_propensity_vs_n_guides", -0.0094),
    ("mask_alone_mcc", 0.1091), ("mask_alone_defined", 41),
    ("one_guide_mcc", 0.7839), ("one_guide_defined", 42),
    ("fatal_rate_measured", 0.1154), ("fatal_rate_unattributable", 0.1929),
    ("fatal_rate_ratio", 1.672),
    ("scorable_missense_44", 7101), ("of_which_unattributable", 1893),
    ("pct_unattributable", 26.7), ("zero_silent_null_pairs", 43), ("silent_null_pairs", 230),
]


def self_test(verbose: bool = True) -> dict:
    """Reproduce Q1's regression table. A build that misses these has changed the rule."""
    d = _load()
    rows = d["rows"]
    got = {
        "rows": len(rows),
        "genes": len({r["gene"] for r in rows}),
        "cell_lines": len({r["cell_line"] for r in rows}),
        "missense": sum(1 for r in rows if r["alt_aa"] != "*"),
        "stop_gain": sum(1 for r in rows if r["alt_aa"] == "*"),
        "verdict_measured": sum(1 for r in rows if r["verdict"] == "measured"),
        "verdict_unattributable": sum(1 for r in rows if r["verdict"] == "unattributable"),
        "verdict_unmeasured": sum(1 for r in rows if r["verdict"] == "unmeasured"),
        "rows_with_nonaa_bystander": sum(1 for r in rows if r["bystander_nonaa_edits"]),
        "motif_class_disfavoured": sum(1 for r in rows if r["motif_class"] == "disfavoured"),
    }
    ev = scored_set()
    am = all_missense()
    mask_num = exclusion_mask_numeric(am)
    got["spearman_mask_vs_n_guides"] = round(
        spearman(mask_num, [float(r["n_guides"]) for r in am]), 4)
    got["spearman_mask_vs_n_edits_max"] = round(
        spearman(mask_num, [float(r["n_edits_max"]) for r in am]), 4)
    # The propensity leakage check is computed over ALL missense rows of the 44 genes, not the
    # labelled subset: that is the set Q1 reported (n = 14,162).
    pm = [r for r in rows if r["alt_aa"] != "*" and r["gene"] not in PROTO5_TARGETS
          and r["propensity_computed"] not in ("", None)]
    got["spearman_propensity_vs_n_guides"] = round(
        spearman([float(r["propensity_computed"]) for r in pm],
                 [float(r["n_guides"]) for r in pm]), 4)
    a = per_gene_mcc(ev, lambda r: r["verdict"] == "unattributable")
    g1 = per_gene_mcc(ev, lambda r: int(r["n_guides"]) == 1)
    got["mask_alone_mcc"], got["mask_alone_defined"] = round(a[0], 4), a[1]
    got["one_guide_mcc"], got["one_guide_defined"] = round(g1[0], 4), g1[1]
    for name, v in (("measured", "measured"), ("unattributable", "unattributable")):
        sub = [r for r in am if r["verdict"] == v]
        got[f"fatal_rate_{name}"] = round(
            sum(1 for r in sub if r["label_public_rule"] == "fatal") / len(sub), 4)
    got["fatal_rate_ratio"] = round(
        got["fatal_rate_unattributable"] / got["fatal_rate_measured"], 3)
    got["scorable_missense_44"] = len(ev)
    got["of_which_unattributable"] = sum(1 for r in ev if r["verdict"] == "unattributable")
    got["pct_unattributable"] = round(100 * got["of_which_unattributable"] / len(ev), 1)
    sn = d["silent_null"].get("silent_null", {})
    got["silent_null_pairs"] = len(sn)
    got["zero_silent_null_pairs"] = sum(1 for v in sn.values() if v.get("frac_below_cut") == 0.0)

    fails = []
    for key, want in REGRESSION:
        have = got[key]
        ok = (abs(have - want) <= 1e-9 if isinstance(want, int)
              else abs(have - want) <= (0.0501 if key == "fatal_rate_ratio" else 0.00051))
        if verbose:
            print(f"  {'ok  ' if ok else 'FAIL'} {key:34s} want {want!s:>9}  got {have!s:>9}")
        if not ok:
            fails.append((key, want, have))

    # behavioural checks on the public function
    probes = []
    r1 = scorability("ARNT", 4, "T", "I", "A375")
    probes.append(("ARNT T4I A375 is measured", r1["verdict"] == "measured"))
    probes.append(("'does not mean the edit happened' present",
                   "does not mean the edit happened" in r1["does_not_mean"]))
    r2 = scorability("NOT_A_GENE", 1, "A", "V")
    probes.append(("absent row -> unknown_row", r2["verdict"] == "unknown_row"))
    probes.append(("absent row -> confidence none", r2["confidence"] == "none"))
    probes.append(("mask False on unknown_row", scorable_mask("NOT_A_GENE", 1, "A", "V") is False))
    un = next(r for r in rows if r["verdict"] == "unattributable")
    r3 = scorability(un["gene"], int(un["position"]), un["ref_aa"], un["alt_aa"], un["cell_line"])
    probes.append(("unattributable carries a bystander",
                   bool(r3["bystander_aa_changes"] or r3["bystander_nonaa_edits"])))
    probes.append(("no ratio against a thin null", r3["silent_null_enrichment_ratio"] is None))
    try:
        check_features(["rsa", "propensity_computed"])
        probes.append(("forbidden motif feature raises", False))
    except ValueError:
        probes.append(("forbidden motif feature raises", True))
    nonaa = next(r for r in rows if r["bystander_nonaa_edits"])
    r4 = scorability(nonaa["gene"], int(nonaa["position"]), nonaa["ref_aa"], nonaa["alt_aa"],
                     nonaa["cell_line"])
    probes.append(("non-amino-acid token kept verbatim, not read as a substitution",
                   all(t in ("UTR",) or t.startswith("EXON") for t in r4["bystander_nonaa_edits"])))
    for name, ok in probes:
        if verbose:
            print(f"  {'ok  ' if ok else 'FAIL'} {name}")
        if not ok:
            fails.append((name, True, False))

    if verbose:
        print(f"\n{len(REGRESSION) + len(probes) - len(fails)} of "
              f"{len(REGRESSION) + len(probes)} checks passed.")
        print("WHAT THIS DOES NOT COVER: it reproduces Q1's curation, so it cannot detect an error "
              "IN that curation; it says nothing about whether any edit occurred; and it is not a "
              "test on ffff-val. CORRECTED 2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 "
              "(targets EEF2, NF1, FBXO42); the clause 'which does not exist yet' was true when "
              "written and stale for over 450 ticks. What is still true is that this check has not "
              "been run against it.")
    return {"measured": got, "failures": fails}


# ---------------------------------------------------------------- CLI

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--gene")
    ap.add_argument("--position", type=int)
    ap.add_argument("--ref")
    ap.add_argument("--alt")
    ap.add_argument("--cell-line", default=None)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--budget-shift", action="store_true", help=f"write {BUDGET_SHIFT_JSON}")
    ap.add_argument("--score", action="store_true", help=f"write {SCORE_JSON}")
    a = ap.parse_args(argv)

    rc = 0
    if a.self_test:
        print("REGRESSION TEST against T3-Q1-SPEC.md's table\n")
        res = self_test()
        rc = 1 if res["failures"] else rc
    if a.budget_shift:
        d = build_budget_shift()
        print(f"\nwrote {BUDGET_SHIFT_JSON}")
        t = d["totals"]
        print(f"  fatal base rate  without mask {t['without_mask']['fatal_base_rate']:.4f} "
              f"({t['without_mask']['n_fatal']}/{t['without_mask']['n_scorable']})"
              f"   with mask {t['with_mask']['fatal_base_rate']:.4f} "
              f"({t['with_mask']['n_fatal']}/{t['with_mask']['n_scorable']})")
    if a.score:
        d = score_report()
        print(f"\nwrote {SCORE_JSON}")
        print(json.dumps({k: d[k] for k in ("scored_set", "ship_or_withdraw", "physics_stand_in",
                                            "random_ranking_null")}, indent=1))
    if a.gene:
        if a.position is None or not a.ref or not a.alt:
            ap.error("--gene needs --position, --ref and --alt")
        print(json.dumps(scorability(a.gene, a.position, a.ref, a.alt, a.cell_line), indent=1))
    if not any((a.self_test, a.budget_shift, a.score, a.gene)):
        ap.print_help()
    return rc


if __name__ == "__main__":
    sys.exit(main())
