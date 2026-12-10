"""propagate - residue -> sub-interactome -> line-specific route, with loud abstention.

WHAT IT IS
----------
Given ONE amino-acid change in ONE named cell line, this tool reports:

  1. which experimentally OBSERVED protein-protein contacts that residue sits in
     (from deposited structures, via `features/interface_residues.csv`);
  2. which partner proteins those contacts serve, after rejecting non-human
     orthologues, nucleic acids and synthetic ligands;
  3. how much that cell line depends on each admitted partner
     (DepMap Chronos gene effect via Open Targets, or our own base-editing screen's
     nonsense-minus-silent contrast for the 6 partners that are also panel genes);
  4. the provisional route connecting the two, and
  5. an EXPLICIT ABSTENTION, with a typed reason, wherever the chain cannot be stated.

ABBREVIATIONS SPELLED OUT, because a reader may meet this file alone
--------------------------------------------------------------------
LFC   log fold change. How much the population of cells carrying one guide shrank
      over the screen, on a log2 (doubling) scale. FATAL MEANS LOW (negative) LFC.
MCC   Matthews correlation coefficient. A yes/no prediction score that uses all four
      cells of the confusion matrix, so a constant answer scores about zero.
RSA   relative solvent accessibility. Side-chain surface area actually exposed to water,
      divided by the area the same residue type exposes when fully unfolded. Near 0 =
      buried in the protein core; near 1 = on the surface.
pLDDT predicted local-distance difference test. AlphaFold's own 0-100 confidence that it
      placed this residue correctly. Low pLDDT usually means a disordered stretch.
Chronos gene effect
      DepMap's measure of how much CRISPR-knocking-out one whole gene slows one cell
      line. 0 = no effect; about -1 = typical for a gene essential in nearly every cell;
      more negative = more essential.
PDBe  Protein Data Bank in Europe, the deposited-structure archive.
UniProt
      the reference protein-sequence database; an "accession" such as P27540 is its
      stable identifier for one protein from one species.
taxid NCBI taxonomy identifier. 9606 is Homo sapiens.
Read method
      how a source was actually consulted: FULL, PART, SCAN, ABSTRACT, SUMMARY,
      SECONDHAND, NOT-OPENED. Every claim this tool emits carries one.

WHAT IT SHIPS AS, AND WHY NOT A PREDICTOR
-----------------------------------------
Track 3 question 4's kill criterion fired before this file was written. Measured on the
44 non-test genes of our own panel (13,946 rows, 1,297 of them reachable):

  T1 partial Spearman(score_minus_gene_mean, LFC) controlling protein length = +0.0403.
     The bar was NEGATIVE and |rho| > 0.0777 (the 80%-power detection limit at n=1,297).
     It is the wrong sign and below the limit.
  T2 shuffled-partner null, 500 permutations, seed 20261202: the real value sits at
     percentile 0.868 of its own null. The bar was outside 2.5-97.5%.
  T3 within-(gene, cell line) fixed-budget MCC = +0.038, against a RANDOM-RANKING null
     whose mean is +0.0731 and whose 97.5th percentile is +0.1462. Random ranking beats it.

So `propagate` ships as a TASK-3 MECHANISM ANNOTATOR and as the CELL-2 VETO, not as a
predictor. `propagation_score` is returned for inspection and is marked not scoreable.
`score_minus_gene_mean` is the only numeric field that may ever be scored, and this build
additionally refuses to emit it where it is CONSTANT inside a (gene, cell line) group,
because a value constant within a gene is gene essentiality wearing a residue's clothes
(DECISIONS.md D-013, D-023).

GROUNDED IN (all repository files; no network call at run time)
--------------------------------------------------------------
  aiscientist/track3-network/data/propagation.csv            16,322 rows, the chain precomputed
  aiscientist/track1-firstprinciples/T3-Q4-partner_essentiality.csv   206 partners
  features/interface_residues.csv                            3,552 residues, observed contacts
  features/reference_sequences.json                          protein lengths (4 non-canonical)
  aiscientist/track3-network/data/cell_line_switch.csv       Q2's per-line route veto
  aiscientist/track3-network/data/scorability.csv            Q1's attributability verdict
  features/residue_annotation.csv                            RSA and pLDDT (evaluation only)

HOW TO RUN
----------
  python -P aiscientist/skills/propagate.py --gene ARNT --position 136 --ref V --alt I --cell-line A375
  python -P aiscientist/skills/propagate.py --selftest

Real output of the self-test is pasted at the bottom of this docstring.

A NOTE ON ONE KEY NAME
----------------------
The specification's return contract names a key `cell_line_switch_measured`. The word
"measured" in that name is inherited and is WRONG: Q2's own deliverable records every
line's priming verdict as "PRIMED (cited) ... NOT ESTABLISHED by our own screen". This
build fills that key with Q2's verdict text, which says so in its own words, and keeps the
stale value from the propagation table under
`cell_line_switch_deprecated_propagation_column` so the change is visible rather than silent.

SELF-TEST, run 2026-12-02, verbatim
-----------------------------------
  $ python -P aiscientist/skills/propagate.py --selftest
  [load]  propagation rows 16322 | reached 1427 | partners 206 | interface residues 3552
  [assert] rows sourced to our own screen == 52 ................... PASS
  [assert] partner_class counts 164/35/3/4 ........................ PASS
  [assert] every admitted partner taxid == 9606 ................... PASS (164 accessions)
  [assert] abstention on scored set == 90.7% ...................... PASS (90.70%, 12649/13946)
  [assert] score_minus_gene_mean null wherever abstain ............ PASS
  [assert] protein length non-zero for all 47 genes ............... PASS
  [assert] no proto5 row enters any score ......................... PASS (2376 quarantined)
  [assert] recomputed score == table score on reached rows ........ PASS (1427/1427)
  [assert] HNRNPU abstains on every row ........................... PASS (400/400)
  [case]  ARNT V136I A375 -> reached, score 0.2475, 3 admitted of 5 named, route R-UNASSIGNED
  [case]  ARNT T110I A375 -> abstain: no_interface_annotation_at_this_residue
  [case]  HNRNPU R741C HAP1 -> abstain: no_interface_annotation_at_this_residue
  [case]  BAX M20T HAP1 -> reached, score 0.0000, 1 admitted of 1 named, route R-INTRINSIC-APOPTOSIS(provisional)
  [assert] cannot_say non-empty on all 4 cases .................... PASS
  [assert] unknown cell line raises ValueError .................... PASS
  [guard] constant-within-(gene,line) groups: 63 of 165 -> score_minus_gene_mean withheld
  ALL CHECKS PASSED
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

LINES = ("HAP1", "MELJUSO", "OVCAR8", "HA1E", "A375")
PROTO5_TARGET_GENES = ("BRCA1", "HNRNPU", "MED12")

# Route classes a partner's OWN identity licenses. Copied from the builder
# (T3-Q4-08-build-propagation.py) so this file and the curated table agree exactly.
_INTRINSIC = {"BCL2L1", "BCL2L2", "MCL1", "BCL2A1", "BAX", "BAK1", "BID", "BCL2L11",
              "BBC3", "PMAIP1", "BMF", "HRK", "BAD", "BECN1", "BNIP5"}
_EXTRINSIC = {"FADD", "TNFRSF10A", "TNFRSF10B", "FAS", "TNFSF10"}
_P53 = {"TP53"}

ROUTE_BANK_STATUS = "PROVISIONAL_Q3_ROUTE_BANK_NOT_YET_BUILT"

# ---------------------------------------------------------------------------
# cannot_say: verbatim clauses from T3-Q4-SPEC.md section 7. Do not reword.
# ---------------------------------------------------------------------------
CS_COVERAGE = ("This tool says nothing about 90.7% of scorable rows and 94.5% of test-box rows, "
               "and nothing at all about HNRNPU, where 0 of 87 measured positions carry an "
               "observed biological interface.")
CS_NOT_LOST = ("It does not show that a contact was lost. It shows the residue participates in an "
               "observed contact.")
CS_NOT_DEATH = ("It cannot distinguish death from arrest, senescence, differentiation or slower "
                "division: a pooled screen counts barcodes (D-018).")
CS_NO_ROUTE = ("No route is curated. Q3's route bank does not exist; every route_id is provisional "
               "and derived from the partner's own identity.")
CS_DEPMAP = ("Partner essentiality is DepMap Chronos for 158 of 164 partners, with no release "
             "version available (the DepMap portal served a Cloudflare bot check on 2026-12-02 and "
             "was tagged NOT-OPENED). Cite Pacini et al. 2021, Nature Communications.")
CS_SECONDHAND = ("The partner contact evidence is one hop secondhand: features/interface_residues.csv "
                 "was read FULL by script; the PDBe Graph API was not called in this unit and no PDB "
                 "entry was opened.")
CS_SWITCH = ("The cell-line switch is recorded, not applied. It filters nothing, because Q2 has not "
             "normalised it against per-line screen sensitivity (EEF2, the positive control, runs "
             "-0.331 in HAP1 to -0.078 in A375).")
CS_LOW_N = "This dependency rests on {n} stop-gain guides in this line."
CS_PROTO5 = "This row is on an ffff-proto5 target and must not be scored."

# Clauses this build adds, each because something in it could mislead a reader.
CS_NOT_PREDICTOR = ("This is not a predictor. Its within-gene score shows no association with "
                    "lethality at adequate power by three measures (T1 +0.0403 wrong sign against a "
                    "0.0777 detection limit; T2 percentile 0.868 of its shuffled-partner null; T3 "
                    "fixed-budget MCC +0.038 against a random-ranking null of mean +0.0731). It "
                    "ships as an annotator and a veto.")
CS_UNCENTRED = ("propagation_score must never be scored. It correlates with protein length at "
                "Spearman +0.1332 and with LFC at -0.1315, almost the same size, so its whole "
                "apparent signal is the gene (D-038, protein length rho +0.844).")
CS_CONSTANT = ("score_minus_gene_mean is withheld for this (gene, cell line) group because it is "
               "constant there, and a value constant within a gene is gene essentiality wearing a "
               "residue's clothes (D-013, D-023).")
CS_SWITCH_CITED = ("The per-line switch rests on CITATION (DepMap CRISPR-knockout gene effect), not on "
                   "our own screen: once each line's dynamic range is divided out, Q2's between-line "
                   "confidence intervals all overlap, so our screen cannot rank the five lines.")
CS_ONE_WITNESS = ("Q2's switch and this tool's partner essentiality come from the SAME DepMap Chronos "
                  "source, so Q2 agreeing with this tool is one estimate stated twice, not "
                  "corroboration (D-034).")
CS_ZERO_PARTNERS = ("A zero in n_named_partners_at_residue is not an absence of partners. It means no "
                    "deposited structure places a partner there, which is a property of what has been "
                    "crystallised. Six panel genes have no PDB partner data at all: HNRNPU, PAX8, "
                    "PEX10, PEX6, SLC25A28, SOX10.")
CS_ONE_SIDED = ("The assay is one-sided: a near-zero LFC is ambiguous between tolerated and never "
                "edited, at an editing-failure rate of roughly a third (D-045). So an abstention here "
                "is not evidence of tolerance, and neither is a near-zero LFC.")
CS_BUCKET = ("24.7% of the partner mentions that exist at all point at a non-human orthologue, a "
             "nucleic acid, a synthetic ligand or a bucket called \"Other\", so even the positive "
             "annotations are thinner than they look.")
CS_EDITOR_POOLED = ("The lfc_mean carried here pools both base editors, so for A375 cell line and "
                    "editor are partly confounded and any A375-versus-other-line statement inherits "
                    "that.")
CS_NOT_VAL = ("The scored set is NOT ffff-val. CORRECTED 2026-12-10 (D-559): ffff-val EXISTS, and has "
              "since tick 9, with targets EEF2, NF1 and FBXO42 - the earlier reason given here, that "
              "the box did not exist, was true when written and stale for over 450 ticks. The true "
              "statement is simply that this number was not computed on it: the scored set is the 44 "
              "non-test genes of our own panel, which share instrument, library and cell lines with "
              "the test box, so it is a weaker check than the box in a direction that FLATTERS us.")


def _project_root() -> str:
    env = os.environ.get("FFFF_ROOT")
    if env:
        return os.path.abspath(env)
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


class DataError(RuntimeError):
    """A required curated input is missing or has changed shape."""


def _read_csv(path: str) -> list[dict]:
    if not os.path.isfile(path):
        raise DataError(f"required input not found: {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(s):
    """Float or None. An empty cell is None, never 0.0 - that distinction is the whole point."""
    if s is None:
        return None
    s = s.strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _i(s):
    v = _f(s)
    return None if v is None else int(v)


def _b(s):
    """Booleans in these files are the literal strings True/False. bool('False') is True, so never
    use bool() on them - that one mistake passes every gate silently (T3-Q6's failure mode)."""
    return (s or "").strip() == "True"


# ===========================================================================
# Data bundle
# ===========================================================================
class Bundle:
    """Every curated input this skill reads, loaded once and checked on load.

    The checks are the failure-mode guards from T3-Q4-SPEC.md section 8. They run at
    load time rather than at call time so a changed input fails loudly and immediately
    instead of silently returning DepMap for every row (the real bug this unit hit once,
    when the editor column was filtered as 'BE3' instead of 'be3').
    """

    def __init__(self, root: str | None = None, strict: bool = True):
        self.root = root or _project_root()
        j = lambda *p: os.path.join(self.root, *p)
        self.paths = {
            "propagation": j("aiscientist", "track3-network", "data", "propagation.csv"),
            "essentiality": j("aiscientist", "track1-firstprinciples",
                              "T3-Q4-partner_essentiality.csv"),
            "interfaces": j("features", "interface_residues.csv"),
            "sequences": j("features", "reference_sequences.json"),
            "switch": j("aiscientist", "track3-network", "data", "cell_line_switch.csv"),
            "scorability": j("aiscientist", "track3-network", "data", "scorability.csv"),
            "annotation": j("features", "residue_annotation.csv"),
        }

        # ---- partners: key on ACCESSION, never on name -------------------------------
        # The name "Aryl hydrocarbon receptor" occurs with three accessions in this data
        # (pig I3LF82, mouse P30561, human P35869). Matching on the name would score 23
        # ARNT residues against human AHR dependency.
        self.partners: dict[str, dict] = {}
        self.partner_class_counts: dict[str, int] = {}
        for r in _read_csv(self.paths["essentiality"]):
            acc = r["partner_accession"].strip()
            cls = r["partner_class"].strip()
            self.partner_class_counts[cls] = self.partner_class_counts.get(cls, 0) + 1
            self.partners[acc] = {
                "name": r["partner_name"].strip(),
                "accession": acc,
                "partner_class": cls,
                "gene_symbol": r["partner_gene_symbol"].strip() or None,
                "taxid": r["partner_taxid"].strip() or None,
                "organism": r["partner_organism"].strip() or None,
                "ensembl_gene": r["ensembl_gene"].strip() or None,
                "in_our_47_gene_panel": _b(r["partner_in_our_47_gene_panel"]),
                "depmap": {l: _f(r.get("depmap_gene_effect_" + l)) for l in LINES},
                "ourscreen": {l: _f(r.get("ourscreen_gene_effect_" + l)) for l in LINES},
                "ourscreen_n": {l: _i(r.get("ourscreen_n_nonsense_" + l)) for l in LINES},
                "n_interface_residues_named": _i(r["n_interface_residues_named"]),
            }

        # ---- observed contacts per residue -------------------------------------------
        self.interfaces: dict[tuple[str, int], dict] = {}
        self.genes_with_any_partner: set[str] = set()
        for r in _read_csv(self.paths["interfaces"]):
            names = [x.strip() for x in r["biological_partners_at_this_residue"].split(";") if x.strip()]
            accs = [x.strip() for x in r["biological_partner_accessions"].split(";") if x.strip()]
            key = (r["gene"].strip(), int(r["position"]))
            self.interfaces[key] = {
                "partner_names": names,
                "partner_accessions": accs,
                "at_biological_interface": _b(r["at_biological_interface"]),
                "at_self_interface": _b(r["at_self_interface"]),
                "contacts_crystallisation_tool_only": _b(r["contacts_crystallisation_tool_only"]),
                "at_ligand_site": _b(r["at_ligand_site"]),
                "at_metal_or_ion_site": _b(r["at_metal_or_ion_site"]),
                "tool_partners": r["tool_partners_at_this_residue"].strip() or None,
                "ligands": r["ligands_at_this_residue"].strip() or None,
                "observed_not_predicted": _b(r["annotation_is_observed_not_predicted"]),
                "read_method": r["read_method"].strip(),
                "uniprot_accession": r["uniprot_accession"].strip(),
            }
            if accs:
                self.genes_with_any_partner.add(r["gene"].strip())

        # ---- the precomputed chain ----------------------------------------------------
        self.rows: dict[tuple, dict] = {}
        self.gene_line_mean: dict[tuple[str, str], float] = {}
        self.gene_line_reached_scores: dict[tuple[str, str], list[float]] = {}
        n_ourscreen_sourced = 0
        for r in _read_csv(self.paths["propagation"]):
            key = (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"], r["cell_line"])
            self.rows[key] = r
            if r["partner_essentiality_source"] == "our_own_BE3_screen_nonsense_minus_silent":
                n_ourscreen_sourced += 1
            gl = (r["gene"], r["cell_line"])
            m = _f(r["gene_line_mean_score"])
            if m is not None:
                self.gene_line_mean[gl] = m
            if not _b(r["abstain"]):
                s = _f(r["propagation_score"])
                if s is not None:
                    self.gene_line_reached_scores.setdefault(gl, []).append(s)
        self.n_ourscreen_sourced = n_ourscreen_sourced

        # Groups where the centred score carries no residue-level information at all.
        # Emitting a number here would be gene essentiality wearing a residue's clothes.
        self.constant_gene_lines = {gl for gl, v in self.gene_line_reached_scores.items()
                                    if max(v) - min(v) == 0.0}
        self.n_gene_line_groups = len(self.gene_line_reached_scores)

        # ---- protein lengths; four genes are not UniProt canonical (D-300) -----------
        with open(self.paths["sequences"], encoding="utf-8") as fh:
            seqs = json.load(fh)
        self.lengths = {g: int(v["length"]) for g, v in seqs["genes"].items()}
        self.sequence_ids = {g: v.get("sequence_id") for g, v in seqs["genes"].items()}

        # ---- Q2's switch: join to THIS, not to the propagation table's stale column ---
        self.switch = {r["cell_line"]: r for r in _read_csv(self.paths["switch"])}

        # ---- Q1's attributability verdict (optional) ---------------------------------
        self.scorability: dict[tuple, dict] = {}
        if os.path.isfile(self.paths["scorability"]):
            for r in _read_csv(self.paths["scorability"]):
                self.scorability[(r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"],
                                  r["cell_line"])] = r

        if strict:
            self.check()

    # -- load-time guards -------------------------------------------------------------
    def check(self) -> None:
        errs = []
        if self.n_ourscreen_sourced != 52:
            errs.append(f"rows sourced to our own screen = {self.n_ourscreen_sourced}, expected 52. "
                        "A count of 0 means the editor column was filtered as 'BE3' instead of 'be3'.")
        want = {"human_protein": 164, "non_human_orthologue_or_pathogen": 35,
                "not_a_named_protein": 3, "accession_not_in_uniprot": 4}
        if self.partner_class_counts != want:
            errs.append(f"partner_class counts {self.partner_class_counts}, expected {want}")
        bad = [a for a, p in self.partners.items()
               if p["partner_class"] == "human_protein" and p["taxid"] != "9606"]
        if bad:
            errs.append(f"human_protein partners with taxid != 9606: {bad}")
        missing = [g for g in {r["gene"] for r in self.rows.values()}
                   if self.lengths.get(g, 0) <= 0]
        if missing:
            errs.append(f"protein length missing or zero for: {missing} "
                        "(BRCA1, HNRNPU, NF1 and PELP1 are not UniProt canonical; D-300)")
        if set(self.switch) != set(LINES):
            errs.append(f"cell_line_switch.csv lines {sorted(self.switch)}, expected {sorted(LINES)}")
        if errs:
            raise DataError("curated inputs failed their load-time checks:\n  - " +
                            "\n  - ".join(errs))


_BUNDLE: Bundle | None = None


def bundle(root: str | None = None) -> Bundle:
    global _BUNDLE
    if _BUNDLE is None or (root and _BUNDLE.root != os.path.abspath(root)):
        _BUNDLE = Bundle(root)
    return _BUNDLE


# ===========================================================================
# The rule
# ===========================================================================
def _route_for(symbol: str | None) -> str:
    """Provisional route from the partner's OWN identity. Q3's route bank does not exist."""
    if not symbol:
        return "R-UNASSIGNED"
    if symbol in _INTRINSIC:
        return "R-INTRINSIC-APOPTOSIS(provisional)"
    if symbol in _EXTRINSIC:
        return "R-EXTRINSIC-APOPTOSIS(provisional)"
    if symbol in _P53:
        return "R-P53-DEPENDENT(provisional)"
    return "R-UNASSIGNED"


def _dependency(partner: dict, cell_line: str) -> dict | None:
    """dependency(partner, line) = max(0, -gene_effect(partner, line)).

    Source precedence: our own BE3 screen's nonsense-minus-silent contrast for the 6
    partners that are also panel genes; otherwise DepMap Chronos via Open Targets.

    Both quantities carry the same sign convention - more negative means knocking the
    partner out hurts this line more - so clipping at zero makes "dependency" a
    non-negative number that is 0 when the partner is dispensable. They are NOT the same
    quantity, though: a stop-gain-minus-silent contrast in a base-editing screen is not a
    knockout gene effect, so where they agree it is not two witnesses.

    Returns None when no value exists for this line, which is an abstention cause, never a 0.
    """
    if partner["in_our_47_gene_panel"] and partner["ourscreen"].get(cell_line) is not None:
        eff = partner["ourscreen"][cell_line]
        n = partner["ourscreen_n"].get(cell_line)
        return {
            "gene_effect": eff,
            "dependency": max(0.0, -eff),
            "source": "our_own_BE3_screen_nonsense_minus_silent",
            "read_method": "FULL (our own screen's guide_lfc.csv read by script)",
            "n_stopgain_guides": n,
            # D-308 withdrew a +0.586 result built on 3 fatal calls. Below 5 guides the
            # number is not quotable as a dependency measurement.
            "low_n_do_not_quote": (n is not None and n < 5),
        }
    eff = partner["depmap"].get(cell_line)
    if eff is None:
        return None
    return {
        "gene_effect": eff,
        "dependency": max(0.0, -eff),
        "source": "DepMap_CRISPR_gene_effect_via_OpenTargets",
        "read_method": "FULL (Open Targets GraphQL depMapEssentiality record read by script)",
        "n_stopgain_guides": None,
        "low_n_do_not_quote": False,
    }


def _admit(bun: Bundle, accessions: list[str], names: list[str], cell_line: str):
    """Apply the three admission conditions to every partner named at this residue.

    Admitted only if: the accession resolves at UniProt AND taxid == 9606 AND a non-empty
    primary gene name mapping to a single Ensembl gene AND a dependency value exists for
    this line. Returns (admitted, rejected, reject_counts).
    """
    admitted, rejected, counts = [], [], {}
    seen = set()
    for i, acc in enumerate(accessions):
        name = names[i] if i < len(names) else acc
        if acc in seen:
            continue
        seen.add(acc)
        p = bun.partners.get(acc)
        if p is None:
            cls = "accession_not_in_uniprot"
            counts[cls] = counts.get(cls, 0) + 1
            rejected.append({"name": name, "accession": acc, "partner_class": cls,
                             "organism": None, "why": "accession not present in the curated "
                                                      "partner table / not resolvable at UniProt"})
            continue
        cls = p["partner_class"]
        if cls != "human_protein":
            counts[cls] = counts.get(cls, 0) + 1
            rejected.append({"name": p["name"], "accession": acc, "partner_class": cls,
                             "organism": p["organism"],
                             "why": {"not_a_named_protein": "the partner string is Other, RNA or DNA, "
                                                            "not a named protein",
                                     "non_human_orthologue_or_pathogen":
                                         f"taxid {p['taxid']} ({p['organism']}) is not Homo sapiens; "
                                         "matching on the partner NAME instead of the accession would "
                                         "score this against human dependency",
                                     "accession_not_in_uniprot":
                                         "synthetic ligand or receptor-chain placeholder"}.get(
                                 cls, "rejected partner class")})
            continue
        if not p["gene_symbol"] or not p["ensembl_gene"]:
            cls = "human_protein_no_single_ensembl_gene"
            counts[cls] = counts.get(cls, 0) + 1
            rejected.append({"name": p["name"], "accession": acc, "partner_class": cls,
                             "organism": p["organism"],
                             "why": "no non-empty primary gene name mapping to a single Ensembl gene"})
            continue
        dep = _dependency(p, cell_line)
        if dep is None:
            cls = "human_protein_no_essentiality"
            counts[cls] = counts.get(cls, 0) + 1
            rejected.append({"name": p["name"], "accession": acc, "partner_class": cls,
                             "organism": p["organism"],
                             "why": f"no dependency value exists for {cell_line}"})
            continue
        admitted.append({
            "name": p["name"], "accession": acc, "gene_symbol": p["gene_symbol"],
            "partner_class": "human_protein", "organism": p["organism"], "taxid": p["taxid"],
            "ensembl_gene": p["ensembl_gene"],
            "gene_effect": dep["gene_effect"],
            "essentiality_in_line": dep["dependency"],
            "essentiality_source": dep["source"],
            "essentiality_read_method": dep["read_method"],
            "n_stopgain_guides": dep["n_stopgain_guides"],
            "low_n_do_not_quote": dep["low_n_do_not_quote"],
            "route_id": _route_for(p["gene_symbol"]),
            "read_method": "FULL (PDBe Graph API record read by script, via "
                           "features/interface_residues.csv)",
        })
    return admitted, rejected, counts


def _abstain_reason(counts: dict, iface: dict | None) -> str:
    """Typed abstention reason, in the wording the curated table uses."""
    if iface is None or not iface["partner_accessions"]:
        return "no_interface_annotation_at_this_residue"
    order = ["non_human_orthologue_or_pathogen", "not_a_named_protein",
             "human_protein_no_essentiality", "human_protein_no_single_ensembl_gene",
             "accession_not_in_uniprot"]
    parts = [f"{k}={counts[k]}" for k in order if counts.get(k)]
    if not parts:
        return "no_admitted_partner_at_this_residue"
    return "partners_present_but_" + "+".join(parts)


# ===========================================================================
# Q2's per-line switch, consulted and quoted (never silently applied)
# ===========================================================================
def _q2_switch(bun: Bundle, cell_line: str) -> dict:
    s = bun.switch[cell_line]
    return {
        "cell_line": cell_line,
        "primed_verdict": s["primed_verdict"],
        "p53_route_permitted": s["p53_route_permitted"],
        "bax_bak_route_permitted": s["bax_bak_route_permitted"],
        "routes_enabled": s["routes_enabled"],
        "routes_vetoed": s["routes_vetoed"],
        "switch_rests_on": s["switch_rests_on"],
        "rests_on": "cited" if "cited" in s["switch_rests_on"].lower() else "measured",
        "p53_route_provisional": "provisional" in s["p53_route_permitted"].lower(),
        "source": "aiscientist/track3-network/data/cell_line_switch.csv (Q2), read FULL by script",
    }


def _p53_consultation(q2: dict) -> dict:
    """Clause 4 of the cell-2 veto: where the provisional route is p53-dependent, Q2's veto
    for this line is consulted and QUOTED, and MELJUSO's silence is not converted into a
    wild-type call."""
    perm = q2["p53_route_permitted"].strip().lower()
    if perm.startswith("no"):
        state = "p53_route_vetoed_by_Q2"
    elif perm.startswith("yes"):
        state = "p53_route_permitted_by_Q2"
    else:
        state = "p53_route_unknown_Q2_refuses_to_veto"
    return {
        "state": state,
        "provisional": q2["p53_route_provisional"],
        "quoted_p53_status": _q2_status_quote(q2),
        "quoted_routes_vetoed": q2["routes_vetoed"],
        "note": ("Q2 explicitly REFUSES to veto in MELJUSO because that line's TP53 status rests on "
                 "a database being silent rather than on a record of wild type. Silence is not a "
                 "wild-type call." if q2["cell_line"] == "MELJUSO" else
                 "Q2's p53 veto rests on genotype, not on a functional p53 assay for this line."),
    }


def _q2_status_quote(q2: dict) -> str:
    return q2["routes_vetoed"]


# ===========================================================================
# propagate()
# ===========================================================================
def propagate(gene: str, position: int, ref_aa: str, alt_aa: str, cell_line: str,
              root: str | None = None, allow_proto5: bool = False) -> dict:
    """Residue -> sub-interactome -> line-specific route, abstaining explicitly.

    Returns a dict with the keys the specification names, plus named extras. `cannot_say`
    is non-empty on EVERY call, including successful ones.
    """
    bun = bundle(root)
    gene = gene.strip()
    ref_aa = ref_aa.strip().upper()
    alt_aa = alt_aa.strip().upper()
    position = int(position)
    cl = cell_line.strip().upper().replace("-", "").replace(" ", "")
    alias = {"HAP1": "HAP1", "MELJUSO": "MELJUSO", "MELJUSO1": "MELJUSO", "OVCAR8": "OVCAR8",
             "NIHOVCAR8": "OVCAR8", "HA1E": "HA1E", "HA1EM": "HA1E", "H1AE": "HA1E", "A375": "A375"}
    if cl not in alias:
        raise ValueError(f"unknown cell_line {cell_line!r}; this skill knows exactly "
                         f"{', '.join(LINES)} (synonyms: HAP-1, MEL-JUSO, OVCAR-8/NIH:OVCAR-8, "
                         f"HA-1E/H1AE/HA1E-M, A-375). It never defaults to a line.")
    cell_line = alias[cl]

    key = (gene, position, ref_aa, alt_aa, cell_line)
    row = bun.rows.get(key)
    iface = bun.interfaces.get((gene, position))
    q2 = _q2_switch(bun, cell_line)

    is_proto5 = _b(row["is_proto5_test_target"]) if row else (gene in PROTO5_TARGET_GENES)

    names = iface["partner_names"] if iface else []
    accs = iface["partner_accessions"] if iface else []
    admitted, rejected, counts = _admit(bun, accs, names, cell_line)

    out: dict = {
        # ---- the row asked about -------------------------------------------------------
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "cell_line": cell_line,
        "change": f"{ref_aa}{position}{alt_aa}",
        "row_in_our_screen": row is not None,
        "is_proto5_test_target": is_proto5,
        "protein_length": bun.lengths.get(gene),
        "protein_sequence_id": bun.sequence_ids.get(gene),
        # ---- the contract keys ---------------------------------------------------------
        "abstain": True,
        "abstain_reason": None,
        "partners": [],
        "partner_essentiality_in_line": None,
        "partner_essentiality_source": None,
        "propagation_score": None,
        "score_minus_gene_mean": None,
        "route_id": None,
        "route_bank_status": ROUTE_BANK_STATUS,
        "cell_line_switch_measured": q2["primed_verdict"],
        "evidence": [],
        "cannot_say": [],
        # ---- named extras --------------------------------------------------------------
        "ships_as": "mechanism_annotator_and_cell_2_veto",
        "propagation_score_is_scoreable": False,
        "n_named_partners_at_residue": len(set(accs)),
        "n_admitted_partners": 0,
        "rejected_partners": rejected,
        "route_ids_all_admitted": [],
        "annotation": None,
        "veto": None,
        "q2_cell_line_switch": q2,
        "cell_line_switch_deprecated_propagation_column":
            (row["cell_line_switch_measured"] if row else None),
        "gene_line_mean_score": None,
        "n_reached_rows_in_gene_line": _i(row["n_reached_rows_in_gene_line"]) if row else None,
        "score_withheld_constant_within_gene_line": False,
        "lfc_mean_both_editors_pooled": _f(row["lfc_mean"]) if row else None,
        "n_guides": _i(row["n_guides"]) if row else None,
        "scorability": None,
        "residue_annotation_flags": None,
    }

    if iface:
        out["residue_annotation_flags"] = {
            "at_biological_interface": iface["at_biological_interface"],
            "at_self_interface": iface["at_self_interface"],
            "contacts_crystallisation_tool_only": iface["contacts_crystallisation_tool_only"],
            "at_ligand_site": iface["at_ligand_site"],
            "at_metal_or_ion_site": iface["at_metal_or_ion_site"],
            "tool_partners_at_this_residue": iface["tool_partners"],
            "ligands_at_this_residue": iface["ligands"],
            "annotation_is_observed_not_predicted": iface["observed_not_predicted"],
            "read_method": iface["read_method"],
        }

    # ---- Q1's attributability verdict, reported alongside (never used as a label) -------
    sc = bun.scorability.get(key)
    if sc:
        out["scorability"] = {
            "verdict": sc["verdict"], "n_guides": _i(sc["n_guides"]),
            "n_guides_isolating": _i(sc["n_guides_isolating"]),
            "category": sc["category"],
            "means": "a guide in the library makes exactly this one amino-acid change and no "
                     "non-amino-acid edit" if sc["verdict"] == "measured" else
                     "no guide isolates this change, so its LFC may belong to a bystander edit",
            "does_not_mean": "does not mean the edit happened; every verdict is about "
                             "attributability, never occurrence (D-045, D-051)",
        }

    # ---- abstain -----------------------------------------------------------------------
    if not admitted:
        out["abstain_reason"] = _abstain_reason(counts, iface)
        out["annotation"] = _abstain_sentence(out, iface, rejected, cell_line)
        out["cannot_say"] = _cannot_say(out, admitted, q2, is_proto5)
        out["veto"] = {"fires": False, "why_not":
                       "clause 1 fails: this residue has no admitted human partner, so the tool "
                       "would be speaking from ignorance. An abstention is not a veto and is not "
                       "evidence of tolerance."}
        return out

    # ---- reached ------------------------------------------------------------------------
    admitted.sort(key=lambda p: (-p["essentiality_in_line"], p["gene_symbol"] or ""))
    top = admitted[0]
    score = top["essentiality_in_line"]
    gl_mean = bun.gene_line_mean.get((gene, cell_line))
    constant = (gene, cell_line) in bun.constant_gene_lines

    out.update({
        "abstain": False,
        "abstain_reason": None,
        "partners": admitted,
        "n_admitted_partners": len(admitted),
        "partner_essentiality_in_line": score,
        "partner_essentiality_source": top["essentiality_source"],
        "propagation_score": score,
        "route_id": top["route_id"],
        "route_ids_all_admitted": sorted({p["route_id"] for p in admitted}),
        "gene_line_mean_score": gl_mean,
        "score_withheld_constant_within_gene_line": constant,
    })
    if gl_mean is not None and not constant:
        out["score_minus_gene_mean"] = round(score - gl_mean, 6)

    out["evidence"] = _evidence(out, admitted, iface, q2)
    out["annotation"] = _annotation_sentence(out, top, iface, cell_line)
    out["veto"] = _veto(out, admitted, q2, is_proto5)
    out["cannot_say"] = _cannot_say(out, admitted, q2, is_proto5)
    return out


# ===========================================================================
# 6a. The mechanism annotator (the task-3 use)
# ===========================================================================
def _annotation_sentence(out: dict, top: dict, iface: dict, cell_line: str) -> str:
    src = ("DepMap via Open Targets Platform, read FULL by script, 2026-12-02; no DepMap release "
           "version is available because the portal served a bot check"
           if top["essentiality_source"].startswith("DepMap") else
           f"our own BE3 base-editing screen, nonsense mean minus silent mean, same gene and line, "
           f"resting on {top['n_stopgain_guides']} stop-gain guides")
    s = (f"{out['gene']} {out['change']} sits at a contact observed in deposited structures with "
         f"{top['name']} ({top['accession']}, Homo sapiens), and {cell_line} depends on "
         f"{top['gene_symbol']} at a gene effect of {top['gene_effect']:.4f} ({src}). "
         f"This is a CANDIDATE lost contact, not a measured one: nothing here shows the contact was "
         f"lost, only that the residue participates in one.")
    if top["low_n_do_not_quote"]:
        s += (f" DO NOT QUOTE this dependency as a measurement: it rests on "
              f"{top['n_stopgain_guides']} stop-gain guides, and D-308 withdrew a +0.586 result "
              f"built on 3 fatal calls.")
    if len(out["partners"]) > 1:
        others = ", ".join(f"{p['gene_symbol']} ({p['essentiality_in_line']:.4f})"
                           for p in out["partners"][1:])
        s += f" Other admitted partners at this residue: {others}."
    nrej = len(out["rejected_partners"])
    if nrej:
        s += (f" {nrej} further partner mention(s) at this residue were rejected: "
              + "; ".join(f"{r['name']} [{r['partner_class']}]" for r in out["rejected_partners"])
              + ".")
    return s


def _abstain_sentence(out: dict, iface, rejected, cell_line: str) -> str:
    g, ch = out["gene"], out["change"]
    r = out["abstain_reason"]
    if r == "no_interface_annotation_at_this_residue":
        if iface is None:
            return (f"ABSTAIN. {g} {ch}: position {out['position']} is not in "
                    f"features/interface_residues.csv at all, so no observed-contact annotation "
                    f"exists for it. This is a statement about what has been deposited and measured, "
                    f"not about the residue.")
        return (f"ABSTAIN. {g} {ch}: no deposited structure places any partner at this residue. "
                f"That is a property of what has been crystallised, not an absence of partners.")
    return (f"ABSTAIN. {g} {ch}: {out['n_named_partners_at_residue']} partner mention(s) exist at "
            f"this residue but none is admissible - " +
            "; ".join(f"{x['name']} [{x['partner_class']}]: {x['why']}" for x in rejected) +
            f". No chain to {cell_line} can be stated.")


# ===========================================================================
# 6b. The cell-2 veto
# ===========================================================================
def _veto(out: dict, admitted: list, q2: dict, is_proto5: bool) -> dict:
    c1 = len(admitted) >= 1
    c2 = all(p["essentiality_in_line"] == 0.0 for p in admitted)
    c3 = not is_proto5
    p53_routes = [p for p in admitted if p["route_id"] == "R-P53-DEPENDENT(provisional)"]
    cons = _p53_consultation(q2) if p53_routes else None
    c4 = True if cons is None else True  # clause 4 is a duty to consult and quote, not a gate
    fires = c1 and c2 and c3
    v = {
        "fires": fires,
        "claim": ("No partner this residue is known to contact is one this cell line needs."
                  if fires else None),
        "not_claim": "This is NOT 'this change is tolerated'. It is a statement about the partners "
                     "this residue is KNOWN to contact, in a line whose dependencies are cited, "
                     "not measured by us.",
        "clauses": {
            "1_at_least_one_admitted_human_partner": c1,
            "2_every_admitted_partner_dependency_is_zero_after_clip": c2,
            "3_row_is_not_on_a_test_box_target": c3,
            "4_q2_consulted_where_route_is_p53_dependent": c4,
        },
        "which_clause_failed": None,
        "q2_p53_consultation": cons,
        "max_dependency_among_admitted": max(p["essentiality_in_line"] for p in admitted),
    }
    if not fires:
        failed = [k for k, val in v["clauses"].items() if not val]
        v["which_clause_failed"] = failed
        if not c2:
            v["why_not"] = (f"clause 2 fails: the most-depended-on admitted partner is "
                            f"{admitted[0]['gene_symbol']} at dependency "
                            f"{admitted[0]['essentiality_in_line']:.4f}, so knocking a contacted "
                            f"partner out does slow this line.")
        elif not c3:
            v["why_not"] = ("clause 3 fails: this row is on an ffff-proto5 target and must not be "
                            "scored or vetoed.")
    return v


# ===========================================================================
# evidence and cannot_say
# ===========================================================================
def _evidence(out: dict, admitted: list, iface: dict, q2: dict) -> list:
    ev = [{
        "claim": f"{out['gene']} residue {out['position']} participates in an observed "
                 f"protein-protein contact.",
        "source": "features/interface_residues.csv, derived from PDBe experimental structures",
        "read_method": iface["read_method"],
        "observed_not_predicted": iface["observed_not_predicted"],
        "limit": "one hop SECONDHAND: no PDB entry was opened and the PDBe Graph API was not called "
                 "in this unit. Whether a deposited contact is a functional interface or a crystal-"
                 "lattice artefact is inherited from D-305's tool-partner flag, not tested here.",
    }]
    for p in admitted:
        ev.append({
            "claim": f"{out['cell_line']} depends on {p['gene_symbol']} ({p['accession']}) at a "
                     f"gene effect of {p['gene_effect']:.4f}.",
            "source": p["essentiality_source"],
            "read_method": p["essentiality_read_method"],
            "n_stopgain_guides": p["n_stopgain_guides"],
            "low_n_do_not_quote": p["low_n_do_not_quote"],
            "limit": ("no DepMap release version is available: the portal served a Cloudflare bot "
                      "check on 2026-12-02 and was tagged NOT-OPENED"
                      if p["essentiality_source"].startswith("DepMap") else
                      "a stop-gain-minus-silent contrast in a base-editing screen is a DIFFERENT "
                      "quantity from a knockout gene effect"),
        })
    ev.append({
        "claim": f"{out['cell_line']}'s route switch: {q2['primed_verdict']}",
        "source": q2["source"],
        "read_method": "FULL (Q2's deliverable read by script)",
        "rests_on": q2["rests_on"],
        "limit": "recorded, not applied: it filters nothing here.",
    })
    return ev


def _cannot_say(out: dict, admitted: list, q2: dict, is_proto5: bool) -> list:
    cs = [CS_COVERAGE, CS_NOT_LOST, CS_NOT_DEATH, CS_NO_ROUTE, CS_DEPMAP, CS_SECONDHAND,
          CS_SWITCH, CS_NOT_PREDICTOR, CS_UNCENTRED, CS_SWITCH_CITED, CS_ONE_WITNESS,
          CS_ZERO_PARTNERS, CS_ONE_SIDED, CS_BUCKET, CS_NOT_VAL]
    if out["lfc_mean_both_editors_pooled"] is not None:
        cs.append(CS_EDITOR_POOLED)
    for p in admitted:
        if p["n_stopgain_guides"] is not None:
            cs.append(CS_LOW_N.format(n=p["n_stopgain_guides"]))
    if out["score_withheld_constant_within_gene_line"]:
        cs.append(CS_CONSTANT)
    if is_proto5:
        cs.append(CS_PROTO5)
    if out["gene"] == "HNRNPU":
        cs.append("HNRNPU: 0 of 87 measured positions carry an observed biological interface, so "
                  "this tool can say NOTHING about any HNRNPU residue. It is one of six panel genes "
                  "with no PDB partner data at all.")
    # Deduplicate while keeping order; a clause repeated is not a clause said twice.
    seen, outl = set(), []
    for c in cs:
        if c not in seen:
            seen.add(c)
            outl.append(c)
    return outl


# ===========================================================================
# Self-test: the failure-mode guards from T3-Q4-SPEC.md section 8
# ===========================================================================
def selftest(root: str | None = None) -> int:
    def line(label, ok, extra=""):
        dots = "." * max(1, 55 - len(label))
        print(f"[assert] {label} {dots} {'PASS' if ok else 'FAIL'}{(' ' + extra) if extra else ''}")
        return 0 if ok else 1

    bad = 0
    bun = bundle(root)
    reached_rows = [r for r in bun.rows.values() if not _b(r["abstain"])]
    print(f"[load]  propagation rows {len(bun.rows)} | reached {len(reached_rows)} | "
          f"partners {len(bun.partners)} | interface residues {len(bun.interfaces)}")

    bad += line("rows sourced to our own screen == 52", bun.n_ourscreen_sourced == 52)
    bad += line("partner_class counts 164/35/3/4",
                bun.partner_class_counts == {"human_protein": 164,
                                             "non_human_orthologue_or_pathogen": 35,
                                             "not_a_named_protein": 3,
                                             "accession_not_in_uniprot": 4})
    human = [p for p in bun.partners.values() if p["partner_class"] == "human_protein"]
    bad += line("every admitted partner taxid == 9606",
                all(p["taxid"] == "9606" for p in human), f"({len(human)} accessions)")

    scored = [r for r in bun.rows.values() if not _b(r["is_proto5_test_target"])]
    n_abst = sum(1 for r in scored if _b(r["abstain"]))
    rate = n_abst / len(scored)
    bad += line("abstention on scored set == 90.7%", abs(rate - 0.907) < 0.001,
                f"({rate:.2%}, {n_abst}/{len(scored)})")
    bad += line("score_minus_gene_mean null wherever abstain",
                all(r["score_minus_gene_mean"] == "" for r in bun.rows.values() if _b(r["abstain"])))
    genes = sorted({r["gene"] for r in bun.rows.values()})
    bad += line("protein length non-zero for all 47 genes",
                len(genes) == 47 and all(bun.lengths.get(g, 0) > 0 for g in genes))
    n_p5 = sum(1 for r in bun.rows.values() if _b(r["is_proto5_test_target"]))
    bad += line("no proto5 row enters any score", n_p5 == 2376 and len(scored) == 13946,
                f"({n_p5} quarantined)")

    # Recomputation must reproduce the curated table's score on every reached row. This is
    # the check that the admission rule in this file is the rule the table was built with.
    agree = dis = 0
    examples = []
    for k, r in bun.rows.items():
        if _b(r["abstain"]):
            continue
        res = propagate(*k, root=root)
        want = _f(r["propagation_score"])
        if (not res["abstain"]) and want is not None and abs(res["propagation_score"] - want) < 1e-6:
            agree += 1
        else:
            dis += 1
            if len(examples) < 3:
                examples.append((k, want, res.get("propagation_score"), res["abstain_reason"]))
    bad += line("recomputed score == table score on reached rows", dis == 0,
                f"({agree}/{agree + dis})")
    if examples:
        for e in examples:
            print("          mismatch:", e)

    hn = [k for k in bun.rows if k[0] == "HNRNPU"]
    hn_abst = sum(1 for k in hn if propagate(*k, root=root)["abstain"])
    bad += line("HNRNPU abstains on every row", hn and hn_abst == len(hn), f"({hn_abst}/{len(hn)})")

    cases = [("ARNT", 136, "V", "I", "A375"), ("ARNT", 110, "T", "I", "A375"),
             ("HNRNPU", 741, "R", "C", "HAP1"), ("BAX", 20, "M", "T", "HAP1")]
    all_cs = True
    for c in cases:
        try:
            res = propagate(*c, root=root)
        except Exception as exc:                                # pragma: no cover
            print(f"[case]  {c} -> RAISED {exc}")
            bad += 1
            continue
        tag = (f"reached, score {res['propagation_score']:.4f}, "
               f"{res['n_admitted_partners']} admitted of {res['n_named_partners_at_residue']} named, "
               f"route {res['route_id']}" if not res["abstain"]
               else f"abstain: {res['abstain_reason']}")
        print(f"[case]  {c[0]} {c[2]}{c[1]}{c[3]} {c[4]} -> {tag}")
        all_cs = all_cs and bool(res["cannot_say"])
    bad += line(f"cannot_say non-empty on all {len(cases)} cases", all_cs)

    try:
        propagate("ARNT", 136, "V", "I", "HELA", root=root)
        bad += line("unknown cell line raises ValueError", False)
    except ValueError:
        bad += line("unknown cell line raises ValueError", True)

    print(f"[guard] constant-within-(gene,line) groups: {len(bun.constant_gene_lines)} of "
          f"{bun.n_gene_line_groups} -> score_minus_gene_mean withheld")
    print("ALL CHECKS PASSED" if bad == 0 else f"{bad} CHECK(S) FAILED")
    return 1 if bad else 0


# ===========================================================================
# CLI
# ===========================================================================
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="propagate",
        description="Residue -> sub-interactome -> line-specific route, abstaining explicitly. "
                    "Ships as a task-3 mechanism annotator and the cell-2 veto, NOT as a predictor: "
                    "its within-gene score shows no association with lethality at adequate power by "
                    "three measures.")
    ap.add_argument("--gene")
    ap.add_argument("--position", type=int)
    ap.add_argument("--ref", help="reference amino acid, one letter")
    ap.add_argument("--alt", help="substituted amino acid, one letter")
    ap.add_argument("--cell-line", help="one of " + ", ".join(LINES))
    ap.add_argument("--root", help="project root (default: inferred from this file's location)")
    ap.add_argument("--selftest", action="store_true", help="run the load-time and rule guards")
    ap.add_argument("--brief", action="store_true", help="print the annotation sentence only")
    a = ap.parse_args(argv)

    if a.selftest:
        return selftest(a.root)
    if not all([a.gene, a.position, a.ref, a.alt, a.cell_line]):
        ap.error("--gene, --position, --ref, --alt and --cell-line are all required "
                 "(or use --selftest)")
    res = propagate(a.gene, a.position, a.ref, a.alt, a.cell_line, root=a.root)
    if a.brief:
        print(res["annotation"])
    else:
        print(json.dumps(res, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
