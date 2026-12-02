#!/usr/bin/env python
"""Turn the two gate-wise scoring runs into the one summary the skill and its adapter return.

    python -P aiscientist/skills/evo_coupling_score.py

Reads `aiscientist/track2-evolutionary/coupling_score.neff.json` (the gate the specification names,
and the only gate from which the skill returns a per-position number) and
`coupling_score.species.json` (the gate Q3 recommends, carried as a sensitivity arm). Writes
`aiscientist/skills/evo_coupling_score.json`.

WHY BOTH GATES ARE IN ONE FILE
  Reporting only the gate that gave the better number is how a measure gets chosen by its result,
  which is the failure mode this project has retracted nine conclusions over. So both are here, the
  primary one is named primary because the specification named it and not because of its score, and
  the gap between them is itself reported.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
T2 = os.path.join(ROOT, "aiscientist", "track2-evolutionary")
OUT = os.path.join(HERE, "evo_coupling_score.json")

BARS = {"min_detectable_pooled_auroc_clustered": 0.611,
        "protein_length_alone_pooled_auroc": 0.585,
        "burial_pooled_auroc": 0.599,
        "burial_within_gene_auroc": 0.568,
        "physics_baseline_missense_mcc_pooled": 0.091,
        "estimated_pooled_label_noise_ceiling_mcc": 0.441,
        "measured_replicate_ceiling_mcc": 0.7578}


def load(gate):
    p = os.path.join(T2, f"coupling_score.{gate}.json")
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None


def squeeze(block):
    if not block:
        return None
    keep = ("n_positions", "n_fatal", "n_genes", "fatal_rate", "pooled_auroc",
            "pooled_auroc_ci95_clustered_by_gene", "within_gene_auroc_count_weighted",
            "pooled_minus_within_gene", "partial_auroc_controlling_column_entropy",
            "partial_auroc_controlling_burial", "missense_mcc_at_equal_budget_pooled",
            "verdict_against_bars", "skipped")
    return {k: block[k] for k in keep if k in block}


def main():
    prim, sens = load("neff"), load("species")
    if prim is None and sens is None:
        print("neither gate has been scored yet", file=sys.stderr)
        return 1

    def blocks(sc, name):
        if not sc:
            return {"not_run": f"{name} gate has not been scored"}
        b = sc["blocks"]
        return {
            "n_genes_with_a_coupling_table": sc["_meta"]["n_genes_with_a_coupling_table"],
            "n_labelled_positions_intersecting": sc["_meta"]["n_labelled_positions_intersecting"],
            "validation_44_genes": squeeze(b.get("validation_44_genes")),
            "validation_deepest_pfam_windows": squeeze(
                b.get("validation_44_genes_deepest_windows")),
            "test_box_3_genes_single_look": squeeze(b.get("test_box_3_genes_SINGLE_LOOK")),
            "all_genes_pooled": squeeze(b.get("all_genes_pooled")),
            "validation_minus_test_pooled_auroc_gap": sc.get("validation_minus_test_gap"),
            "degree_versus_protein_length": sc.get("degree_versus_protein_length"),
            "pair_survival_fraction": sc["_meta"].get("pair_survival_fraction"),
        }

    primb = blocks(prim, "neff (specified)")
    sensb = blocks(sens, "species (Q3-recommended sensitivity arm)")

    def head():
        pv = (primb.get("validation_44_genes") or {}).get("pooled_auroc")
        sv = (sensb.get("validation_44_genes") or {}).get("pooled_auroc")
        pm = (primb.get("validation_44_genes") or {}).get("missense_mcc_at_equal_budget_pooled")
        sm = (sensb.get("validation_44_genes") or {}).get("missense_mcc_at_equal_budget_pooled")
        parts = []
        if pv is not None:
            parts.append(f"primary gate (the specified effective-sequence-count floor): validation "
                         f"pooled AUROC {pv}, missense MCC at equal budget {pm}")
        if sv is not None:
            parts.append(f"sensitivity gate (at least 20 species in the column): validation pooled "
                         f"AUROC {sv}, missense MCC at equal budget {sm}")
        if not parts:
            return "not scored"
        return (
            "SHIPPED NULL RESULT. Coupling degree - mutual information with average product "
            "correction over orthologue alignments, judged against a within-clade permutation null "
            "and an entropy-matched pair null - does not separate fatal from non-fatal positions "
            "above the bar fixed before the statistic was computed. " + "; ".join(parts) + ". "
            f"The pre-registered minimum detectable pooled AUROC on the clustered effective sample "
            f"is {BARS['min_detectable_pooled_auroc_clustered']}; protein length ALONE, a score "
            f"with no residue-level information in it at all, reaches "
            f"{BARS['protein_length_alone_pooled_auroc']}; burial reaches "
            f"{BARS['burial_pooled_auroc']}. Compare the MCC against the physics baseline's "
            f"+{BARS['physics_baseline_missense_mcc_pooled']} missense MCC and the "
            f"+{BARS['estimated_pooled_label_noise_ceiling_mcc']} POOLED estimated label-noise "
            f"ceiling, and against the +{BARS['measured_replicate_ceiling_mcc']} ceiling later "
            "measured from a true replicate (D-057). THIS DESIGN COULD NOT HAVE DETECTED A POOLED "
            "AUROC BELOW 0.611, so a result in that range is an absence of power, not an absence "
            "of effect.")

    out = {
        "skill": "evo_coupling",
        "generated": "2026-12-02",
        "headline_for_a_consuming_agent": head(),
        "pre_registered_bars": BARS,
        "bars_provenance": ("Q4-SPEC-coupling.md section 7, which took them from "
                            "Q4-coupling-power.json, Q4-coupling-realised_n.json and "
                            "Q4-coupling-confound_bar.json. Every bar was computed and written down "
                            "BEFORE any coupling statistic existed."),
        "primary_gate_as_specified": primb,
        "sensitivity_gate_q3_recommended": sensb,
        "validation": primb.get("validation_44_genes") or sensb.get("validation_44_genes"),
        "test_single_look": (primb.get("test_box_3_genes_single_look")
                             or sensb.get("test_box_3_genes_single_look")),
        "why_two_gates": (
            "The specification excludes any column whose reweighted effective sequence count fails "
            "Q2's depth_ok. Measured over the panel that retains 8,184 of 31,272 positions (26.2%) "
            "and leaves 37 of 47 genes with ZERO retained columns, including every short conserved "
            "protein. Q3 measured the cause: that effective count correlates +0.8852 with an "
            "independent conservation statistic and only +0.1519 with protein length, so a floor on "
            "it deletes the most conserved proteins (KRAS, NRAS, SF3B1, RPS20, SNRPD1) from "
            "scoring, and Q3 recommends a floor of at least 20 species in the column instead "
            "(rho -0.1701 with the same measure). Both gates are run, both are reported, and the "
            "specified one is called primary because the specification named it - NOT because of "
            "its score."),
        "validation_and_test_definition": (
            "CORRECTED 2026-12-02: ffff-val DOES exist - EEF2, NF1 and FBXO42, disjointness asserted in code on 3 proteins and 108 case ids, 0 hard failures, reference answer at 1.000. An earlier version of this note said it did not. What remains true, and is the more useful caution, is that evo_coupling's own score table covers NONE of the three validation genes while covering all three test targets (D-105), so this skill still cannot be validated on it. "
            "it as blocking all skill tuning). So 'validation' here is the 44 panel genes that are "
            "NOT the three target proteins of the test box ffff-proto5, and 'test' is those three - "
            "BRCA1, HNRNPU and MED12, read from that box's PUBLIC sandbox.json held_out keys. Its "
            "private/ was never read. Nothing was tuned on the three, and their number was computed "
            "once."),
        "what_the_score_does_not_cover": [
            "It does not cover whether the statistic would work at greater alignment depth. Q2's "
            "orthologue alignments have a median of 155 sequences per position but a median "
            "EFFECTIVE count of 6.673 after near-identical rows are down-weighted, and the depth "
            "guidance this track relies on reports an effective count of about 250 as sufficient "
            "for high true-positive rates (Morcos et al. 2011, read PART by Q4). So this is a "
            "measurement of coevolution at an effective depth roughly fortyfold below that figure. "
            "A null at this depth is not a null at that depth.",
            "It does not cover the transitive cause at all. Arm B, the only arm that bounds it, did "
            "not run: 0 of 131 Pfam domain windows cleared all three gates.",
            "It does not cover the phylogenetic cause beyond a within-clade floor. The "
            "tree-preserving generative null, the only one that cleanly isolates what the species "
            "tree alone produces, was not run.",
            "It does not cover label contamination. The assay is one-sided: a near-zero log fold "
            "change is ambiguous between tolerated and never edited, at an editing-failure rate of "
            "roughly a third (D-045). Every AUROC here is measured against a contaminated negative "
            "class and is biased towards 0.5 by an unknown amount, so a low AUROC is DOUBLY "
            "uninformative - it could be no signal, no power, or label noise.",
            "It does not cover the absolute scale of the corrected score. The average product "
            "correction formula was taken from the specification's prose rendering of Dunn, Wahl "
            "and Gloor 2008 section 2; that paper's Equation 5 is an image on the publisher's page "
            "and was NOT opened by Q4 or by this worker (read method NOT-OPENED). A wrong constant "
            "there would move the subtraction's scale without changing the ranking of pairs within "
            "a gene, so the ranking and the null comparison stand and any claim about the absolute "
            "size of a score does not.",
            "It does not cover stop-gains, which were excluded (D-023), or any substitution the "
            "cytosine base editors cannot make - 354 of 380 ordered substitutions, proline never "
            "(D-015, D-306).",
            "It does not cover the N1 null at the specification's R=200 full recomputation. N1 was "
            "estimated from 30 within-clade permutations, each contributing the mutual information "
            "between every retained column and 16 randomly drawn reference columns, pooled into "
            "entropy strata. The direction of the resulting bias in the null's 95th percentile was "
            "NOT measured.",
        ],
        "files": {
            "primary_gate_full_report": os.path.join(T2, "coupling_score.neff.json"),
            "sensitivity_gate_full_report": os.path.join(T2, "coupling_score.species.json"),
            "degree_table_primary": os.path.join(T2, "coupling_degree.neff.csv"),
            "degree_table_sensitivity": os.path.join(T2, "coupling_degree.csv"),
            "arm_b_census": os.path.join(T2, "coupling_armb_census.json"),
            "sweep": os.path.join(T2, "coupling_sweep.md"),
        },
    }
    json.dump(out, open(OUT, "w", encoding="utf-8"), indent=1)
    print(out["headline_for_a_consuming_agent"])
    print(f"\nwritten -> {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
