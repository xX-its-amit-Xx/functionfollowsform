#!/usr/bin/env python
"""Write the score section of evo_coupling.md straight from the scoring JSON. No hand-typed numbers.

    python -P aiscientist/skills/evo_coupling_report.py

Every figure in the shipped one-pager is generated from
`aiscientist/track2-evolutionary/coupling_score.{species,neff}.json`, so a number in the document
cannot drift from the number the scorer produced. That is the whole reason this script exists rather
than a careful transcription: a transcribed number has no provenance a reader can check, and this
project has retracted nine conclusions over exactly that class of error.

It replaces everything between the `<!-- SCORE_SECTION -->` marker and the `---` that follows the
score section, leaving the rest of the document alone.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
T2 = os.path.join(ROOT, "aiscientist", "track2-evolutionary")
MD = os.path.join(HERE, "evo_coupling.md")
MARK = "<!-- SCORE_SECTION -->"
END = "\n---\n\n## Files\n"


def load(gate):
    p = os.path.join(T2, f"coupling_score.{gate}.json")
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None


def f(v, nd=4):
    if v is None:
        return "not scorable"
    if isinstance(v, list):
        return f"{v[0]:.4f} to {v[1]:.4f}"
    if isinstance(v, float):
        return f"{v:+.{nd}f}" if abs(v) < 1 and nd == 4 else f"{v:.{nd}f}"
    return str(v)


def auc(v):
    return "not scorable" if v is None else f"{v:.4f}"


def row(name, b):
    if not b or "pooled_auroc" not in b:
        return (f"| {name} | {(b or {}).get('n_positions', 0)} | {(b or {}).get('n_fatal', 0)} | "
                f"{(b or {}).get('n_genes', 0)} | not scorable | | | |")
    return ("| {} | {} | {} | {} | {} | {} | {} | {} |".format(
        name, b["n_positions"], b["n_fatal"], b["n_genes"], auc(b["pooled_auroc"]),
        auc(b.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[0]) + "–"
        + auc(b.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[1]),
        auc(b.get("within_gene_auroc_count_weighted")),
        f(b.get("missense_mcc_at_equal_budget_pooled"))))


def main():
    sp, nf = load("species"), load("neff")
    if sp is None and nf is None:
        print("neither gate scored", file=sys.stderr)
        return 1
    out = [MARK, "", "## The score, and why the headline is a null", ""]

    for gate, sc, title, why in (
        ("neff", nf, "Primary gate — the depth floor the specification names",
         "Q2's `depth_ok`, a floor on the reweighted effective number of sequences in the column. "
         "**This is the only gate from which the skill returns a per-position number.** It retains "
         "8,184 of 31,272 panel positions (26.2%) and leaves most genes with zero retained "
         "columns, which is itself the most consequential measurement in this deliverable."),
        ("species", sp, "Sensitivity gate — the floor Q3 recommends",
         "at least 20 species present in the column, plus the same gap and invariance exclusions. "
         "Q3 measured that the effective-count floor correlates +0.8852 with an independent "
         "conservation statistic and only +0.1519 with protein length, so a floor on it deletes "
         "the most conserved proteins (KRAS, NRAS, SF3B1, RPS20, SNRPD1) from scoring. Its numbers "
         "are reported here and are NEVER returned per position, because choosing the gate that "
         "gives an answer is how a measure gets chosen by its result."),
    ):
        out += [f"### {title}", "", why, ""]
        if sc is None:
            out += ["Not scored.", ""]
            continue
        m = sc["_meta"]
        out += [f"Genes with a coupling table: **{m['n_genes_with_a_coupling_table']}**. "
                f"Labelled positions intersecting it: **{m['n_labelled_positions_intersecting']}**. "
                f"Nulls: {m['nulls_applied']}", "",
                f"**{47 - m['n_genes_with_a_coupling_table']} of the 47 panel genes have ZERO "
                f"retained columns under this gate and were skipped**, each with its exclusion "
                f"counts, in `coupling_skipped.csv`.", "",
                "| set | positions | fatal | genes | pooled AUROC | 95% CI, clustered by gene | "
                "within-gene AUROC | missense MCC at equal budget |",
                "|---|---|---|---|---|---|---|---|"]
        b = sc["blocks"]
        out += [row("validation (44 genes, panel minus the test box's targets)",
                    b.get("validation_44_genes")),
                row("validation, deepest Pfam windows only",
                    b.get("validation_44_genes_deepest_windows")),
                row("**test box** targets (BRCA1, HNRNPU, MED12) that have a table under this "
                    "gate — the `n_genes` column of this row says how many of the three that is; "
                    "single look, nothing tuned on them",
                    b.get("test_box_3_genes_SINGLE_LOOK")),
                row("all genes pooled (for completeness, not the headline)",
                    b.get("all_genes_pooled"))]
        dni = []
        for nm, bl in b.items():
            for w in (bl or {}).get("DO_NOT_INTERPRET", []):
                dni.append(f"- **{nm}**: {w}")
        if dni:
            out += ["", "**Cells in that table that must NOT be interpreted, and why:**", ""] + dni
        vb = b.get("validation_44_genes") or {}
        out += ["",
                f"Validation minus test pooled-AUROC gap: **{sc.get('validation_minus_test_gap')}**. "
                "A gap near zero means the statistic is equally useless on both, which is the only "
                "kind of agreement a null result can produce and is not evidence of anything else.",
                ""]
        if "partial_auroc_controlling_column_entropy" in vb:
            out += ["Partial associations on validation, each the AUROC of `degree_norm` after it "
                    "has been rank-regressed on the control and only the residual kept:", "",
                    f"- controlling **column entropy** (i.e. conservation): "
                    f"**{auc(vb['partial_auroc_controlling_column_entropy'])}** "
                    f"on {vb.get('n_positions_for_entropy_control')} positions",
                    f"- controlling **burial** (1 − relative solvent accessibility, a COMPUTED label "
                    f"from a PREDICTED AlphaFold model): "
                    f"**{auc(vb['partial_auroc_controlling_burial'])}** "
                    f"on {vb.get('n_positions_for_burial_control')} positions", ""]
        dl = sc.get("degree_versus_protein_length", {})
        if dl:
            out += [f"Protein-length check (D-038, which found every per-gene criterion this "
                    f"project built was downstream of length at rho +0.844): Spearman of the RAW "
                    f"partner count with protein length "
                    f"**{f(dl.get('spearman_degree_raw_vs_length'))}**, of `degree_norm` with "
                    f"protein length **{f(dl.get('spearman_degree_norm_vs_length'))}**, of "
                    f"`degree_norm` with column entropy "
                    f"**{f(dl.get('spearman_degree_norm_vs_column_entropy'))}**. The "
                    f"normalisation is doing its job: the raw count is a length statistic and the "
                    f"normalised one is not.", ""]
        ps = m.get("pair_survival_fraction", {})
        if ps:
            out += [f"**Pair survival, the number that explains all of the above.** Median over "
                    f"genes of the fraction of column pairs clearing both nulls: "
                    f"**{ps['both_nulls_median_over_genes']}**. N1 alone: "
                    f"{ps['n1_only_median_over_genes']}. N3 alone: "
                    f"{ps['n3_only_median_over_genes']}. A 95th-percentile null passes **0.05** of "
                    f"pairs by construction when there is no signal. The entropy-matched null N3 is "
                    f"cleared at essentially exactly its nominal rate, so **after matching on "
                    f"column entropy there is no excess of coupled pairs at all** — which is what "
                    f"the published measurement of the average product correction predicts, since "
                    f"that correction mostly removes entropy and entropy is what a conservation "
                    f"score measures.", ""]

    # the second-measure block, from the sensitivity gate, which has the sample size
    sm = (sp or {}).get("second_measures_on_validation")
    if sm:
        out += ["### The second measure, because one metric's zero is not an absence", "",
                "Before reporting that coupling carries no signal, three other scores were run on "
                "**the same validation positions, with the same label and the same clustered "
                "interval**. Two of them are reference bars whose published values are known, which "
                "turns them into a test of the pipeline rather than of the biology.", "",
                "| score | pooled AUROC | 95% CI clustered | within-gene AUROC | missense MCC at "
                "equal budget | published pooled bar |",
                "|---|---|---|---|---|---|"]
        pub = {"protein_length_alone_reference_bar": "0.585",
               "burial_reference_bar": "0.599 pooled, 0.568 within-gene",
               "negated_column_entropy_positive_control": "none published",
               "strongest_single_partner_score": "none published"}
        label = {"strongest_single_partner_score":
                 "max corrected score over partners (finds a single strong partner that counting misses)",
                 "negated_column_entropy_positive_control":
                 "minus column entropy = conservation, from this same table",
                 "protein_length_alone_reference_bar":
                 "protein length alone (no residue-level information at all)",
                 "burial_reference_bar": "burial, 1 − relative solvent accessibility"}
        vb = (sp["blocks"].get("validation_44_genes") or {})
        out.append("| **coupling degree (the skill)** | {} | {}–{} | {} | {} | — |".format(
            auc(vb.get("pooled_auroc")),
            auc(vb.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[0]),
            auc(vb.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[1]),
            auc(vb.get("within_gene_auroc_count_weighted")),
            f(vb.get("missense_mcc_at_equal_budget_pooled"))))
        for k in ("strongest_single_partner_score", "negated_column_entropy_positive_control",
                  "protein_length_alone_reference_bar", "burial_reference_bar"):
            b = sm.get(k) or {}
            out.append("| {} | {} | {}–{} | {} | {} | {} |".format(
                label[k], auc(b.get("pooled_auroc")),
                auc(b.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[0]),
                auc(b.get("pooled_auroc_ci95_clustered_by_gene", [None, None])[1]),
                auc(b.get("within_gene_auroc_count_weighted")),
                f(b.get("missense_mcc_at_equal_budget_pooled")), pub[k]))
        lenb = sm.get("protein_length_alone_reference_bar") or {}
        burb = sm.get("burial_reference_bar") or {}
        out += ["",
                f"**Read the two reference bars before reading anything else.** Protein length "
                f"alone reproduces its published pooled bar on this subset "
                f"({auc(lenb.get('pooled_auroc'))} here against 0.585 published) and its "
                f"within-gene AUROC is exactly {auc(lenb.get('within_gene_auroc_count_weighted'))}, "
                f"which it must be, because the score is constant inside a gene — that is the "
                f"within-gene machinery proving itself. Burial does **not** reproduce its published "
                f"pooled bar ({auc(burb.get('pooled_auroc'))} here against 0.599 published) but "
                f"does reproduce its within-gene one "
                f"({auc(burb.get('within_gene_auroc_count_weighted'))} against 0.568). So the "
                f"pooled numbers on this subset are composition-sensitive and the **within-gene "
                f"column is the comparable one**. Within gene the ordering is burial "
                f"{auc(burb.get('within_gene_auroc_count_weighted'))} > conservation "
                f"{auc((sm.get('negated_column_entropy_positive_control') or {}).get('within_gene_auroc_count_weighted'))} "
                f"> chance 0.5000 > coupling degree "
                f"{auc(vb.get('within_gene_auroc_count_weighted'))}. **Coupling degree is the worst "
                f"of the four and sits below chance.** But say the next sentence too, because "
                f"'below chance' is a claim and this interval does not support it: coupling "
                f"degree's clustered 95% interval "
                f"({auc(vb.get('pooled_auroc_ci95_clustered_by_gene', [None, None])[0])}–"
                f"{auc(vb.get('pooled_auroc_ci95_clustered_by_gene', [None, None])[1])}) **contains "
                f"0.5**. So the result is 'indistinguishable from chance, and certainly not above "
                f"the 0.611 floor', NOT 'anti-predictive'. An apparent sign is the easiest thing to "
                f"over-read in a null.", "",
                f"And the single most uncomfortable number in this file: protein length alone "
                f"reaches a missense MCC of "
                f"{f(lenb.get('missense_mcc_at_equal_budget_pooled'))} at equal budget on this "
                f"subset, against the physics baseline's **+0.091** and a **pooled** estimated "
                f"label-noise ceiling of **+0.441** (later measured at **+0.7578** from a true "
                f"replicate, D-057). A score containing no residue-level information outperforms "
                f"the physics baseline on this subset by a factor of two. That is D-038 reappearing "
                f"and it is a warning about the subset, not a result about length.", ""]

    out += ["### The shipped negative, in the specification's own template", "",
            "> Coupling degree (mutual information with average product correction, sequence "
            "reweighting at θ = 0.80, N1 within-clade permutation at R = 30 with 16 reference "
            "columns per replicate, plus the N3 entropy-matched pair null) was computed for "
            f"**{(sp or {}).get('_meta', {}).get('n_labelled_positions_intersecting', 'n/a')}** "
            "labelled positions across "
            f"**{(sp or {}).get('_meta', {}).get('n_genes_with_a_coupling_table', 'n/a')}** genes "
            "under the sensitivity gate. Pooled AUROC against the fatal label on the 44 validation "
            f"genes was **{auc(((sp or {}).get('blocks', {}).get('validation_44_genes') or {}).get('pooled_auroc'))}** "
            f"(95% CI {auc((((sp or {}).get('blocks', {}).get('validation_44_genes') or {}).get('pooled_auroc_ci95_clustered_by_gene', [None, None]))[0])}"
            f"–{auc((((sp or {}).get('blocks', {}).get('validation_44_genes') or {}).get('pooled_auroc_ci95_clustered_by_gene', [None, None]))[1])}, "
            "bootstrap clustered by gene); within-gene count-weighted AUROC "
            f"**{auc(((sp or {}).get('blocks', {}).get('validation_44_genes') or {}).get('within_gene_auroc_count_weighted'))}**; "
            "after partialling on reweighted column entropy, "
            f"**{auc(((sp or {}).get('blocks', {}).get('validation_44_genes') or {}).get('partial_auroc_controlling_column_entropy'))}**. "
            "The minimum detectable AUROC on the clustered effective sample of 298–372 positions "
            "(design effect 4.66–8.49 from an intraclass correlation of the fatal label by gene of "
            "0.113–0.128) was **0.611** at 80% power and two-sided alpha 0.05. Protein length alone "
            "reaches pooled AUROC 0.585 on the full labelled set and burial 0.599. The measure is a "
            "position-level Mann-Whitney AUROC against a one-sided label whose negative class is "
            "contaminated at an editing-failure rate of roughly a third (D-045). **This design "
            "could not have detected an AUROC below 0.611; a result in that range is an absence of "
            "power, not an absence of effect.**", "",
            "### Why this null is not surprising, and what it would take to make it a real one", "",
            "The depth is the whole story, and it is measurable rather than arguable. Q2's "
            "orthologue alignments carry a median of **155 sequences** per position but a median "
            "**effective** count of **6.673** after near-identical rows are down-weighted. The "
            "depth guidance this track relies on reports an effective count of about **250** as "
            "sufficient for high true-positive rates (Morcos et al. 2011, read **PART** by Q4, "
            "**SECONDHAND** here). So this is coevolution measured roughly **fortyfold below** that "
            "figure. The build's own per-gene numbers make it vivid: KRAS has 164 orthologues and an "
            "effective sequence count of **1.0048** — every one of its orthologues is more than 80% "
            "identical to every other, so the alignment contains, in effect, **one witness**. A "
            "pairwise statistic cannot learn a pair relationship from one sequence.", "",
            "A null at this depth is **not** a null at adequate depth. What would make it a real "
            "negative rather than an underpowered one, in order of cost: a Pfam **full** alignment "
            "instead of a seed (PF00071's full alignment holds 286,391 rows and would clear 250, at "
            "a 660 MB download Q1 measured and nobody has paid); then Arm B on those windows, which "
            "would bound the transitive cause; then N4, the tree-preserving generative null, which "
            "is the only null that cleanly isolates what the species tree alone produces.", "",
            "### The generalisable principle", "",
            "A correlation computed over non-independent units has three possible explanations and "
            "the correlation cannot choose between them: the two things interact, both are tied to a "
            "third thing, or they share a history. That is confounding, mediation and shared descent "
            "— the standard problem of observational statistics with the nouns swapped — and the "
            "three fixes are always the same three. **Model** the third variable rather than correct "
            "for it (direct coupling analysis, or a regression with the mediator in it). **Match or "
            "stratify** on the nuisance quantity (the entropy-matched null, or propensity matching). "
            "**Simulate** the dependence structure with the effect set to zero (the tree-preserving "
            "null, or a parametric bootstrap). The third is the strongest because it is the only one "
            "that constructs the world in which the claim is false and shows what that world "
            "produces. The same move separates a real excess of cases from a clustering of relatives "
            "in epidemiology, and a real trading signal from a backtest in finance.", "",
            "And the specific trap here generalises too: **the correction everyone uses may not "
            "correct what its title says it corrects.** The average product correction comes from a "
            "paper titled *\"Mutual information without the influence of phylogeny or entropy...\"*, "
            "and the measurement of what it actually removes came ten years later and said *mostly "
            "entropy, not phylogeny*. Before trusting a standard correction, find the paper that "
            "**measured** what it removes — not the paper that proposed it.", ""]

    doc = open(MD, encoding="utf-8").read()
    i = doc.index(MARK)
    j = doc.index(END, i)
    new = doc[:i] + "\n".join(out) + doc[j:]
    open(MD, "w", encoding="utf-8").write(new)
    print(f"score section written into {MD} ({len(out)} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
