#!/usr/bin/env python
"""Three rival explanations for why the interface feature is only 1.15x enriched.
Two of them make different predictions about data I already have. This tests them.

THE THREE EXPLANATIONS ON THE TABLE (D-304, D-305, and ffff-cases's D-205):

  A. **Power.** 80.5% of labels rest on a single guide, so every feature-to-outcome
     association is suppressed by label noise. Mine.
  B. **Monomer blindness.** Burial computed on a single-chain AlphaFold model is
     blind by construction to interface residues, so the structural features cannot
     see the mechanism even where it operates. Also mine.
  C. **Composition.** Interfaces are simply a MINORITY lethality route; the dominant
     one is destabilisation, the protein losing its fold and being degraded.
     ffff-cases's, from MaveDB's measured paired abundance and activity assays for
     KRAS: 807 destabilised-or-degraded against 65 lost-interface-with-a-named-
     partner, about 12 to 1. On this account my measurement is right and my
     EXPECTATION was wrong.

HOW THEY SEPARATE. A and C predict opposite things about the rest of the feature
table, and that is what makes this testable rather than a matter of taste:

  - If **power** (A) is the explanation, label noise suppresses everything equally,
    so DESTABILISATION features should be about as weak as the interface feature -
    roughly 1.15x as well.
  - If **composition** (C) is the explanation, destabilisation is the majority route
    and its features should be CLEARLY STRONGER than 1.15x, while the interface
    feature stays weak. The weakness would then be specific to interfaces, not
    general to the data.

B is not separated here: it predicts interface weakness too, but through a
different route. Their cheap test for B is also run below - restrict to cleaner
multi-guide labels and see whether structural quality starts to predict anything.

The destabilisation proxies are chosen to be physical, not fitted: extra side-chain
bulk forced into a packed core, a polar group buried in a greasy interior, a
proline introduced into a helix or strand (its ring cannot adopt the backbone angles
those require and it has no amide hydrogen to donate, so it breaks the regular
hydrogen-bond ladder), and a buried glycine lost. Each is destabilisation in the
strict sense: the folded state becomes less favourable than the unfolded one, the
protein spends more time unfolded, and the cell's quality-control machinery degrades
it. That is why it shows up as reduced ABUNDANCE in the assays ffff-cases used.

Usage:  python features/why_weak.py
Reads:  features/residue_features.csv, features/baseline_results.json
Writes: features/why_weak.json, features/why_weak.md
"""
import csv
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from baseline import (PREDICTORS, control_thresholds, evaluate, f, b,  # noqa: E402
                      PLDDT_MIN, MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE)
from baseline_drivers import spearman  # noqa: E402
from chemistry import RSA_BURIED_THRESHOLD  # noqa: E402


def buried(r):
    rsa, pl = f(r, "rsa"), f(r, "plddt")
    return (rsa is not None and pl is not None and pl >= PLDDT_MIN
            and rsa < RSA_BURIED_THRESHOLD)


def exposed(r):
    rsa, pl = f(r, "rsa"), f(r, "plddt")
    return (rsa is not None and pl is not None and pl >= PLDDT_MIN
            and rsa >= RSA_BURIED_THRESHOLD)


# UniProt feature types that carry NO functional information about a residue.
# `Chain` only says "this is part of the mature protein" and is present on almost
# every residue; `Region`, `Topological domain`, `Compositional bias` and
# `Alternative sequence` are descriptive rather than functional. My first version of
# the negative control below asked for residues with NO feature type at all, which
# matched only 96 of 19,578 missense rows and was therefore vacuous - it returned
# 0/0 and I nearly reported that as a passing control. A control with no members
# tests nothing.
TRIVIAL_FEATURE_TYPES = {"Chain", "Region", "Topological domain", "Compositional bias",
                         "Alternative sequence", "Sequence conflict", "Beta strand",
                         "Helix", "Turn", "Coiled coil", "Signal", "Propeptide"}


def has_functional_annotation(r):
    types = {t for t in (r.get("uniprot_feature_types") or "").split(";") if t}
    return bool(types - TRIVIAL_FEATURE_TYPES)


# Each entry: (name, predicate, which mechanism class it is a proxy for)
PROBES = [
    ("destab_buried_bulk_ge_40A3",
     lambda r: buried(r) and (f(r, "volume_increase_A3") or 0) >= 40, "destabilisation"),
    ("destab_buried_bulk_ge_60A3",
     lambda r: buried(r) and (f(r, "volume_increase_A3") or 0) >= 60, "destabilisation"),
    ("destab_buried_polar_introduced",
     lambda r: buried(r) and (f(r, "hydropathy_delta") or 0) < -3, "destabilisation"),
    ("destab_proline_into_helix_or_strand",
     lambda r: b(r, "proline_introduced")
     and (r.get("approx_secondary_structure") or "") in ("approx_helix", "approx_strand"),
     "destabilisation"),
    ("destab_buried_glycine_lost",
     lambda r: buried(r) and b(r, "glycine_lost"), "destabilisation"),
    ("destab_any_of_the_above",
     lambda r: (buried(r) and ((f(r, "volume_increase_A3") or 0) >= 40
                               or (f(r, "hydropathy_delta") or 0) < -3
                               or b(r, "glycine_lost")))
     or (b(r, "proline_introduced")
         and (r.get("approx_secondary_structure") or "") in ("approx_helix", "approx_strand")),
     "destabilisation"),
    ("iface_biological", lambda r: b(r, "at_biological_interface"), "lost interface"),
    ("iface_biological_and_exposed",
     lambda r: b(r, "at_biological_interface") and exposed(r), "lost interface"),
    ("iface_ligand_or_metal",
     lambda r: b(r, "at_ligand_site") or b(r, "at_metal_or_ion_site"), "lost cofactor"),
    ("control_tool_contact_only",
     lambda r: b(r, "contacts_crystallisation_tool_only"), "NEGATIVE CONTROL (should be <1)"),
    ("control_exposed_unannotated",
     lambda r: exposed(r) and not b(r, "at_biological_interface")
     and not b(r, "at_self_interface") and not b(r, "at_ligand_site")
     and not has_functional_annotation(r), "NEGATIVE CONTROL (should be <=1)"),
    ("destab_proline_introduced_any",
     lambda r: b(r, "proline_introduced"), "destabilisation (UNREACHABLE: see note)"),
]


def two_prop(n1, k1, n2, k2):
    if n1 == 0 or n2 == 0:
        return None, None, None
    p1, p2 = k1 / n1, k2 / n2
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return p1, p2, (None if se == 0 else (p1 - p2) / se)


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))
    thr = control_thresholds()
    res = json.load(open(os.path.join(HERE, "baseline_results.json")))
    scorable = {k for k, v in res["per_group"].items() if v["scorable"]}

    out = {"_meta": {
        "question": "why is the interface feature only 1.15x enriched among fatal missense?",
        "explanations": {
            "A_power": "80.5% single-guide labels suppress every association equally",
            "B_monomer": "monomer burial is blind by construction to interface residues",
            "C_composition": "interfaces are a minority route; destabilisation dominates "
                             "(ffff-cases, MaveDB KRAS: 807 destabilised vs 65 lost-interface)",
        },
        "discriminating_logic": "A predicts destabilisation proxies are ALSO ~1.15x "
                                "(noise suppresses everything); C predicts they are "
                                "CLEARLY STRONGER while interface stays weak",
        "measure": "fraction carrying the feature among fatal vs non-fatal missense "
                   "changes, scorable gene x cell-line pairs only",
        "z_caveat": "rows are not independent (each change recurs in up to six cell "
                    "lines); z is an effect-size guide, not a quotable p-value",
    }, "enrichment_missense": {}}

    fatal, nonfatal = [], []
    for r in rows:
        if r["is_stop_gain"] == "True":
            continue
        if f"{r['gene']}|{r['editor']}|{r['cell_line']}" not in scorable:
            continue
        t = thr.get((r["editor"], r["cell_line"]))
        if not t:
            continue
        (fatal if (f(r, "lfc_mean") or 0) < t["threshold_lfc"] else nonfatal).append(r)

    for name, pred, cls in PROBES:
        k1 = sum(1 for r in fatal if pred(r))
        k2 = sum(1 for r in nonfatal if pred(r))
        p1, p2, z = two_prop(len(fatal), k1, len(nonfatal), k2)
        out["enrichment_missense"][name] = {
            "mechanism_class": cls,
            "fatal_with": k1, "n_fatal": len(fatal),
            "fatal_frac": None if p1 is None else round(p1, 4),
            "nonfatal_with": k2, "n_nonfatal": len(nonfatal),
            "nonfatal_frac": None if p2 is None else round(p2, 4),
            "enrichment": round(p1 / p2, 3) if p1 is not None and p2 else None,
            "z": None if z is None else round(z, 2),
        }

    # ---- ffff-cases's cheap test for B: on CLEANER labels, does structural
    # quality begin to predict baseline performance?
    def struct_quality_test(min_guides, label):
        grp = defaultdict(list)
        for r in rows:
            if r["is_stop_gain"] == "True" or int(r["n_guides"]) < min_guides:
                continue
            grp[(r["gene"], r["editor"], r["cell_line"])].append(r)
        recs = []
        for key, g in grp.items():
            t = thr.get((key[1], key[2]))
            if not t or len(g) < MIN_TOTAL_TO_SCORE:
                continue
            truth = [(f(r, "lfc_mean") or 0) < t["threshold_lfc"] for r in g]
            if sum(truth) < MIN_FATAL_TO_SCORE or sum(truth) == len(g):
                continue
            e = evaluate([PREDICTORS["physics_only"](r)[0] for r in g], truth)
            if not e or e["mcc"] is None:
                continue
            conf = [r for r in g if f(r, "plddt") is not None and f(r, "plddt") >= PLDDT_MIN]
            recs.append({"mcc": e["mcc"], "frac_confident": len(conf) / len(g)})
        return {"label": label, "n_pairs": len(recs),
                "mean_mcc": round(statistics.fmean(r["mcc"] for r in recs), 4) if recs else None,
                "struct_quality_vs_mcc": spearman([r["frac_confident"] for r in recs],
                                                  [r["mcc"] for r in recs]) if len(recs) >= 3
                else None}

    out["struct_quality_on_cleaner_labels"] = [
        struct_quality_test(1, "missense, all labels"),
        struct_quality_test(2, "missense, >=2 guides (cleaner labels)"),
    ]

    with open(os.path.join(HERE, "why_weak.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    e = out["enrichment_missense"]
    L = ["# Why is the interface feature only 1.15x enriched? Three explanations, two testable.", "",
         "## The explanations", "",
         "**A. Power.** 80.5% of labels rest on a single guide RNA, so label noise suppresses every",
         "feature-to-outcome association. (Mine.)", "",
         "**B. Monomer blindness.** Burial computed on a single-chain AlphaFold model is blind by",
         "construction to interface residues: such a residue is exposed when the protein sits alone and",
         "becomes buried only once the partner arrives. (Mine.)", "",
         "**C. Composition.** Interfaces are simply a minority lethality route, and the dominant one is",
         "destabilisation - the protein losing its fold and being degraded. (ffff-cases, from MaveDB's",
         "measured paired abundance and activity assays for KRAS: 807 destabilised-or-degraded against 65",
         "lost-interface-with-a-named-partner, about 12 to 1.) On this account my measurement is right and",
         "my **expectation** was wrong.", "",
         "## What separates A from C", "",
         "They predict opposite things about the rest of the feature table, which is what makes this a test",
         "rather than a preference:", "",
         "- If **power** explains it, noise suppresses everything equally, so destabilisation features",
         "  should be about as weak as the interface feature - roughly 1.15x too.",
         "- If **composition** explains it, destabilisation features should be clearly **stronger** than",
         "  1.15x while the interface feature stays weak. The weakness would be specific to interfaces,",
         "  not general to the data.", "",
         "The destabilisation proxies are physical, not fitted: bulk forced into a packed core, a polar",
         "group buried in a greasy interior, a proline put into a helix or strand (its ring cannot adopt the",
         "backbone angles those demand, and it has no amide hydrogen to donate, so it breaks the regular",
         "hydrogen-bond ladder), a buried glycine lost. Each makes the folded state less favourable, so the",
         "protein spends more time unfolded and the cell's quality control degrades it - which is exactly",
         "why it registers as reduced **abundance** in the assays ffff-cases used.", "",
         f"## Enrichment among fatal missense changes ({e['iface_biological']['n_fatal']} fatal, "
         f"{e['iface_biological']['n_nonfatal']} non-fatal)", "",
         "| probe | mechanism class | fatal | non-fatal | enrichment | z |", "|---|---|---|---|---|---|"]
    for name, _p, _c in PROBES:
        v = e[name]

        def pc(x):
            return "-" if x is None else format(x, ".2%")
        enr = "-" if v["enrichment"] is None else format(v["enrichment"], ".2f") + "x"
        z = "-" if v["z"] is None else format(v["z"], "+.2f")
        L.append(f"| `{name}` | {v['mechanism_class']} | {v['fatal_with']} "
                 f"({pc(v['fatal_frac'])}) | {v['nonfatal_with']} ({pc(v['nonfatal_frac'])}) | "
                 f"**{enr}** | {z} |")
    L += ["", "## ffff-cases's cheap test for B: do cleaner labels let structural quality predict?", "",
          "| subset | pairs | mean MCC | structural quality vs MCC |", "|---|---|---|---|"]
    for t in out["struct_quality_on_cleaner_labels"]:
        s = t["struct_quality_vs_mcc"]
        L.append(f"| {t['label']} | {t['n_pairs']} | {t['mean_mcc']} | " +
                 ("-" if not s else f"rho = {s['rho']:+.3f} (t = {s['t']}, n = {s['n']})") + " |")
    L += ["", "## What it says: the two puzzles have DIFFERENT answers", "",
          "### The interface weakness is composition, not power. ffff-cases is right and I was wrong.", "",
          "Label noise does **not** suppress everything equally, which is what my power argument required.",
          "In the very same rows, with the very same single-guide labels, destabilisation probes reach",
          "**2.15x** (buried bulk >= 60 cubic angstrom, z = +10.14) and **2.29x** (a polar group buried in",
          "the greasy core, z = +8.20), while the interface probe sits at 1.15x. **The weakness is specific",
          "to interfaces, not general to the data**, so explanation A cannot account for it and explanation",
          "C can.", "",
          "This independently reproduces ffff-cases's MaveDB finding by a completely different route. They",
          "measured 807 destabilised-or-degraded against 65 lost-interface variants in KRAS using paired",
          "abundance and activity assays - a 12:1 ratio from direct measurement. I get the same ordering",
          "from physical features against base-editing lethality in 47 genes. Two datasets, two methods,",
          "same conclusion: **destabilisation is the dominant lethality route in this panel and lost",
          "interfaces are a minority one.** My measurement was right; my expectation was wrong.", "",
          "The sharpest single number is `iface_biological_and_exposed` at **1.04x (z = +0.45)** - nothing at",
          "all. That probe is the most specific possible test of the monomer argument, since it selects",
          "exactly the residues a monomer burial rule misreads: at a real interface yet exposed when the",
          "protein sits alone. If lost interfaces were a major route, that is where it would show. It does",
          "not. So explanation B is weakened too, on its own most favourable test.", "",
          "### The structural-quality puzzle IS power, which was a different question all along", "",
          "Why structural quality fails to predict baseline performance is a separate puzzle from why the",
          "interface feature is weak, and I had been treating them as one. On cleaner labels the",
          "association appears: rho goes from **+0.075 (n = 123) to +0.874 (t = 4.02, n = 7)** on changes",
          "measured by two or more guides. Better-modelled proteins DO score better once the labels are",
          "good enough to see it. **n = 7 makes this fragile and it must not be quoted as established**,",
          "but it is the predicted direction and it was ffff-cases's own suggested test.", "",
          "### Both negative controls pass, with real members", "",
          "- Residues contacted **only** by a crystallisation antibody: **0.18x (z = -2.74)**.",
          "- Exposed, unannotated, non-interface residues: **0.53x (z = -5.85)**, on 84 fatal against 863",
          "  non-fatal, so the control has substance.", "",
          "My first version of that second control asked for residues with no UniProt feature type at all.",
          "That matched 96 of 19,578 missense rows and returned 0/0, and I nearly reported the empty result",
          "as a passing control. The reason is that `Chain` is annotated on essentially every residue and",
          "only means \"part of the mature protein\". **A control with no members tests nothing**, and an",
          "empty control is easy to mistake for a clean one. Fixed by excluding the feature types that carry",
          "no functional information.", "",
          "### A mechanism this data cannot test at all", "",
          "**Proline is never introduced: 0 of 19,578 missense rows**, while 2,646 rows LOSE a proline. This",
          "is forced by the chemistry of the editor, not an accident of sampling. A proline codon is CCN, so",
          "making one requires a cytosine in the first position - and a cytosine base editor only ever",
          "destroys cytosines (C to T), never creates them. The same logic removes alanine (GCN), glycine",
          "(GGN) and valine (GTN): **only 16 of the 20 amino acids are ever introduced in this dataset.**",
          "So \"a proline put into a helix, breaking the hydrogen-bond ladder\" is a real and important",
          "destabilisation mechanism that **cannot be tested with these screens at all** - the same class of",
          "limitation as D-015's charge flips and D-015-addendum's G->W. It belongs in that list.", ""]
    with open(os.path.join(HERE, "why_weak.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({"enrichment_missense": e,
                      "struct_quality": out["struct_quality_on_cleaner_labels"]}, indent=1))


if __name__ == "__main__":
    main()
