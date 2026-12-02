#!/usr/bin/env python
"""Q5 - the abstention channel. Builds Q5-abstain.csv for every missense row and
measures what abstaining is worth at a FIXED FATAL BUDGET.

Run:  python aiscientist/track1-firstprinciples/Q5-build_abstain.py
Reads (all repository-local, nothing fetched at run time):
  features/residue_features.csv      the 21,900-row feature table (missense rows kept)
  features/residue_annotation.csv    per-residue structure witnesses incl. the identity check
  features/reference_sequences.json  the authoritative screen sequence per gene
  features/baseline_results.json     the per (editor, cell line) control-derived fatal cut
  aiscientist/track1-firstprinciples/Q5-disorder_mobidb.csv   MobiDB disorder (built by Q5-fetch_disorder.py)
Writes:
  aiscientist/track1-firstprinciples/Q5-abstain.csv
  aiscientist/track1-firstprinciples/Q5-abstain_curve.csv
  aiscientist/track1-firstprinciples/Q5-abstain_per_gene.csv
  aiscientist/track1-firstprinciples/Q5-abstain_numbers.json

NOTHING HERE IS TUNED AGAINST ffff-proto5. The three proto5 target genes (BRCA1,
HNRNPU, MED12) are flagged per row and EXCLUDED from every score and every curve;
the surrogate validation set is the remaining 44 genes. ffff-val does not exist yet
(it is the backlog's top blocker), so the headline is reported on the surrogate and
labelled as such, never as the ffff-val number.
"""
import csv
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FEAT = os.path.join(ROOT, "features")

# ---------------------------------------------------------------------------
# MECHANICAL ASSERTION 1 of 2 (D-300). These four genes are NOT UniProt
# canonical. A structure or annotation fetched under the bare accession shifts
# every residue number by the length of an internal indel, and the answer comes
# back wrong rather than missing. The skill fails loudly instead.
# ---------------------------------------------------------------------------
REQUIRED_SEQUENCE_ID = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}
PROTO5_TARGETS = {"BRCA1", "HNRNPU", "MED12"}   # test box - never scored here

RSA_BURIED = 0.25
MIN_FATAL_TO_SCORE = 5      # D-038: quote the gate with the number, always
MIN_TOTAL_TO_SCORE = 20
PLDDT_FLOORS = [0.0, 50.0, 70.0, 90.0]   # D-038: sweep every constant
DEFAULT_FLOOR = 70.0        # D-020 / Tunyasuvunakool et al. 2021 "generally correct backbone"


class AuthenticationError(RuntimeError):
    pass


def assert_accessions(refseq):
    """Fail loudly if the screen sequence for a non-canonical gene is not the
    isoform the screen actually counts along."""
    problems = []
    for gene, want in REQUIRED_SEQUENCE_ID.items():
        got = refseq["genes"].get(gene, {}).get("sequence_id")
        if got != want:
            problems.append("%s: expected sequence_id %s, got %r" % (gene, want, got))
        if refseq["genes"].get(gene, {}).get("is_canonical") is not False:
            problems.append("%s: is_canonical should be False" % gene)
    for gene, g in refseq["genes"].items():
        if gene in REQUIRED_SEQUENCE_ID:
            continue
        if g.get("is_canonical") is not True:
            problems.append("%s: not in the non-canonical list but is_canonical is %r"
                            % (gene, g.get("is_canonical")))
    if problems:
        raise AuthenticationError(
            "NON-CANONICAL ACCESSION CHECK FAILED (D-300). Refusing to run: a shifted "
            "residue number returns a confident wrong answer.\n  " + "\n  ".join(problems))
    return sorted(REQUIRED_SEQUENCE_ID)


def fnum(v):
    if v in (None, "", "None"):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def inum(v):
    if v in (None, "", "None"):
        return None
    try:
        return int(float(v))
    except ValueError:
        return None


def tf(v):
    return v == "True"


# ---------------------------------------------------------------------------
# the predictor. This is features/baseline.py score_physics, byte-for-byte in
# behaviour, because the question Q5 asks is what ABSTENTION adds to the
# measured +0.091 baseline - not what a new rule adds. Re-run with S3's verdict
# when Q1-Q4 ship; the abstention layer is independent of which score it wraps.
# ---------------------------------------------------------------------------
def score_physics(r):
    s = 0.0
    rsa, pl = fnum(r.get("rsa")), fnum(r.get("plddt"))
    buried = (rsa is not None and pl is not None and pl >= DEFAULT_FLOOR and rsa < RSA_BURIED)
    exposed = (rsa is not None and pl is not None and pl >= DEFAULT_FLOOR and rsa >= RSA_BURIED)
    dv, dh = fnum(r.get("volume_increase_A3")), fnum(r.get("hydropathy_delta"))
    if dv is None:
        return 0.0
    if buried:
        s += dv / 60.0
        vd = fnum(r.get("volume_delta_A3"))
        if vd is not None and vd < -40:
            s += 0.5
    if tf(r.get("charge_flip")):
        s += 1.5 if buried else 1.0
    elif tf(r.get("charge_lost")):
        s += 0.8 if buried else 0.3
    elif tf(r.get("charge_gained")):
        s += 1.0 if buried else 0.2
    if exposed and tf(r.get("to_hydrophobic_from_polar_or_charged")):
        s += 0.6
    if buried and dh is not None and dh < -3:
        s += 0.4
    if tf(r.get("proline_introduced")):
        ss = r.get("approx_secondary_structure") or ""
        s += 1.2 if ss in ("approx_helix", "approx_strand") else 0.5
    if tf(r.get("glycine_lost")) and buried:
        s += 0.4
    return s


def mcc(tp, tn, fp, fn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if den == 0:
        return None
    return (tp * tn - fp * fn) / den


def budget_confusion(scores, truth, speak, budget):
    """THE measure that answers the question. Every row stays in the denominator.
    The budget of fatal calls is FIXED at `budget`. Rows the skill abstains on are
    predicted negative and cannot consume budget, so the budget lands on the rows
    the skill will speak about. Ties broken by score only; abstained rows are never
    ranked. Returns (tp, tn, fp, fn, n_spent)."""
    idx = [i for i in range(len(scores)) if speak[i]]
    idx.sort(key=lambda i: -scores[i])
    pred = [False] * len(scores)
    for i in idx[:budget]:
        pred[i] = True
    tp = sum(1 for p, t in zip(pred, truth) if p and t)
    tn = sum(1 for p, t in zip(pred, truth) if not p and not t)
    fp = sum(1 for p, t in zip(pred, truth) if p and not t)
    fn = sum(1 for p, t in zip(pred, truth) if not p and t)
    return tp, tn, fp, fn, min(budget, len(idx))


def main():
    refseq = json.load(open(os.path.join(FEAT, "reference_sequences.json")))
    checked = assert_accessions(refseq)
    print("accession check PASSED for", ", ".join(checked),
          "- it does NOT check the other 43 genes' isoform choice beyond is_canonical")

    # ---- per-residue structure witnesses
    annot = {}
    for r in csv.DictReader(open(os.path.join(FEAT, "residue_annotation.csv"), newline="")):
        annot[(r["gene"], inum(r["position"]))] = r

    # ---- MobiDB disorder, keyed on CANONICAL position (see the .md: MobiDB holds
    #      the canonical accession only, so the four non-canonical genes must be
    #      mapped through canonical_position or every call shifts).
    dis = {}
    dpath = os.path.join(HERE, "Q5-disorder_mobidb.csv")
    for r in csv.DictReader(open(dpath, newline="")):
        dis[(r["uniprot_accession"], inum(r["canonical_position"]))] = r

    # ---- the fatal cut, per (editor, cell line), from the non-targeting controls
    bl = json.load(open(os.path.join(FEAT, "baseline_results.json")))
    cut = {k: v["threshold_lfc"] for k, v in
           bl["_meta"]["thresholds_per_editor_cell_line"].items()}

    rows = []
    for r in csv.DictReader(open(os.path.join(FEAT, "residue_features.csv"), newline="")):
        if tf(r.get("is_stop_gain")) or r.get("alt_aa") in ("*", "Ter", ""):
            continue
        rows.append(r)
    print("missense rows:", len(rows))

    out = []
    for r in rows:
        gene, pos = r["gene"], inum(r["position"])
        a = annot.get((gene, pos), {})
        canon = inum(r.get("canonical_position"))
        acc = r.get("uniprot_accession")
        d = dis.get((acc, canon), {}) if canon else {}
        # the shifted lookup the authentication check exists to prevent
        d_shift = dis.get((acc, pos), {}) if gene in REQUIRED_SEQUENCE_ID else {}
        pl = fnum(r.get("plddt"))
        rsa = fnum(r.get("rsa"))

        reasons = []
        if not tf(r.get("ref_aa_matches_reference_sequence")):
            reasons.append("ref_aa_mismatch_vs_screen_sequence")
        if canon is None:
            reasons.append("no_canonical_position")
        if not (r.get("alphafold_entry") or "").strip():
            reasons.append("no_structure_model")
        if a and a.get("structure_residue_matches_ref_aa") not in ("True", ""):
            reasons.append("structure_residue_identity_mismatch")
        if not tf(r.get("annotation_usable")):
            reasons.append("annotation_not_usable")
        if pl is None or rsa is None:
            reasons.append("no_structural_measure")
        mobidb_dis = d.get("mobidb_lite_disordered") == "True"
        if mobidb_dis:
            reasons.append("mobidb_lite_disordered")
        if d.get("curated_disordered") == "True":
            reasons.append("curated_disorder_experimental")
        has_rule = (tf(r.get("glycine_lost")) or r["ref_aa"] == "P"
                    or r["alt_aa"] in ("I", "V", "T")
                    or tf(r.get("charge_flip")) or tf(r.get("charge_gained"))
                    or tf(r.get("charge_lost")) or tf(r.get("proline_introduced")))
        if not has_rule:
            reasons.append("no_track1_rule_class")

        out.append({
            "gene": gene, "position": pos, "ref_aa": r["ref_aa"], "alt_aa": r["alt_aa"],
            "editor": r["editor"], "cell_line": r["cell_line"],
            "uniprot_accession": acc, "screen_sequence_id": r.get("screen_sequence_id"),
            "canonical_position": canon,
            "screen_numbering_is_canonical": a.get("screen_numbering_is_canonical", ""),
            "plddt": pl, "rsa": rsa,
            "phi_deg": fnum(a.get("phi_deg")), "psi_deg": fnum(a.get("psi_deg")),
            "structure_residue_matches_ref_aa": a.get("structure_residue_matches_ref_aa", ""),
            "annotation_usable": r.get("annotation_usable"),
            "mobidb_lite_disordered": d.get("mobidb_lite_disordered", ""),
            "mobidb_lite_score": d.get("mobidb_lite_score", ""),
            "curated_disordered": d.get("curated_disordered", ""),
            "pdb_observed": d.get("pdb_observed", ""),
            "pdb_missing": d.get("pdb_missing", ""),
            "mobidb_lite_disordered_IF_UNSHIFTED": d_shift.get("mobidb_lite_disordered", ""),
            "n_guides": inum(r.get("n_guides")),
            "lfc_mean": fnum(r.get("lfc_mean")),
            "in_proto5_target_gene": gene in PROTO5_TARGETS,
            "abstain_reasons": ";".join(reasons),
            "n_abstain_reasons": len(reasons),
            "physics_score": round(score_physics(r), 4),
        })

    # ---- speak/abstain under a given pLDDT floor and reason set
    def speaks(o, floor, use_mobidb=True, use_rule=True):
        if o["abstain_reasons"]:
            rs = o["abstain_reasons"].split(";")
            hard = [x for x in rs if x not in ("mobidb_lite_disordered",
                                               "curated_disorder_experimental",
                                               "no_track1_rule_class")]
            if hard:
                return False
            if use_mobidb and ("mobidb_lite_disordered" in rs
                               or "curated_disorder_experimental" in rs):
                return False
            if use_rule and "no_track1_rule_class" in rs:
                return False
        if o["plddt"] is None or o["plddt"] < floor:
            return False
        return True

    for o in out:
        o["speak_default"] = speaks(o, DEFAULT_FLOOR)

    with open(os.path.join(HERE, "Q5-abstain.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("wrote Q5-abstain.csv", len(out), "rows")

    # ---------------------------------------------------------------- scoring
    # group = (gene, editor, cell line), exactly as features/baseline.py does
    groups = defaultdict(list)
    for o, r in zip(out, rows):
        groups[(o["gene"], o["editor"], o["cell_line"])].append(o)

    def run(floor, use_mobidb=True, use_rule=True, include_proto5=False):
        per, pooled = [], {"tp": 0, "tn": 0, "fp": 0, "fn": 0}
        base_pooled = {"tp": 0, "tn": 0, "fp": 0, "fn": 0}
        cov_spoken = cov_total = 0
        fatal_in_abstained = abstained_total = 0
        for (gene, ed, cl), grp in sorted(groups.items()):
            if gene in PROTO5_TARGETS and not include_proto5:
                continue
            c = cut.get("%s/%s" % (ed, cl))
            if c is None:
                continue
            truth = [o["lfc_mean"] is not None and o["lfc_mean"] < c for o in grp]
            n_fatal = sum(truth)
            scores = [o["physics_score"] for o in grp]
            sp = [speaks(o, floor, use_mobidb, use_rule) for o in grp]
            cov_spoken += sum(sp)
            cov_total += len(grp)
            for s, t in zip(sp, truth):
                if not s:
                    abstained_total += 1
                    fatal_in_abstained += int(t)
            scorable = (n_fatal >= MIN_FATAL_TO_SCORE and len(grp) >= MIN_TOTAL_TO_SCORE
                        and n_fatal < len(grp))
            # baseline: all rows speak, same budget
            b = budget_confusion(scores, truth, [True] * len(grp), n_fatal)
            # abstention: same budget, only spoken rows may consume it
            s_ = budget_confusion(scores, truth, sp, n_fatal)
            if scorable:
                for k, v in zip(("tp", "tn", "fp", "fn"), b[:4]):
                    base_pooled[k] += v
                for k, v in zip(("tp", "tn", "fp", "fn"), s_[:4]):
                    pooled[k] += v
            # subset-only MCC (the flattering measure, reported to be refused)
            sub_t = [t for t, s in zip(truth, sp) if s]
            sub_s = [x for x, s in zip(scores, sp) if s]
            sub = None
            if sub_t and 0 < sum(sub_t) < len(sub_t) and len(set(sub_s)) > 1:
                sc = budget_confusion(sub_s, sub_t, [True] * len(sub_s), sum(sub_t))
                sub = mcc(*sc[:4])
            per.append({
                "gene": gene, "editor": ed, "cell_line": cl,
                "n": len(grp), "n_fatal": n_fatal, "scorable": scorable,
                "n_spoken": sum(sp), "coverage": round(sum(sp) / len(grp), 4),
                "n_fatal_spoken": sum(1 for t, s in zip(truth, sp) if t and s),
                "baseline_mcc": mcc(*b[:4]), "abstain_mcc": mcc(*s_[:4]),
                "baseline_precision": (b[0] / (b[0] + b[2]) if b[0] + b[2] else None),
                "abstain_precision": (s_[0] / (s_[0] + s_[2]) if s_[0] + s_[2] else None),
                "baseline_recall": (b[0] / (b[0] + b[3]) if b[0] + b[3] else None),
                "abstain_recall": (s_[0] / (s_[0] + s_[3]) if s_[0] + s_[3] else None),
                "budget_spent": s_[4], "budget": n_fatal,
                "subset_only_mcc": sub,
            })
        sc_rows = [p for p in per if p["scorable"]]
        def meanof(key):
            v = [p[key] for p in sc_rows if p[key] is not None]
            return (round(statistics.fmean(v), 4) if v else None, len(v))
        bm, nb = meanof("baseline_mcc")
        am, na = meanof("abstain_mcc")
        sm, ns = meanof("subset_only_mcc")
        bp, _ = meanof("baseline_precision")
        ap, _ = meanof("abstain_precision")
        br, _ = meanof("baseline_recall")
        ar, _ = meanof("abstain_recall")
        return {
            "plddt_floor": floor, "use_mobidb": use_mobidb, "use_rule_class": use_rule,
            "includes_proto5_targets": include_proto5,
            "n_groups_scorable": len(sc_rows), "n_groups_total": len(per),
            "coverage_rows": round(cov_spoken / cov_total, 4) if cov_total else None,
            "n_rows_spoken": cov_spoken, "n_rows_total": cov_total,
            "fatal_rate_in_abstained": (round(fatal_in_abstained / abstained_total, 4)
                                        if abstained_total else None),
            "n_abstained": abstained_total, "n_fatal_abstained": fatal_in_abstained,
            "mean_mcc_baseline_all_rows": bm, "n_baseline": nb,
            "mean_mcc_abstain_fixed_budget": am, "n_abstain": na,
            "mean_mcc_subset_only_FLATTERING": sm, "n_subset": ns,
            "mean_precision_baseline": bp, "mean_precision_abstain": ap,
            "mean_recall_baseline": br, "mean_recall_abstain": ar,
            "fatal_rate_in_spoken": (round((sum(p["n_fatal_spoken"] for p in per))
                                           / max(1, cov_spoken), 4)),
            "fatal_rate_overall": (round(sum(p["n_fatal"] for p in per)
                                         / max(1, cov_total), 4)),
            "pooled_baseline": dict(base_pooled, mcc=mcc(**base_pooled)),
            "pooled_abstain": dict(pooled, mcc=mcc(**pooled)),
            "per_group": per,
        }

    results = {"_meta": {
        "surrogate_validation_set": "the 44 panel genes that are NOT proto5 targets",
        "proto5_targets_excluded": sorted(PROTO5_TARGETS),
        "ffff_val_exists": False,
        "gate": "%d fatal / %d total (D-038)" % (MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE),
        "pooled_ceiling_mcc": 0.441,
        "ceiling_measure": "one guide's fatal call predicting another's, whole panel, "
                           "pooled over genes (D-030/D-307). NOT measured for this "
                           "surrogate subset, so it is a reference line, not this "
                           "subset's own ceiling.",
        "fatal_cut": "per (editor, cell line) 5th percentile of non-targeting control "
                     "guides, read from features/baseline_results.json",
        "budget": "fixed at the group's own fatal count; abstained rows are predicted "
                  "negative and cannot consume budget",
        "predictor": "features/baseline.py score_physics, missense branch only",
    }, "sweep": [], "variants": {}}

    for floor in PLDDT_FLOORS:
        r = run(floor)
        results["sweep"].append({k: v for k, v in r.items() if k != "per_group"})
        print("floor %5.1f  coverage %.4f  baseline %.4f  abstain %.4f  subset %.4f  "
              "fatal-rate-abstained %s"
              % (floor, r["coverage_rows"] or 0, r["mean_mcc_baseline_all_rows"] or 0,
                 r["mean_mcc_abstain_fixed_budget"] or 0,
                 r["mean_mcc_subset_only_FLATTERING"] or 0, r["fatal_rate_in_abstained"]))

    for name, kw in [("plddt_only", dict(floor=DEFAULT_FLOOR, use_mobidb=False, use_rule=False)),
                     ("plddt_plus_disorder", dict(floor=DEFAULT_FLOOR, use_mobidb=True, use_rule=False)),
                     ("plddt_plus_disorder_plus_rule", dict(floor=DEFAULT_FLOOR, use_mobidb=True, use_rule=True)),
                     ("no_floor_disorder_only", dict(floor=0.0, use_mobidb=True, use_rule=False)),
                     ("no_abstention_at_all", dict(floor=0.0, use_mobidb=False, use_rule=False))]:
        r = run(**kw)
        results["variants"][name] = {k: v for k, v in r.items() if k != "per_group"}
        print("%-32s coverage %.4f  baseline %.4f  abstain %.4f"
              % (name, r["coverage_rows"] or 0, r["mean_mcc_baseline_all_rows"] or 0,
                 r["mean_mcc_abstain_fixed_budget"] or 0))

    # the RECOMMENDED operating point, per group, with each group's fatal count
    # beside its score (D-308: no per-pair maximum without its fatal-call count)
    full = run(DEFAULT_FLOOR, use_mobidb=True, use_rule=False)
    with open(os.path.join(HERE, "Q5-abstain_per_gene.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(full["per_group"][0].keys()))
        w.writeheader()
        w.writerows(full["per_group"])

    with open(os.path.join(HERE, "Q5-abstain_curve.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        cols = ["plddt_floor", "use_mobidb", "use_rule_class", "coverage_rows",
                "n_rows_spoken", "n_rows_total", "fatal_rate_overall",
                "fatal_rate_in_spoken", "fatal_rate_in_abstained",
                "mean_mcc_baseline_all_rows", "mean_mcc_abstain_fixed_budget",
                "mean_mcc_subset_only_FLATTERING", "mean_precision_baseline",
                "mean_precision_abstain", "mean_recall_baseline", "mean_recall_abstain",
                "n_groups_scorable"]
        w.writerow(["variant"] + cols)
        for s in results["sweep"]:
            w.writerow(["plddt_sweep"] + [s[c] for c in cols])
        for name, s in results["variants"].items():
            w.writerow([name] + [s[c] for c in cols])

    # ---- reason census and witness agreement
    census = defaultdict(int)
    for o in out:
        if not o["abstain_reasons"]:
            census["(no reason: speaks)"] += 1
        for rr in o["abstain_reasons"].split(";"):
            if rr:
                census[rr] += 1
    results["reason_census_all_19578_rows"] = dict(sorted(census.items(), key=lambda x: -x[1]))

    # D-034: two reasons firing on the same rows are ONE reason. Check it, do not
    # assume it, and print the overlap matrix so a reader can see the duplication.
    sets = defaultdict(set)
    for i, o in enumerate(out):
        for rr in o["abstain_reasons"].split(";"):
            if rr:
                sets[rr].add(i)
    names = sorted(sets, key=lambda k: -len(sets[k]))
    overlap = {}
    for i, x in enumerate(names):
        for y in names[i + 1:]:
            inter = len(sets[x] & sets[y])
            if inter:
                overlap["%s & %s" % (x, y)] = {
                    "intersection": inter, "n_%s" % x: len(sets[x]),
                    "n_%s" % y: len(sets[y]),
                    "identical_row_sets": sets[x] == sets[y]}
    results["reason_overlap"] = overlap
    results["genes_per_reason"] = {k: sorted({out[i]["gene"] for i in v})
                                   for k, v in sets.items()}

    # pLDDT vs MobiDB-lite: two disorder estimates, NOT independent (see the .md)
    tab = defaultdict(int)
    for o in out:
        if o["plddt"] is None or o["mobidb_lite_disordered"] == "":
            continue
        tab[(o["plddt"] < 70, o["mobidb_lite_disordered"] == "True")] += 1
    n = sum(tab.values())
    a, b2, c2, d2 = tab[(True, True)], tab[(True, False)], tab[(False, True)], tab[(False, False)]
    results["plddt_vs_mobidb"] = {
        "measure": "rows with both witnesses present; pLDDT<70 against MobiDB-lite "
                   "disordered at the canonical position",
        "n": n, "both_disordered": a, "plddt_low_only": b2,
        "mobidb_only": c2, "neither": d2,
        "agreement": round((a + d2) / n, 4) if n else None,
        "phi": (round(mcc(a, d2, c2, b2), 4) if n and mcc(a, d2, c2, b2) is not None else None),
    }

    # the shift that the accession assertion prevents, as a NUMBER
    shift = {"n_rows_checked": 0, "call_would_change": 0}
    for o in out:
        if o["gene"] not in REQUIRED_SEQUENCE_ID:
            continue
        if o["mobidb_lite_disordered"] == "" and o["mobidb_lite_disordered_IF_UNSHIFTED"] == "":
            continue
        shift["n_rows_checked"] += 1
        if o["mobidb_lite_disordered"] != o["mobidb_lite_disordered_IF_UNSHIFTED"]:
            shift["call_would_change"] += 1
    results["unshifted_lookup_damage"] = shift

    json.dump(results, open(os.path.join(HERE, "Q5-abstain_numbers.json"), "w"), indent=1)
    print("wrote Q5-abstain_numbers.json")
    print("reason census:", json.dumps(results["reason_census_all_19578_rows"], indent=1))
    print("plddt vs mobidb:", json.dumps(results["plddt_vs_mobidb"]))
    print("unshifted lookup damage:", json.dumps(shift))
    return 0


if __name__ == "__main__":
    sys.exit(main())
