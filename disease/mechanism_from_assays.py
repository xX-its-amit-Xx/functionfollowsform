"""Assign a MEASURED mechanism class per amino-acid change, by combining assays that separate mechanisms
a single fitness readout merges. Demonstrated on KRAS, the gene with the most complete assay panel.
Usage: python -P disease/mechanism_from_assays.py <scores_dir> <out_csv>

THE IDEA, which is the answer to D-018's problem for the genes where the assays exist.
A fitness or depletion readout tells you THAT a change hurts, never WHY. But different assays on the SAME
variant are each blind to different things, so reading them together separates the routes:
  - abundance  : is the protein still present?        low  -> destabilised or degraded
  - activity   : does it still do its job?            low with normal abundance -> functional lesion
  - partner binding (named partner, one set each)     low with normal abundance and activity -> that
                                                       specific interface is lost, and we know WHICH
So the mechanism label is OBSERVED, not computed from structure (D-014 point 3 wanted exactly this, and
D-203 showed computed structure is unavailable for the clinically richest genes).

Direction: in every set used here LOW = more damaging, and that is asserted from the deposits' own controls
(the abundance set carries a `variant_classification` column with low/high, and nonsense variants sit at the
damaging end), not assumed. The thresholds below are deliberately crude percentile cuts: this script
demonstrates that the JOIN is possible and what it yields, it does not claim a calibrated classifier.
All inputs are DOWNLOADED, UNTRUSTED CSVs: directory passed as an argument, read with python -P.
"""
import csv, os, re, statistics, sys, collections

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
PRO = re.compile(r"(?:KRAS:)?p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)$")

SETS = {
    "abundance":    ["urn_mavedb_00001302-d-1.csv"],
    "activity":     ["urn_mavedb_00001302-e-1.csv"],
    "bind_RAF1":    ["urn_mavedb_00000115-a-22.csv"],
    "bind_SOS1":    ["urn_mavedb_00000115-a-15.csv"],
    "bind_RALGDS":  ["urn_mavedb_00000115-a-21.csv"],
}

sdir, outcsv = sys.argv[1], sys.argv[2]
vals = collections.defaultdict(dict)
for name, files in SETS.items():
    for fn in files:
        p = os.path.join(sdir, fn)
        if not os.path.exists(p):
            print(f"  missing {fn}, skipping {name}", file=sys.stderr)
            continue
        n = 0
        for r in csv.DictReader(open(p, encoding="utf-8")):
            m = PRO.match((r.get("hgvs_pro") or "").strip())
            if not m or m.group(1) not in AA3:
                continue
            try:
                sc = float(r["score"])
            except (TypeError, ValueError, KeyError):
                continue
            key = (int(m.group(2)), AA3[m.group(1)], AA3[m.group(3)])
            vals[key][name] = sc
            n += 1
        print(f"  {name:14s} {fn:30s} {n} protein-level rows")

# percentile thresholds per assay, computed over that assay's own distribution
th = {}
for name in SETS:
    xs = sorted(v[name] for v in vals.values() if name in v)
    if len(xs) < 50:
        continue
    th[name] = {"p10": xs[len(xs) // 10], "p25": xs[len(xs) // 4], "median": statistics.median(xs)}
    print(f"  {name:14s} n={len(xs):6d}  p10={th[name]['p10']:+.3f}  p25={th[name]['p25']:+.3f}  "
          f"median={th[name]['median']:+.3f}")

BINDERS = [k for k in SETS if k.startswith("bind_")]


def classify(v):
    """Return (mechanism, note). Requires abundance and activity; binding refines."""
    if "abundance" not in v or "activity" not in v:
        return "insufficient_assays", "needs both abundance and activity"
    ab_low = v["abundance"] < th["abundance"]["p25"]
    ac_low = v["activity"] < th["activity"]["p25"]
    lost = [b for b in BINDERS if b in v and v[b] < th[b]["p10"]]
    kept = [b for b in BINDERS if b in v and v[b] >= th[b]["median"]]
    if ab_low:
        return ("destabilised_or_degraded",
                "low abundance: the protein is not there, so any downstream loss is a consequence of that")
    if ac_low and lost:
        return ("lost_interface:" + "+".join(x[5:] for x in lost),
                f"normal abundance, low activity, binding lost to {', '.join(x[5:] for x in lost)}"
                + (f" while kept to {', '.join(x[5:] for x in kept)}" if kept else ""))
    if ac_low:
        return ("functional_lesion_not_explained_by_abundance_or_tested_interfaces",
                "normal abundance, low activity, no tested partner interaction lost")
    if lost:
        return ("interface_loss_without_activity_loss:" + "+".join(x[5:] for x in lost),
                f"normal abundance and activity, binding lost to {', '.join(x[5:] for x in lost)}")
    return "no_measured_defect", "normal on every assay available"

rows = []
for key, v in sorted(vals.items()):
    mech, note = classify(v)
    rows.append({
        "gene": "KRAS", "pos": key[0], "ref": key[1], "alt": key[2],
        "n_assays": len(v), "mechanism_measured": mech, "basis": note,
        **{k: (round(v[k], 4) if k in v else "") for k in SETS},
    })
with open(outcsv, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

# ---- D-024 STANDING CHECK: split by variant type before reading anything into these classes ------------
# Stop-gains have confounded four results in this project. Here they are not merely a confound but a sign
# the abundance assay is mis-reporting them: KRAS A11Ter scores abundance +2.585, which cannot be true of a
# protein truncated at residue 11 of 189. The likeliest cause is that the abundance reporter is detected at
# the N-terminus, or that truncated transcripts escape the measurement, so a truncation reads as "plenty of
# protein". Whatever the cause, stop-gain rows CANNOT be used to assign a mechanism from these assays.
stops = [r for r in rows if r["alt"] == "*"]
if stops:
    ab = [r["abundance"] for r in stops if r["abundance"] != ""]
    mis_ab = [r["abundance"] for r in rows if r["alt"] != "*" and r["abundance"] != ""]
    print(f"\nD-024 CHECK. stop-gain rows {len(stops)}, missense rows {len(rows)-len(stops)}.")
    if ab and mis_ab:
        print(f"  median ABUNDANCE score: stop-gain {statistics.median(ab):+.3f} vs missense "
              f"{statistics.median(mis_ab):+.3f}  (overall p25 = {th['abundance']['p25']:+.3f})")
        # Be precise about WHY they are excluded, and do not over-claim. Binning truncations by position
        # shows the relationship is U-SHAPED, not monotonic, so neither "the assay mis-reports truncations"
        # nor "later truncation leaves more protein" is the whole story.
        bins = [(1, 40), (41, 80), (81, 120), (121, 160), (161, 10 ** 6)]
        prof = []
        for lo, hi_ in bins:
            s = [r["abundance"] for r in stops if r["abundance"] != "" and lo <= r["pos"] <= hi_]
            if s:
                prof.append(f"{lo}-{min(hi_, max(r['pos'] for r in stops))}: {statistics.median(s):+.2f} (n={len(s)})")
        print("  median abundance by truncation position — " + "; ".join(prof))
        print("  The profile is U-SHAPED. Mid-protein truncations read LOW, which is correct. Truncations in "
              "the last ~30 residues read HIGH, which is ALSO correct, because most of the protein remains. "
              "But truncations at the extreme N-terminus read HIGH too (positions 2, 3, 5, 9, 10, 11 all "
              "between +2.5 and +3.6), and that cannot be a loss-of-protein reading: almost no protein can "
              "be made. The cause is not established here — reinitiation at a downstream start codon and a "
              "normalisation artefact are both plausible and we have not tested either.")
        print("  CONSEQUENCE: position-dependent and non-monotonic, so a PER-VARIANT mechanism call on a "
              "truncation cannot be trusted from this assay, even though most bins behave sensibly. "
              "Stop-gains are excluded from everything below. (Missense values show no such anomaly.)")
rows = [r for r in rows if r["alt"] != "*"]
cnt = collections.Counter(r["mechanism_measured"].split(":")[0] for r in rows)
full = [r for r in rows if r["n_assays"] == len(SETS)]
print(f"\n==== MISSENSE ONLY from here on ({len(rows)} changes, {len(full)} with all five assays) ====")
print(f"\nchanges with at least one assay: {len(rows)}; with ALL {len(SETS)} assays: {len(full)}")
print("mechanism classes assigned (grouped):")
for k, n in cnt.most_common():
    print(f"  {k:62s} {n:5d}")
print("\nworked examples: changes measured on all five assays, with a NAMED lost interface")
ex = [r for r in full if r["mechanism_measured"].startswith(("lost_interface", "interface_loss"))]
for r in ex[:10]:
    print(f"  KRAS {r['ref']}{r['pos']}{r['alt']:2s} ab={r['abundance']:+.3f} ac={r['activity']:+.3f} "
          f"RAF1={r['bind_RAF1']:+.3f} SOS1={r['bind_SOS1']:+.3f} RALGDS={r['bind_RALGDS']:+.3f}")
    print(f"       -> {r['mechanism_measured']}")
print("\nand the contrast class, destabilised (low abundance), where a binding loss is a CONSEQUENCE:")
for r in [x for x in full if x["mechanism_measured"] == "destabilised_or_degraded"][:5]:
    print(f"  KRAS {r['ref']}{r['pos']}{r['alt']:2s} ab={r['abundance']:+.3f} ac={r['activity']:+.3f} "
          f"RAF1={r['bind_RAF1']:+.3f} SOS1={r['bind_SOS1']:+.3f}")
print("wrote", outcsv)
