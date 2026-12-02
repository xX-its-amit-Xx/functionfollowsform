"""Parse two condition arms of the KRAS LABEL-seq abundance assay (MaveDB 00001302)
into assays/BRIEF.md's schema, one row per (amino-acid change, condition), and build
the condition-contrast table that the arms exist for.

  arm d-1 : abundance, baseline
  arm b-1 : abundance, in LZTR1-knockout cells

LZTR1 is the substrate adaptor of a cullin-3 ubiquitin ligase that tags RAS for
destruction. So knocking LZTR1 out removes one specific degradation route. A variant
whose abundance is low at baseline and normal in LZTR1-knockout cells is being
destroyed by THAT route; a variant low in both is not.

Run:  python -P parse_conditions_kras.py <baseline_csv> <lztr1ko_csv> <out_rows_csv> <out_contrast_csv>
Data paths are passed as arguments and never imported from.
"""
import csv, re, sys

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}

PRO = re.compile(r"^(?P<gene>[A-Z0-9]+):p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})$")

SYSTEM = ("LABEL-seq in human cells (line not named in the record): protein abundance "
          "read as circular-RNA barcode enrichment by a tdMCP-tagged variant relative "
          "to a stably expressed tdMCP-tagged competitor; condition: ")


def score_of(row):
    for k in ("score", "scores.score"):
        v = row.get(k)
        if v not in (None, "", "NA"):
            return float(v)
    return None


def read_arm(path):
    keep, skip = {}, {"not_single_sub": 0, "not_kras": 0, "no_score": 0, "dup": 0}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            h = (row.get("hgvs_pro") or "").strip()
            m = PRO.match(h)
            if not m:
                skip["not_single_sub"] += 1       # del / dup / = / fs / NA
                continue
            if m.group("gene") != "KRAS":
                skip["not_kras"] += 1             # spiked BRAF standard-curve variants
                continue
            ref, alt = m.group("ref"), m.group("alt")
            if ref not in AA3 or alt not in AA3 or ref == alt:
                skip["not_single_sub"] += 1
                continue
            s = score_of(row)
            if s is None:
                skip["no_score"] += 1
                continue
            key = (int(m.group("pos")), AA3[ref], AA3[alt])
            if key in keep:
                skip["dup"] += 1
                continue
            keep[key] = s
    return keep, skip


def main():
    base_p, ko_p, out_rows, out_contrast = sys.argv[1:5]
    base, sb = read_arm(base_p)
    ko, sk = read_arm(ko_p)
    print("baseline  d-1 : %5d changes kept, skipped %s" % (len(base), sb))
    print("LZTR1ko   b-1 : %5d changes kept, skipped %s" % (len(ko), sk))

    arms = [("urn_mavedb_00001302-d-1", "baseline", base),
            ("urn_mavedb_00001302-b-1", "in LZTR1 knockout cells", ko)]

    cols = ["gene", "uniprot", "position", "ref_aa", "alt_aa", "readout", "value",
            "unit", "direction", "system", "cell_line", "n_replicates", "source_id"]
    n = 0
    with open(out_rows, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for sid, cond, d in arms:
            for (pos, ref, alt), s in sorted(d.items()):
                w.writerow(["KRAS", "P01116", pos, ref, alt, "abundance", "%.6f" % s,
                            "wt_relative_abundance", "lower_is_worse", SYSTEM + cond,
                            "", 3, sid])
                n += 1
    print("wrote", n, "schema rows ->", out_rows)

    shared = sorted(set(base) & set(ko))
    with open(out_contrast, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gene", "position", "ref_aa", "alt_aa",
                    "abundance_baseline", "abundance_LZTR1ko", "delta_ko_minus_baseline",
                    "reading"])
        LOW, OK = 0.5, 0.75
        tally = {"restored_by_LZTR1ko": 0, "low_in_both": 0, "normal_in_both": 0, "other": 0}
        for key in shared:
            b, k = base[key], ko[key]
            if b < LOW and k >= OK:
                r = "restored_by_LZTR1ko"
            elif b < LOW and k < LOW:
                r = "low_in_both"
            elif b >= OK and k >= OK:
                r = "normal_in_both"
            else:
                r = "other"
            tally[r] += 1
            w.writerow(["KRAS", key[0], key[1], key[2], "%.6f" % b, "%.6f" % k,
                        "%+.6f" % (k - b), r])
    print("changes measured in BOTH conditions:", len(shared))
    print("wrote contrast ->", out_contrast)
    print("tally at thresholds low<0.5, normal>=0.75:", tally)

    if shared:
        import statistics as st
        d = [ko[k] - base[k] for k in shared]
        print("delta (LZTR1ko - baseline): mean %+.3f  sd %.3f  min %+.3f  max %+.3f"
              % (st.mean(d), st.pstdev(d), min(d), max(d)))
        rest = sorted(((ko[k] - base[k], k, base[k], ko[k]) for k in shared
                       if base[k] < 0.5 and ko[k] >= 0.75), reverse=True)
        print("largest restorations (candidate LZTR1-CUL3 degradation substrates):")
        for dd, k, b, kk in rest[:12]:
            print("   KRAS %s%d%s  baseline %.2f -> LZTR1ko %.2f  (%+.2f)"
                  % (k[1], k[0], k[2], b, kk, dd))


if __name__ == "__main__":
    main()
