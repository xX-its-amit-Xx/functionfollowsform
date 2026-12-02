"""BRCA2 exon 13 saturation genome editing, three condition arms (MaveDB 00001268).
The score files carry NO protein-level HGVS (hgvs_pro is 'NA' in all 252 rows of every
arm), so this writes a NUCLEOTIDE-level contrast table and makes no amino-acid claim.

Run: python -P parse_conditions_brca2_nt.py <download_dir> <out_contrast_csv>
"""
import csv, os, re, statistics as st, sys

ARMS = [("c", "urn_mavedb_00001268-c-1", "no_drug"),
        ("a", "urn_mavedb_00001268-a-1", "cisplatin"),
        ("b", "urn_mavedb_00001268-b-1", "olaparib")]


def read_arm(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            h = (row.get("hgvs_nt") or "").strip()
            s = (row.get("score") or "").strip()
            if h and h != "NA" and s not in ("", "NA"):
                out[h] = float(s)
    return out


def is_intronic(h):
    # NM_000059.4:c.6938-12A>T  /  c.7007+5G>A  -> position has a + or - offset
    m = re.search(r"c\.([0-9]+)([+-][0-9]+)?", h)
    return bool(m and m.group(2))


def main():
    ddir, out_csv = sys.argv[1], sys.argv[2]
    data = {}
    for letter, sid, cond in ARMS:
        data[cond] = read_arm(os.path.join(ddir, "urn_mavedb_00001268-%s-1_scores.csv" % letter))
        print("%-10s %-28s %d rows" % (cond, sid, len(data[cond])))

    keys = sorted(set(data["no_drug"]) & set(data["cisplatin"]) & set(data["olaparib"]))
    print("variants in all three arms:", len(keys),
          " of which intronic:", sum(1 for k in keys if is_intronic(k)))

    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gene", "hgvs_nt", "intronic", "score_no_drug", "score_cisplatin",
                    "score_olaparib", "delta_cisplatin", "delta_olaparib", "reading"])
        tally = {"fatal_in_all_three": 0, "drug_sensitive_only": 0,
                 "tolerated_in_all_three": 0, "other": 0}
        for k in keys:
            nd, cis, ola = data["no_drug"][k], data["cisplatin"][k], data["olaparib"][k]
            # thresholds are MINE, not the authors': the published scores are scaled so
            # that the median synonymous and the median nonsense variant anchor the ends.
            if nd < 0.25 and cis < 0.25 and ola < 0.25:
                r = "fatal_in_all_three"
            elif nd >= 0.6 and (cis < 0.25 or ola < 0.25):
                r = "drug_sensitive_only"
            elif nd >= 0.6 and cis >= 0.6 and ola >= 0.6:
                r = "tolerated_in_all_three"
            else:
                r = "other"
            tally[r] += 1
            w.writerow(["BRCA2", k, int(is_intronic(k)), "%.6f" % nd, "%.6f" % cis,
                        "%.6f" % ola, "%+.6f" % (cis - nd), "%+.6f" % (ola - nd), r])
    print("wrote ->", out_csv)
    print("tally (my thresholds: fail<0.25, tolerated>=0.6):", tally)
    dc = [data["cisplatin"][k] - data["no_drug"][k] for k in keys]
    do = [data["olaparib"][k] - data["no_drug"][k] for k in keys]
    print("delta cisplatin - no drug: mean %+.3f sd %.3f min %+.3f max %+.3f"
          % (st.mean(dc), st.pstdev(dc), min(dc), max(dc)))
    print("delta olaparib  - no drug: mean %+.3f sd %.3f min %+.3f max %+.3f"
          % (st.mean(do), st.pstdev(do), min(do), max(do)))
    # does the drug arm SPREAD the scores more than no drug? (separation, not shift)
    for cond in ("no_drug", "cisplatin", "olaparib"):
        v = [data[cond][k] for k in keys]
        print("%-10s range %+.2f..%+.2f  sd %.3f" % (cond, min(v), max(v), st.pstdev(v)))


if __name__ == "__main__":
    main()
