"""Parse the ERBB2 activity score set into the box's assay schema.

    python -P assays/parse_erbb2_activity.py <the depositor's scores.csv> <out.csv>

Source: MaveDB urn:mavedb:00001309-b-1, the activity arm of the same LABEL-seq experiment whose
abundance arm (00001309-a-1) is already in the box. Both arms come from the same library in the same
human cells, which is what makes a complete chain possible for the changes they share: abundance
answers "is the protein there", activity answers "does it work".

THE DIRECTION WAS DETERMINED FROM THE DATA, not assumed, because the depositor's file does not carry
it. Grouping the depositor's own control classes:

    synonymous (p.Xnnn=)      n=462   mean +1.0502   median +1.0430
    nonsense   (p.XnnnTer)    n=528   mean +0.7306   median +0.4423
    missense                  n=9391  mean +0.9181   median +0.9598

A truncated protein must have less activity than a silent change, and nonsense scores 0.32 BELOW
synonymous. So a higher score means more activity, the direction is `lower_is_worse`, and the scale is
wild-type-relative - the synonymous class sitting at 1.04 confirms it, and matches the abundance arm's
own wt_relative_ratio unit.

Only missense rows are kept. Deletions, insertions, synonymous and nonsense rows are dropped and
counted, because the box sells amino-acid substitutions.
"""
import csv
import re
import sys

THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
         "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
         "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
MIS = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
SYSTEM = ("LABEL-seq circular-RNA barcode readout of kinase activity in human cells (the line is not "
          "named in the record); the activity arm of the same library as the abundance set")


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    src, out = sys.argv[1], sys.argv[2]
    kept, dropped = [], 0
    for r in csv.DictReader(open(src, encoding="utf-8-sig", errors="replace")):
        h = r.get("hgvs_pro") or ""
        m = MIS.search(h)
        try:
            score = float(r["scores.score"])
        except Exception:
            dropped += 1
            continue
        if not m or m.group(1) not in THREE or m.group(3) not in THREE:
            dropped += 1          # a deletion, insertion, synonymous or nonsense row
            continue
        kept.append({"gene": "ERBB2", "position": int(m.group(2)),
                     "ref_aa": THREE[m.group(1)], "alt_aa": THREE[m.group(3)],
                     "readout": "activity", "direction": "lower_is_worse", "system": SYSTEM,
                     "source_id": "urn_mavedb_00001309-b-1", "value": score})
    cols = ["gene", "position", "ref_aa", "alt_aa", "readout", "direction", "system",
            "source_id", "value"]
    w = csv.DictWriter(open(out, "w", newline="", encoding="utf-8"), fieldnames=cols)
    w.writeheader()
    w.writerows(sorted(kept, key=lambda r: (r["position"], r["alt_aa"])))
    ps = [r["position"] for r in kept]
    print(f"kept {len(kept)} missense rows over {len(set(ps))} residues, positions "
          f"{min(ps)}-{max(ps)}; dropped {dropped} non-substitution rows")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
