"""Build the per-gene mechanism priors the box sells, from the DisMech variant table.

    python -P research/build_dismech_priors.py <dismech_mechanism_linked_variants.csv>

WHAT THIS IS FOR. DECISIONS.md D-049 and D-054 decided not to use this table as ground truth, and
that decision stands and is measured: of its 3,074 rows, only 13 name a gene in this panel, and of the
7 that name a protein change, NONE is a change this screen measures and only one shares a residue with
anything it measures. So it cannot be evidence about any particular change.

What it CAN be is a prior about a GENE: what has been published about how that gene's variants cause
disease. That is what a scientist looks up before forming a hypothesis, and D-054 built the box's
two-tier vocabulary out of these very sentences - then never came back to apply the vocabulary to the
file it came from. `groundtruth/merge_dismech.py` reported all of them "unmapped", because its keyword
hints predate the consequence tier. With both tiers, all four covered genes map.

THE MAPPING IS KEYWORD MATCHING AND IS LABELLED AS SUCH, in the file and in the box's own answer,
because it is easy to make it permissive and wrong. Two keywords were removed after they misfired:
`inactivation` matched MED12's "Extremely Skewed X-Chromosome Inactivation" to MISLOCALISATION, which
is nonsense - skewed X-inactivation is an epigenetic dosage mechanism and has nothing to do with where
a protein sits. And `exon skip` had to become `exon\s*\d*\s*skip` to match "CUL3 Exon 9 Skipping",
which it was silently missing. The sentences themselves are what the box returns; the classes are a
reading of them and the answer says so.
"""
import collections
import csv
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONSEQ = [
    ("haploinsufficiency", r"haploinsufficien|dosage"),
    ("loss_of_function", r"loss.of.function|truncating|deficien|reduced "),
    ("gain_of_function", r"gain.of.function|constitutiv|hyperactiv"),
    ("dominant_negative", r"dominant.negativ"),
    ("hypomorphic_partial_loss", r"hypomorph|partial loss"),
    ("neomorphic_new_activity", r"neomorph"),
    ("tolerated_redundant", r"redundan|tolerat"),
]
MECH = [
    ("splicing_or_rna_level", r"exon\s*\d*\s*skip|splic|intron|transcription start|transcript"),
    ("mislocalisation", r"internaliz|internalis|localis|localiz|traffick|motif variant"),
    ("lost_interface", r"kinase module|complex|interact|binding|ligase capacity"),
    ("misfolding_or_destabilisation", r"misfold|destabil|degrad|stabilit"),
    ("dominant_negative_or_toxic_gain", r"dominant.negativ|toxic"),
    ("all_partners_lost_normal_abundance", r"every partner|all partners"),
]


def classes(text, table):
    low = (text or "").lower()
    return [n for n, pat in table if re.search(pat, low)]


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else None
    if not src or not os.path.isfile(src):
        raise SystemExit(__doc__)
    genes = {r["gene"] for r in csv.DictReader(
        open(os.path.join(ROOT, "research", "genes47.csv"), encoding="utf-8"))}
    rows = [r for r in csv.DictReader(open(src, encoding="utf-8-sig", errors="replace"))
            if (r.get("Gene") or "").strip().upper() in genes]
    by = collections.defaultdict(lambda: {"statements": [], "c": set(), "m": set(), "n": 0})
    for r in rows:
        g = (r["Gene"] or "").strip().upper()
        e = by[g]
        e["n"] += 1
        for part in [p.strip() for p in (r.get("Linked mechanism") or "").split(";") if p.strip()]:
            if part not in e["statements"]:
                e["statements"].append(part)
            e["c"].update(classes(part, CONSEQ))
            e["m"].update(classes(part, MECH))
    out = {g: {"n_dismech_rows": e["n"], "statements": e["statements"][:6],
               "consequence_classes": sorted(e["c"]), "mechanism_classes": sorted(e["m"])}
           for g, e in sorted(by.items())}
    print(f"{len(rows)} rows name one of this panel's genes, over {len(out)} genes\n")
    print(f"{'gene':<8} {'consequence tier':<42} mechanism tier")
    for g, e in out.items():
        print(f"{g:<8} {','.join(e['consequence_classes']) or '-':<42} "
              f"{','.join(e['mechanism_classes']) or '-'}")
    p = os.path.join(ROOT, "research", "dismech_gene_priors.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=1)
    print(f"\nwrote {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
