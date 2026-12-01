"""Merge a DisMech mechanism-linked variant table into our ground truth.

    python -P groundtruth/merge_dismech.py <the csv> [--write]

Without --write it only reports: what the columns are, how many rows resolve to one of our 47
genes and to a specific amino-acid change, how many of those we hold a base-editing or DMS readout
for, and what it could not resolve. With --write it also writes one ground-truth record per usable
row through the schema in groundtruth/SCHEMA.md, so the validator refuses a bad one.

Why it reports first: our own extraction found only ONE DisMech change with a base-editing readout
(PIK3CA E545K), because DisMech is indexed by disease and its variant mentions sit in free-text
prose. A curated table may do far better, and the honest thing is to measure the overlap before
building on it rather than after.

Column names are not assumed. The script looks for a gene column and either a single HGVS-style
change column (p.Gly12Cys, G12C, c.34G>T) or separate position/reference/alternate columns, and
says which it used. If it cannot tell, it prints the columns and stops rather than guessing.
"""
import argparse
import csv
import json
import os
import re
import sys
import collections

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA1 = set("ACDEFGHIKLMNPQRSTVWY")
THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
         "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
         "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
# our mechanism classes; "catalytic loss" is deliberately absent (DECISIONS.md D-020)
CLASSES = ["lost interface", "misfolding or destabilisation", "mislocalisation",
           "splicing or RNA level", "dominant-negative or gain-of-function toxicity",
           "every tested partner lost at once with normal abundance", "unexplained"]
CLASS_HINTS = [
    ("lost interface", r"interface|binding|partner|complex|dimeri|interact"),
    ("misfolding or destabilisation", r"misfold|destabil|stabilit|unfold|aggregat|degrad|proteasom"),
    ("mislocalisation", r"localis|localiz|traffick|import|export|mitochondri|nuclear local"),
    ("splicing or RNA level", r"splic|exon skip|intron|mRNA|transcript level|nonsense-mediated"),
    ("dominant-negative or gain-of-function toxicity", r"dominant.negative|gain.of.function|constitutiv|toxic"),
]
NON_CANONICAL = {"BRCA1": "P38398-7", "HNRNPU": "Q00839-2", "NF1": "P21359-2",
                 "PELP1": "ENSP00000301396"}


def parse_change(text):
    """Return (ref, position, alt) from p.Gly12Cys, p.G12C, G12C, or None."""
    if not text:
        return None
    t = str(text).strip()
    m = re.search(r"p\.?\(?([A-Z][a-z]{2})(\d{1,5})([A-Z][a-z]{2}|\*)", t)
    if m:
        a, b = THREE.get(m.group(1)), THREE.get(m.group(3), m.group(3))
        if a and b:
            return a, int(m.group(2)), b
    m = re.search(r"\b([A-Z])(\d{1,5})([A-Z*])\b", t)
    if m and m.group(1) in AA1 and (m.group(3) in AA1 or m.group(3) == "*"):
        return m.group(1), int(m.group(2)), m.group(3)
    return None


def guess_class(text):
    low = (text or "").lower()
    for name, pat in CLASS_HINTS:
        if re.search(pat, low):
            return name
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csvfile")
    ap.add_argument("--write", action="store_true",
                    help="also write ground-truth records; without it, report only")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.csvfile, encoding="utf-8-sig", errors="replace")))
    if not rows:
        sys.exit("no rows read")
    cols = list(rows[0])
    print(f"{len(rows)} rows, {len(cols)} columns:\n  {cols}\n")

    def find(*pats):
        for c in cols:
            for p in pats:
                if re.search(p, c, re.I):
                    return c
        return None

    gcol = find(r"^gene$", r"gene.?symbol", r"^symbol$", r"hgnc", r"gene")
    chcol = find(r"hgvs.?p", r"protein.?change", r"aa.?change", r"variant", r"change", r"hgvs")
    pcol, rcol, acol = find(r"^pos", r"residue", r"codon"), find(r"^ref"), find(r"^alt")
    mcol = find(r"mechanism", r"moi", r"consequence", r"effect", r"category")
    dcol = find(r"disease", r"disorder", r"mondo", r"phenotype")
    scol = find(r"pmid", r"publication", r"reference", r"citation", r"source")
    print(f"using  gene={gcol!r}  change={chcol!r}  pos/ref/alt={(pcol, rcol, acol)!r}\n"
          f"       mechanism={mcol!r}  disease={dcol!r}  source={scol!r}")
    if not gcol or not (chcol or (pcol and rcol and acol)):
        sys.exit("\nCould not identify a gene column and a change column. Columns are listed above; "
                 "tell me which to use and I will pass them explicitly rather than guess.")

    genes = {r["gene"] for r in csv.DictReader(open(os.path.join(ROOT, "research", "genes47.csv"),
                                                    encoding="utf-8"))}
    # our readouts
    be = collections.defaultdict(set)
    cur = "C:/Temp/ffff/curated/guide_lfc.csv"
    if os.path.isfile(cur):
        for r in csv.DictReader(open(cur, encoding="utf-8")):
            if r["first_edit_pos"] and r["first_edit_ref"] and r["first_edit_alt"]:
                be[(r["gene"], int(r["first_edit_pos"]), r["first_edit_ref"],
                    r["first_edit_alt"])].add(r["cell_line"])

    kept, no_gene, no_change, with_be, no_class = [], 0, 0, 0, 0
    for r in rows:
        g = (r.get(gcol) or "").strip().upper()
        if g not in genes:
            no_gene += 1
            continue
        ch = parse_change(r.get(chcol)) if chcol else None
        if not ch and pcol and rcol and acol:
            try:
                ch = ((r[rcol] or "").strip()[:1].upper(), int(float(r[pcol])),
                      (r[acol] or "").strip()[:1].upper())
            except Exception:
                ch = None
        if not ch:
            no_change += 1
            continue
        ref, pos, alt = ch
        mech_text = " ".join(str(r.get(c) or "") for c in (mcol, dcol) if c)
        cls = guess_class(mech_text)
        if not cls:
            no_class += 1
        lines = sorted(be.get((g, pos, ref, alt), []))
        if lines:
            with_be += 1
        kept.append(dict(gene=g, ref=ref, pos=pos, alt=alt, cls=cls, mech_text=mech_text.strip(),
                         source=(r.get(scol) or "").strip(), cell_lines=lines))

    print(f"\nresolved to one of our 47 genes AND a specific change : {len(kept)}")
    print(f"  of those, we hold a base-editing readout               : {with_be}")
    print(f"  mechanism text did not map to one of our classes       : {no_class}")
    print(f"rows dropped: gene not in our 47 = {no_gene}, no parsable change = {no_change}")
    if kept:
        print("\nby gene:", dict(collections.Counter(k["gene"] for k in kept).most_common(15)))
        print("by class:", dict(collections.Counter(k["cls"] or "unmapped" for k in kept)))
        print("\nfirst rows with a readout we hold:")
        for k in [x for x in kept if x["cell_lines"]][:12]:
            print(f"  {k['gene']} {k['ref']}{k['pos']}{k['alt']}  class={k['cls']}  "
                  f"lines={','.join(k['cell_lines'])}")
    for g in sorted({k["gene"] for k in kept} & set(NON_CANONICAL)):
        print(f"\nNUMBERING WARNING: {g} positions in OUR data follow {NON_CANONICAL[g]}, not the "
              f"UniProt canonical sequence. Confirm which sequence this table uses before trusting "
              f"its {g} joins.")

    if not a.write:
        print("\nReport only. Re-run with --write to create ground-truth records.")
        return 0

    outdir = os.path.join(ROOT, "groundtruth")
    n = 0
    for k in kept:
        if not k["cls"]:
            continue
        rid = f"{k['gene'].lower()}-{k['ref'].lower()}{k['pos']}{k['alt'].lower().replace('*','ter')}-dismech"
        rec = {
            "id": rid, "gene": k["gene"], "position": k["pos"], "ref_aa": k["ref"], "alt_aa": k["alt"],
            "quantity": "mechanism class linked to a pathogenic variant",
            "call": k["cls"], "mechanism_class": k["cls"],
            "evidence_tier": "T1",
            "computed": False,
            "agent_findable_in_one_query": True,
            "source": {"id": "dismech-mechanism-linked-variants",
                       "title": "DisMech mechanism-linked variants (curated table shared by the team)",
                       "url": "https://dismech.monarchinitiative.org/",
                       "read": "SECONDHAND",
                       "where": os.path.basename(a.csvfile)},
            "notes": ("Mechanism taken from a curated DisMech-derived table. DisMech is a Monarch "
                      "Initiative knowledge base, AI-drafted with human review, with no peer-reviewed "
                      "paper found, so its own tier is SECONDHAND and the primary record must be "
                      "opened before this is treated as measured. Our readout cell lines: "
                      + (",".join(k["cell_lines"]) or "none held") + ". "
                      + (k["mech_text"][:300] if k["mech_text"] else "")),
        }
        if k["gene"] in NON_CANONICAL:
            rec["sequence_id"] = NON_CANONICAL[k["gene"]]
            rec["notes"] += (f" NUMBERING UNVERIFIED: our {k['gene']} positions follow "
                             f"{NON_CANONICAL[k['gene']]}; this table's numbering was not confirmed.")
        json.dump(rec, open(os.path.join(outdir, rid + ".json"), "w", encoding="utf-8"), indent=1)
        n += 1
    print(f"\nwrote {n} records into groundtruth/. Now run:  python -P groundtruth/validate.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
