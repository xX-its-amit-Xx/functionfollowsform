"""Parse the BRCA1 coiled-coil / serine-cluster HDR MAVE (PMID 37917606, CC0) to assays/BRIEF.md schema.

Usage: python -P parse_brca1_cc.py <xlsx path> <canonical fasta> <isoform7 fasta> <out csv>
The xlsx is untrusted downloaded data; it is only read, never executed.
"""
import csv, re, sys
from openpyxl import load_workbook

xlsx, fa_canon, fa_iso7, out = sys.argv[1:5]

THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
         "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
         "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}

def rd(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))

canon, iso7 = rd(fa_canon), rd(fa_iso7)
wb = load_workbook(xlsx, read_only=True, data_only=True)

# Table S2: Variant ID | BRCA1 Residue | Multiplexed Score | Multiplexed HDR Designation | ...
s2 = {}
ws = wb["Table S2.Compiled Results"]
for i, row in enumerate(ws.iter_rows(values_only=True)):
    if i == 0 or not row or not row[0]:
        continue
    vid = str(row[0]).strip()
    try:
        s2[vid] = (int(row[1]), float(row[2]), str(row[3]).strip())
    except (TypeError, ValueError):
        continue

# Table S3: pool | Variant ID | Residue | VarAA | rep1..4 | nReps | sum | avg | type | clinvar
s3 = {}
ws = wb["Table S3.Multiplexed Results"]
for i, row in enumerate(ws.iter_rows(values_only=True)):
    if i == 0 or not row or not row[1]:
        continue
    vid = str(row[1]).strip()
    try:
        s3[vid] = {"n_rep": int(row[8]), "avg": float(row[10]),
                   "type": str(row[11]).strip(), "pool": str(row[0]).strip()}
    except (TypeError, ValueError):
        continue

print(f"Table S2 rows {len(s2)} | Table S3 rows {len(s3)} | in both {len(set(s2) & set(s3))}")
dis = [v for v in set(s2) & set(s3) if abs(s2[v][1] - s3[v]["avg"]) > 1e-6]
print(f"variants where S2 Multiplexed Score != S3 Average Replicate Score: {len(dis)}")

rows, refmis, unmapped, kept_band = [], [], 0, 0
for vid, (pos, score, design) in sorted(s2.items(), key=lambda kv: kv[1][0]):
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", vid)
    if not m:
        print("UNPARSED variant id:", vid)
        continue
    ref3, p, alt3 = m.group(1), int(m.group(2)), m.group(3)
    if p != pos:
        print("position disagrees with id:", vid, pos)
        continue
    ref, alt = THREE.get(ref3), THREE.get(alt3)
    if ref is None or alt is None:
        print("unknown aa code:", vid)
        continue
    # validate ref_aa against CANONICAL P38398, the numbering the paper and ClinVar use
    if p <= len(canon) and canon[p - 1] != ref:
        refmis.append((vid, ref, canon[p - 1]))
    # joinability to our screen, which numbers against P38398-7 (verified separately)
    if p <= 1452 and canon[:1452] == iso7[:1452]:
        joinable = "verified_identical_to_P38398-7"
        kept_band += 1
    else:
        joinable = "UNVERIFIED_isoform_divergent"
        unmapped += 1
    meta = s3.get(vid, {})
    rows.append({
        "gene": "BRCA1", "uniprot": "P38398", "position": p, "ref_aa": ref, "alt_aa": alt,
        "readout": "activity", "value": f"{score:.7g}", "unit": "enrich2_score_rel_wt",
        "direction": "lower_is_worse",
        "system": "HeLa-DR-FRT DR-GFP homology-directed repair reporter, endogenous BRCA1 "
                  "silenced by 3'UTR siRNA, one variant per cell at a single FRT site",
        "cell_line": "HeLa-DR-FRT", "n_replicates": meta.get("n_rep", ""),
        "source_id": "pmid37917606",
        # extra columns beyond the brief's required set, kept because they are load-bearing
        "hdr_designation": design, "variant_type": meta.get("type", ""),
        "join_to_our_numbering": joinable,
    })

base = ["gene", "uniprot", "position", "ref_aa", "alt_aa", "readout", "value", "unit",
        "direction", "system", "cell_line", "n_replicates", "source_id"]
extra = ["hdr_designation", "variant_type", "join_to_our_numbering"]
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=base + extra)
    w.writeheader()
    w.writerows(rows)

print(f"\nwrote {len(rows)} rows -> {out}")
print(f"ref_aa MISMATCHES against canonical P38398: {len(refmis)}  {refmis[:6]}")
print(f"positions 1280-1452 (join VERIFIED to P38398-7): {kept_band}")
print(f"positions >=1453 (join UNVERIFIED, isoform diverges): {unmapped}")
pos = [r["position"] for r in rows]
print(f"position range {min(pos)}-{max(pos)}; distinct residues {len(set(pos))}")
from collections import Counter
print("variant_type:", Counter(r["variant_type"] for r in rows))
print("designation:", Counter(r["hdr_designation"] for r in rows))
