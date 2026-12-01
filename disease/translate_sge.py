"""Translate a MaveDB saturation-genome-editing score set from c. (nucleotide) to p. (protein) notation
through the actual RefSeq coding sequence, then join to our base-editing screen at the exact substitution.
Usage: python -P disease/translate_sge.py <cds.txt> <refseq_protein.txt> <reference_sequences.json> <gene> <scores.csv> <out_csv>

WHY THIS SCRIPT EXISTS. The BRCA2 saturation-genome-editing set (MaveDB urn:mavedb:00001279-a-1, Nature
2025) is the only dataset that is same-gene, same-cell-line (HAP1) and saturating, but it is deposited with
the hgvs_pro column EMPTY on all 6,959 rows. Without the protein consequence it cannot be joined to our
screen, which is keyed on amino-acid change.

METHOD, and the two cautions the orchestrator raised. (1) The protein consequence is computed from the
ACTUAL RefSeq coding sequence and the standard genetic code - never by fitting an offset to the data we then
intend to map with it, which is the circular move D-202 avoided. (2) The RefSeq protein translated from that
coding sequence is CHECKED, residue by residue, against the sequence our screen numbers along, and the script
refuses to emit a join if they differ.
The score CSV is DOWNLOADED, UNTRUSTED data: directory passed as an argument, read with python -P.

What it does NOT attempt: splice-site and intronic variants (c.N-M or c.N+M) have no codon and are counted,
not guessed. Nor does it model nonsense-mediated decay, exon skipping, or any RNA-level effect - so a
variant called "synonymous" here may still have a real splicing effect, which is precisely the blind spot
that caught out the BRCA1 splice-region case in our own library.
"""
import csv, json, re, statistics, sys, collections

BASES = "TCAG"
AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODE = {}
_i = 0
for _a in BASES:
    for _b in BASES:
        for _c in BASES:
            CODE[_a + _b + _c] = AAS[_i]
            _i += 1

cdspath, protpath, refpath, gene, scorecsv, outcsv = sys.argv[1:7]
cds = open(cdspath).read().strip().upper().replace("\n", "")
refseq_prot = open(protpath).read().strip()
screen_prot = json.load(open(refpath, encoding="utf-8"))["genes"][gene]["sequence"]

# ---- 1. translate the coding sequence ourselves and verify it reproduces the RefSeq protein -------------
translated = "".join(CODE[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))
stop = translated.find("*")
mature = translated[:stop] if stop >= 0 else translated
print(f"coding sequence {len(cds)} nt -> {len(translated)} codons; first stop at codon {stop + 1}")
assert mature == refseq_prot, (
    f"our translation does not reproduce the RefSeq protein "
    f"({len(mature)} vs {len(refseq_prot)}); refusing to continue")
print(f"OK translation reproduces the RefSeq protein exactly ({len(mature)} aa)")

# ---- 2. verify the RefSeq protein IS the sequence our screen numbers along ------------------------------
if mature == screen_prot:
    print(f"OK the RefSeq protein is identical to the sequence our screen numbers along ({len(mature)} aa): "
          f"no position mapping needed for {gene}")
else:
    n = min(len(mature), len(screen_prot))
    diffs = [i + 1 for i in range(n) if mature[i] != screen_prot[i]]
    print(f"REFUSING TO JOIN: RefSeq protein ({len(mature)} aa) differs from the screen's reference "
          f"({len(screen_prot)} aa); {len(diffs)} residue differences, first at {diffs[:5]}")
    sys.exit(1)

# ---- 3. parse the c. notation and compute each protein consequence ---------------------------------------
SNV = re.compile(r"^(?:NM_\d+\.\d+:)?c\.(\d+)([ACGT])>([ACGT])$")
INTRONIC = re.compile(r"^(?:NM_\d+\.\d+:)?c\.\d+[+-]\d+")
rows, counts = [], collections.Counter()
for r in csv.DictReader(open(scorecsv, encoding="utf-8")):
    nt = (r.get("hgvs_nt") or "").strip()
    try:
        score = float(r["score"])
    except (TypeError, ValueError, KeyError):
        counts["no_score"] += 1
        continue
    if INTRONIC.match(nt):
        counts["intronic_or_splice_site"] += 1
        continue
    m = SNV.match(nt)
    if not m:
        counts["unparsed"] += 1
        continue
    cpos, ref_nt, alt_nt = int(m.group(1)), m.group(2), m.group(3)
    if not (1 <= cpos <= len(cds)):
        counts["outside_coding_sequence"] += 1
        continue
    if cds[cpos - 1] != ref_nt:
        counts["reference_nucleotide_mismatch"] += 1
        continue
    codon_i = (cpos - 1) // 3
    off = (cpos - 1) % 3
    codon = cds[codon_i * 3: codon_i * 3 + 3]
    newcodon = codon[:off] + alt_nt + codon[off + 1:]
    aa_ref, aa_alt = CODE[codon], CODE[newcodon]
    aapos = codon_i + 1
    if aa_ref == "*":
        counts["in_stop_codon"] += 1
        continue
    if aa_ref == aa_alt:
        counts["synonymous"] += 1
        continue
    counts["nonsense" if aa_alt == "*" else "missense"] += 1
    rows.append({"c_pos": cpos, "pos": aapos, "ref": aa_ref, "alt": aa_alt, "score": score,
                 "codon": codon, "new_codon": newcodon})
print("\nprotein consequences computed from the coding sequence:")
for k, v in counts.most_common():
    print(f"  {k:32s} {v:6d}")
print(f"  {'-> usable protein changes':32s} {len(rows):6d}")
assert counts["reference_nucleotide_mismatch"] == 0, "reference nucleotide mismatches: numbering is wrong"

# collapse to one score per distinct amino-acid change (several codons can give the same change)
per_change = collections.defaultdict(list)
for r in rows:
    per_change[(r["pos"], r["ref"], r["alt"])].append(r["score"])
print(f"  distinct amino-acid changes: {len(per_change)} "
      f"(from {len(rows)} nucleotide variants; several nucleotide changes can give the same substitution)")
with open(outcsv, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["gene", "pos", "ref", "alt", "n_nt_variants", "mean_score", "min_score", "max_score"])
    for k, v in sorted(per_change.items()):
        w.writerow([gene, k[0], k[1], k[2], len(v), round(statistics.mean(v), 6),
                    round(min(v), 6), round(max(v), 6)])
print("wrote", outcsv)
