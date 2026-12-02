#!/usr/bin/env python
"""Q5 - turn the downloaded MobiDB records into a per-residue disorder table keyed
on UNIPROT CANONICAL position, plus a length-authentication check.

MobiDB holds one record per canonical accession. Our screen counts along a
NON-canonical isoform for four genes (D-300), so a lookup by screen position
against a canonical record is silently shifted. This script therefore emits
canonical positions only, and prints the canonical-length comparison so the shift
is visible rather than assumed.

Run from the repository (NOT from the data directory), with -P, passing the data
directory as an argument:

  python -P aiscientist/track1-firstprinciples/Q5-fetch_disorder.py C:\\Temp\\ffff-track1\\mobidb

Downloads are untrusted input: this reads JSON only, imports nothing from the data
directory, and writes aiscientist/track1-firstprinciples/Q5-disorder_mobidb.csv and
Q5-disorder_check.csv.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FEAT = os.path.join(ROOT, "features")

# which MobiDB field answers which question. Each is a SEPARATE witness; they are
# not averaged and not merged.
PRED = "prediction-disorder-mobidb_lite"      # 8-predictor consensus, sequence only
CURATED = "curated-disorder-priority"         # DisProt/IDEAL curated, experimental
MISSING = "derived-missing_residues-priority"  # in sequence, unobserved in any PDB entry
OBSERVED = "derived-observed-th_90"           # observed in a deposited structure


def spans(rec, key):
    v = rec.get(key) or {}
    return [(int(a), int(b)) for a, b in (v.get("regions") or [])]


def mark(n, sp):
    flag = [False] * (n + 2)
    for a, b in sp:
        for i in range(max(1, a), min(n, b) + 1):
            flag[i] = True
    return flag


def main():
    data_dir = sys.argv[1]
    refseq = json.load(open(os.path.join(FEAT, "reference_sequences.json")))["genes"]
    by_acc = {}
    for gene, g in refseq.items():
        by_acc.setdefault(g["uniprot_accession"], []).append((gene, g))

    rows, checks = [], []
    for fn in sorted(os.listdir(data_dir)):
        if not fn.endswith(".json"):
            continue
        acc = fn[:-5]
        rec = json.load(open(os.path.join(data_dir, fn)))
        n = int(rec["length"])
        seq = rec.get("sequence") or ""
        pred = mark(n, spans(rec, PRED))
        cur = mark(n, spans(rec, CURATED))
        mis = mark(n, spans(rec, MISSING))
        obs = mark(n, spans(rec, OBSERVED))
        sc = (rec.get(PRED) or {}).get("scores") or []
        use_sc = len(sc) == n

        for gene, g in by_acc.get(acc, []):
            checks.append({
                "gene": gene, "uniprot_accession": acc,
                "screen_sequence_id": g["sequence_id"],
                "screen_is_canonical": g["is_canonical"],
                "screen_sequence_length": g["length"],
                "our_uniprot_canonical_length": g["uniprot_canonical_length"],
                "mobidb_record_length": n,
                "mobidb_length_matches_our_canonical":
                    n == g["uniprot_canonical_length"],
                "mobidb_length_matches_screen_sequence": n == g["length"],
                "mobidb_sequence_length": len(seq),
                "mobidb_lite_content_fraction":
                    (rec.get(PRED) or {}).get("content_fraction"),
                "curated_disorder_present": bool(spans(rec, CURATED)),
                "pdb_observed_present": bool(spans(rec, OBSERVED)),
            })
        for i in range(1, n + 1):
            if not (pred[i] or cur[i] or mis[i] or obs[i]):
                continue          # keep the table small: ordered-and-unobserved is the default
            rows.append({
                "uniprot_accession": acc, "canonical_position": i,
                "mobidb_lite_disordered": pred[i],
                "mobidb_lite_score": (sc[i - 1] if use_sc else ""),
                "curated_disordered": cur[i],
                "pdb_missing": mis[i],
                "pdb_observed": obs[i],
            })

    with open(os.path.join(HERE, "Q5-disorder_mobidb.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["uniprot_accession", "canonical_position",
                                           "mobidb_lite_disordered", "mobidb_lite_score",
                                           "curated_disordered", "pdb_missing",
                                           "pdb_observed"])
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(HERE, "Q5-disorder_check.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(checks[0].keys()))
        w.writeheader()
        w.writerows(checks)
    print("wrote %d residue rows over %d accessions" % (len(rows), len(checks)))
    bad = [c for c in checks if not c["mobidb_length_matches_our_canonical"]]
    print("accessions whose MobiDB length differs from our recorded canonical length:",
          [(c["gene"], c["our_uniprot_canonical_length"], c["mobidb_record_length"])
           for c in bad])
    shifted = [c for c in checks if not c["screen_is_canonical"]]
    print("genes where the screen is NOT canonical (lookup MUST go through "
          "canonical_position):",
          [(c["gene"], c["screen_sequence_id"], c["screen_sequence_length"],
            c["mobidb_record_length"]) for c in shifted])
    return 0


if __name__ == "__main__":
    sys.exit(main())
