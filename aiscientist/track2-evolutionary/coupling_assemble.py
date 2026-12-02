#!/usr/bin/env python
"""Assemble the per-gene coupling shards on C: into the small repository tables the skill reads.

    python -P aiscientist/track2-evolutionary/coupling_assemble.py --gate species

Writes, into aiscientist/track2-evolutionary/:
  coupling_degree.csv  one row per retained alignment column, exactly the columns of
                       Q4-SPEC-coupling.md section 6, plus three audit columns.
  coupling_pairs.csv   the size-controlled pair table, with its filter stated in the header.
  coupling_skipped.csv one row per gene or window not computed, Arm A appended to Arm B's census.

WHY A FILTER AT ALL, and exactly which one
  D: has under 4 GB free (resource guard, 2026-12-02), and the full pair table is 21,389,138
  unordered column pairs across the 47 genes, of which roughly 4 to 5 per cent clear the nulls -
  about a million rows. The spec's size control is "every pair that survives, plus a uniform
  1-in-1000 sample of the rest". That is still tens of megabytes, so this tightens it one further
  step and SAYS SO IN THE FILE: the repository copy keeps, per retained position, its top
  --top-k surviving partners by corrected score, plus the uniform 1-in-1000 sample of
  non-survivors that keeps the null's shape auditable. The complete table stays on C: in the
  per-gene shards and is regenerable from them. A reader who needs the thousandth-best partner of
  a position must read the shard; a reader who needs the null's shape has the sample.
"""
import argparse
import csv
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COUPLING_DIR = r"C:\Temp\ffff-track2\coupling"

DEGREE_COLS = ["gene", "canonical_position", "source", "n_partners_above_null", "degree_norm",
               "strongest_partner", "strongest_score", "n_eff", "n_retained_columns", "depth_ok",
               "nulls_applied", "column_entropy_nats", "null_p95_at_strongest", "n_seqs"]
PAIR_COLS = ["gene", "pos_i", "pos_j", "source", "mi_apc", "dca_score_or_null", "n_eff_pair",
             "null_p95", "survives_null"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate", choices=["neff", "species"], default="species")
    ap.add_argument("--tag", default="")
    ap.add_argument("--top-k", type=int, default=5)
    a = ap.parse_args()
    tag = a.tag or f"{a.gate}.t0.8.R30.C16"

    files = sorted(f for f in glob.glob(os.path.join(COUPLING_DIR, f"*.{tag}.json"))
                   if not os.path.basename(f).startswith("_"))
    if not files:
        print(f"no shards for tag {tag}", file=sys.stderr)
        return 1

    # n_eff_pair is a specified column (section 6): min of the two columns' effective sequence
    # counts. The build's reweighting is global to the alignment, so the PER-COLUMN effective count
    # comes from Q2's alignment_depth.csv, which is a different quantity from the build's Neff and
    # is labelled as such in the header. Using the global Neff for both columns would have made the
    # column constant within a gene and therefore useless, which is why it is filled here instead.
    neff_by = {}
    dpath_in = os.path.join(HERE, "alignment_depth.csv")
    if os.path.exists(dpath_in):
        with open(dpath_in, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["source"] != "A" or not r["canonical_position"].strip():
                    continue
                neff_by[(r["gene"], int(r["canonical_position"]))] = r["n_eff"]

    deg_rows, pair_rows, metas = [], [], {}
    for f in files:
        d = json.load(open(f, encoding="utf-8"))
        m = d["_meta"]
        metas[m["gene"]] = m
        deg_rows.extend(d["degree"])
        best = {}
        sample = []
        for p in d["pairs"]:
            if p["survives_null"]:
                for k in ("pos_i", "pos_j"):
                    best.setdefault(p[k], []).append(p)
            else:
                sample.append(p)
        keep = {}
        for pos, lst in best.items():
            lst.sort(key=lambda r: -r["mi_apc"])
            for p in lst[:a.top_k]:
                keep[(p["pos_i"], p["pos_j"])] = p
        for p in list(keep.values()) + sample:
            a_ = neff_by.get((p["gene"], p["pos_i"]))
            b_ = neff_by.get((p["gene"], p["pos_j"]))
            try:
                p["n_eff_pair"] = round(min(float(a_), float(b_)), 4)
            except (TypeError, ValueError):
                p["n_eff_pair"] = ""
            pair_rows.append(p)

    suffix = "" if a.gate == "species" else f".{a.gate}"
    dpath = os.path.join(HERE, f"coupling_degree{suffix}.csv")
    with open(dpath, "w", newline="", encoding="utf-8") as fh:
        fh.write(f"# Arm A (mutual information + average product correction) coupling degree, "
                 f"gate={a.gate}, tag={tag}. One row per RETAINED alignment column.\n")
        fh.write("# degree_norm = n_partners_above_null / (n_retained_columns - 1). Use the "
                 "normalised form; the raw count grows with protein length (D-038, rho +0.844).\n")
        fh.write("# nulls_applied names the nulls a survival was judged against. N2 and N4 were "
                 "NOT run. The transitive cause is UNBOUNDED: Arm B did not run.\n")
        wr = csv.DictWriter(fh, fieldnames=DEGREE_COLS, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(deg_rows)

    ppath = os.path.join(HERE, f"coupling_pairs{suffix}.csv")
    with open(ppath, "w", newline="", encoding="utf-8") as fh:
        fh.write(f"# Arm A coupling pairs, gate={a.gate}, tag={tag}. FILTER APPLIED TO THIS "
                 f"REPOSITORY COPY: per retained position, its top {a.top_k} SURVIVING partners by "
                 f"mi_apc, plus a uniform 1-in-1000 random sample of non-surviving pairs "
                 f"(seed 20261203) so the null's shape stays auditable.\n")
        fh.write(f"# The complete table is in the per-gene shards under {COUPLING_DIR} and is "
                 f"regenerable from them. pos_i < pos_j, both in SCREEN CANONICAL numbering.\n")
        fh.write("# dca_score_or_null is empty for every row: Arm B (pseudolikelihood direct "
                 "coupling analysis) did not run. See coupling_armb_census.json.\n")
        fh.write("# n_eff_pair is min over the pair of Q2's PER-COLUMN reweighted effective "
                 "sequence count (alignment_depth.csv, source A). It is NOT the build's own "
                 "alignment-wide Neff, which is a different quantity and is in the shard metadata "
                 "and in coupling_degree*.csv's provenance.\n")
        wr = csv.DictWriter(fh, fieldnames=PAIR_COLS, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(pair_rows)

    # Arm A skips appended to Arm B's census
    skpath = os.path.join(HERE, "coupling_skipped.csv")
    existing = []
    header_lines = []
    if os.path.exists(skpath):
        with open(skpath, encoding="utf-8") as fh:
            lines = fh.readlines()
        header_lines = [l for l in lines if l.startswith("#")]
        existing = list(csv.DictReader([l for l in lines if not l.startswith("#")]))
    skfile = os.path.join(COUPLING_DIR, f"_skipped.{tag}.json")
    arma = json.load(open(skfile, encoding="utf-8")) if os.path.exists(skfile) else []
    existing = [r for r in existing if r.get("source") != "A"] + arma
    with open(skpath, "w", newline="", encoding="utf-8") as fh:
        for l in header_lines:
            fh.write(l)
        fh.write(f"# Arm A rows appended by coupling_assemble.py for gate={a.gate}.\n")
        wr = csv.DictWriter(fh, fieldnames=["gene", "source", "window", "reason"],
                            extrasaction="ignore")
        wr.writeheader()
        wr.writerows(existing)

    summary = {
        "gate": a.gate, "tag": tag, "n_genes": len(metas),
        "n_degree_rows": len(deg_rows), "n_pair_rows_in_repository": len(pair_rows),
        "top_k_surviving_partners_per_position": a.top_k,
        "total_pairs_computed": sum(m["n_pairs_total"] for m in metas.values()),
        "total_pairs_surviving": sum(m["n_pairs_surviving"] for m in metas.values()),
        "retained_columns_total": sum(m["n_retained_columns"] for m in metas.values()),
        "files": {"degree": dpath, "pairs": ppath, "skipped": skpath},
        "per_gene_wall_s": {g: m["wall_s"] for g, m in sorted(metas.items())},
    }
    json.dump(summary, open(os.path.join(HERE, f"coupling_assemble{suffix}.json"), "w",
                            encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "per_gene_wall_s"}, indent=1))
    for p in (dpath, ppath):
        print(f"{os.path.getsize(p)/1e6:.2f} MB  {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
