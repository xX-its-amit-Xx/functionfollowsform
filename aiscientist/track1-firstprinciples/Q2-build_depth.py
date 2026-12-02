#!/usr/bin/env python
"""Q2 / Track 2: build both alignments and state their DEPTH per gene x position.

GATED: refuses to run unless aiscientist/track2-evolutionary/authentication_record.json
exists, says passed, and still matches the reference sequences on disk.  The gate
is the point - an alignment keyed to the wrong sequence yields a conservation
number for every position and no score reveals it.

OUTPUTS
  C:/Temp/ffff-track2/msa/<gene>.A.fasta   Compara orthologues, projected onto the
                                           screen reference's own positions
  C:/Temp/ffff-track2/msa/<gene>.B.fasta   Pfam seed alignments, same projection
  aiscientist/track2-evolutionary/alignment_depth.csv
  aiscientist/track2-evolutionary/alignment_depth_summary.json

THE FOUR DEPTH NUMBERS, and what each is for
  n_seqs    sequences with a residue (not a gap) in this column.  The naive depth.
  n_eff     the same count after each row is down-weighted by how many rows sit
            within 80% sequence identity of it (w_i = 1/|{j: id(i,j) >= 0.8}|,
            n_eff = sum of the weights of the occupied rows).  This is the number
            that belongs in a conservation statement.  Without it, a family of
            200 near-identical mammals reports near-zero entropy everywhere and
            the statistic measures which species have been sequenced.
  gap_frac  fraction of ROWS in the alignment that have a gap here.  A column
            that is 95% gaps is not a conserved column, it is an absent one.
  n_clades  distinct clades among the occupied rows, clade read from the NCBI
            lineage (Ensembl /taxonomy/classification).  COMPUTED LABEL.
  detection_floor  1 - 0.05^(1/n_eff): the smallest frequency of a non-reference
            residue that this column's effective depth could have detected at
            all, at one-sided 95%.  A column of Neff 3 cannot tell "invariant"
            from "we have three sequences".  Alignment-space twin of D-040.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..", "..")
TRACK2 = os.path.join(HERE, "..", "track2-evolutionary")

# Depth is "ok" when the column could have detected a residue tolerated in one
# vertebrate in ten.  n_eff >= log(0.05)/log(0.90) = 28.43.  Stated as a
# threshold on a declared effect size, not as a round number someone liked.
RESOLUTION_WANTED = 0.10
ALPHA = 0.05
NEFF_MIN = np.log(ALPHA) / np.log(1 - RESOLUTION_WANTED)
GAP_FRAC_MAX = 0.5


def load_lib():
    spec = importlib.util.spec_from_file_location("q2_msa_lib", os.path.join(HERE, "Q2-msa_lib.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha(s):
    return hashlib.sha256(s.encode("ascii")).hexdigest()[:16]


def clade_of(lineage, clade_order):
    for taxon, label in clade_order:
        if taxon in lineage:
            return label
    return "unassigned"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msadir", default=r"C:/Temp/ffff-track2/msa")
    ap.add_argument("--raw", default=r"C:/Temp/ffff-track2/raw")
    ap.add_argument("--genes", default="")
    args = ap.parse_args()
    lib = load_lib()
    os.makedirs(args.msadir, exist_ok=True)

    # ------------------------------------------------------------- the gate --
    recp = os.path.join(TRACK2, "authentication_record.json")
    if not os.path.exists(recp):
        print("REFUSING: no authentication_record.json. Run authenticate_msa.py first.", file=sys.stderr)
        return 2
    auth = json.load(open(recp, encoding="utf-8"))
    if not auth.get("passed"):
        print(f"REFUSING: authentication record says passed={auth.get('passed')}", file=sys.stderr)
        return 2
    ref = json.load(open(os.path.join(REPO, "features", "reference_sequences.json"), encoding="utf-8"))["genes"]
    for g, r in auth["genes"].items():
        if sha(ref[g]["sequence"]) != r["screen_sha256_16"]:
            print(f"REFUSING: {g}'s reference sequence changed since authentication", file=sys.stderr)
            return 2

    taxp = os.path.join(args.raw, "taxonomy", "_taxonomy.json")
    taxa = json.load(open(taxp, encoding="utf-8"))["taxa"] if os.path.exists(taxp) else {}
    pfam_manifest_p = os.path.join(args.raw, "pfam", "_manifest.json")
    pfam_manifest = json.load(open(pfam_manifest_p, encoding="utf-8")) if os.path.exists(pfam_manifest_p) else {"genes": {}, "pfam": {}}

    genes = sorted(ref) if not args.genes else args.genes.split(",")
    rows_out = []
    per_gene_info = {}
    t0 = time.time()

    for gi, g in enumerate(genes, 1):
        screen = ref[g]["sequence"]
        L = len(screen)
        arec = auth["genes"][g]
        info = {"gene": g, "screen_length": L, "screen_sequence_id": ref[g]["sequence_id"]}

        # canonical position per screen position (BLANK where the screen
        # reference has no canonical counterpart at all - 14 PELP1 residues)
        canp = os.path.join(args.raw, "pfam", "canonical", f"{ref[g]['uniprot_accession']}.fasta")
        canonical = lib.read_single_fasta_seq(canp) if os.path.exists(canp) else ""
        canon_pos = [0] * (L + 1)
        if canonical:
            cmap, _ = lib.map_positions(canonical, screen)
            for cp in range(1, len(canonical) + 1):
                sp = cmap[cp]
                if sp:
                    canon_pos[sp] = cp

        # --------------------------------------------------------- source A --
        A, ainfo = lib.build_alignment_A(g, arec["compara_source_file"], screen)
        info["A"] = ainfo
        if A is not None:
            recs = [(f"{arec['compara_human_protein_ids'][0]}|homo_sapiens|taxon=9606|SCREEN_REFERENCE_PROJECTED", screen)]
            # rows are already projected onto the ENSEMBL human row's positions;
            # re-project onto the SCREEN reference's positions
            amap = A["map_screen_to_col"]  # screen pos -> ensembl human pos
            for r in A["rows"]:
                s = r["seq"]
                recs.append((r["name"], "".join(s[amap[p] - 1] if amap[p] else "-" for p in range(1, L + 1))))
            lib.write_fasta(os.path.join(args.msadir, f"{g}.A.fasta"), recs, width=0)
            rows_out += depth_rows(g, "A", L, recs[1:], canon_pos, lib, taxa, "compara")
            info["A"]["n_rows_written"] = len(recs) - 1
        else:
            info["A"]["n_rows_written"] = 0
            rows_out += depth_rows(g, "A", L, [], canon_pos, lib, taxa, "compara")

        # --------------------------------------------------------- source B --
        hits = pfam_manifest["genes"].get(g, {}).get("pfam_hits", [])
        B, binfo = lib.build_alignment_B(
            g, screen, canonical, hits, pfam_manifest.get("pfam", {}), ref[g]["uniprot_accession"]
        )
        info["B"] = binfo
        if B is not None:
            recs = [("SCREEN_REFERENCE|%s" % ref[g]["sequence_id"], screen)] + [(r["name"], r["seq"]) for r in B["rows"]]
            lib.write_fasta(os.path.join(args.msadir, f"{g}.B.fasta"), recs, width=0)
            rows_out += depth_rows(g, "B_per_family", L, recs[1:], canon_pos, lib, taxa, "pfam_seed")
            info["B"]["n_rows_written"] = len(recs) - 1
        else:
            info["B"]["n_rows_written"] = 0
            rows_out += depth_rows(g, "B", L, [], canon_pos, lib, taxa, "pfam_seed")  # all-absent rows
        per_gene_info[g] = info
        print(f"[{gi}/{len(genes)}] {g} L={L} A={info['A'].get('n_rows_written')} B={info['B'].get('n_rows_written')} ({round(time.time()-t0)}s)", flush=True)

    # ---------------------------------------------------------------- write --
    out_csv = os.path.join(TRACK2, "alignment_depth.csv")
    cols = [
        "gene",
        "screen_position",
        "canonical_position",
        "source",
        "n_seqs",
        "n_eff",
        "gap_frac",
        "n_clades",
        "depth_ok",
        "detection_floor",
    ]
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    # -------------------------------------------------------- ruthless test --
    summary = summarise(rows_out, per_gene_info, auth)
    summary["neff_min_threshold"] = round(float(NEFF_MIN), 3)
    summary["resolution_wanted"] = RESOLUTION_WANTED
    summary["alpha"] = ALPHA
    summary["gap_frac_max"] = GAP_FRAC_MAX
    json.dump(summary, open(os.path.join(TRACK2, "alignment_depth_summary.json"), "w", encoding="utf-8"), indent=1)
    json.dump(
        {"built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "genes": per_gene_info},
        open(os.path.join(TRACK2, "alignment_build_log.json"), "w", encoding="utf-8"),
        indent=1,
    )
    print(json.dumps({k: v for k, v in summary.items() if not isinstance(v, dict)}, indent=1))
    print("wrote", out_csv, len(rows_out), "rows")
    return 0


def depth_rows(gene, source, L, recs, canon_pos, lib, taxa, kind):
    """One row per screen position.

    Source B needs care that source A does not.  A gene's B alignment holds the
    seed rows of SEVERAL Pfam families side by side, each occupying its own span,
    so a row from family 2 is a gap everywhere family 1 lives.  Computing
    gap_frac against all B rows would therefore report a perfectly occupied
    domain column as mostly gaps, and depth_ok would fail on an artefact of how
    the file is packed.  So for source B every statistic is computed WITHIN the
    family that covers the column, and the column is credited to the family with
    the most residues there.
    """
    if source == "B_per_family" and recs:
        fam = {}
        for name, seq in recs:
            pa = "unknown"
            for part in name.split("|"):
                if part.startswith("pfam="):
                    pa = part.split("=", 1)[1]
            fam.setdefault(pa, []).append((name, seq))
        best = None
        for pa, frecs in sorted(fam.items()):
            sub = depth_rows(gene, "B", L, frecs, canon_pos, lib, taxa, kind + ":" + pa)
            for r in sub:
                r["source"] = "B"
            if best is None:
                best = sub
            else:
                for i in range(L):
                    if sub[i]["n_seqs"] > best[i]["n_seqs"]:
                        best[i] = sub[i]
        return best

    out = []
    if not recs:
        for p in range(1, L + 1):
            out.append(
                {
                    "gene": gene,
                    "screen_position": p,
                    "canonical_position": canon_pos[p] or "",
                    "source": source,
                    "n_seqs": 0,
                    "n_eff": 0.0,
                    "gap_frac": 1.0,
                    "n_clades": 0,
                    "depth_ok": False,
                    "detection_floor": 1.0,
                }
            )
        return out
    rows = [{"seq": s} for _, s in recs]
    m = lib.column_matrix(rows, L)
    occ = m > 0
    n_seqs = occ.sum(axis=0)
    w = lib.sequence_weights(m)
    n_eff = w @ occ
    n_rows = m.shape[0]
    gap_frac = 1.0 - n_seqs / float(n_rows)
    # clades
    clade_idx = []
    for name, _ in recs:
        tid = None
        for part in name.split("|"):
            if part.startswith("taxon="):
                tid = part.split("=", 1)[1]
        lin = taxa.get(str(tid), {}).get("lineage", []) if tid else []
        clade_idx.append(
            lib.CLADE_ORDER and _clade(lin, lib.CLADE_ORDER) or "unassigned"
        )
    labels = sorted(set(clade_idx))
    n_clades = np.zeros(L, dtype=np.int32)
    for lab in labels:
        sel = np.array([c == lab for c in clade_idx])
        if sel.any():
            n_clades += occ[sel].any(axis=0).astype(np.int32)
    floor = lib.detection_floor(n_eff)
    ok = (n_eff >= NEFF_MIN) & (gap_frac <= GAP_FRAC_MAX)
    for p in range(1, L + 1):
        i = p - 1
        out.append(
            {
                "gene": gene,
                "screen_position": p,
                "canonical_position": canon_pos[p] or "",
                "source": source,
                "n_seqs": int(n_seqs[i]),
                "n_eff": round(float(n_eff[i]), 4),
                "gap_frac": round(float(gap_frac[i]), 4),
                "n_clades": int(n_clades[i]),
                "depth_ok": bool(ok[i]),
                "detection_floor": round(float(floor[i]), 5),
            }
        )
    return out


def _clade(lineage, clade_order):
    for taxon, label in clade_order:
        if taxon in lineage:
            return label
    return "unassigned"


def summarise(rows, per_gene_info, auth):
    import collections

    by = collections.defaultdict(list)
    for r in rows:
        by[r["source"]].append(r)
    meas = {}
    for g, a in auth["genes"].items():
        meas[g] = set()
    # measured positions come from the authentication record's own counts; the
    # per-position list is rebuilt here from the feature table
    featp = os.path.join(REPO, "features", "residue_features.csv")
    with open(featp, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["ref_aa_matches_reference_sequence"] == "True":
                meas.setdefault(row["gene"], set()).add(int(row["position"]))
    out = {"n_positions_total_per_source": {k: len(v) for k, v in by.items()}}
    for src, rs in by.items():
        ne = np.array([r["n_eff"] for r in rs])
        fl = np.array([r["detection_floor"] for r in rs])
        ok = np.array([r["depth_ok"] for r in rs])
        cl = np.array([r["n_clades"] for r in rs])
        ns = np.array([r["n_seqs"] for r in rs])
        mask = np.array([r["screen_position"] in meas.get(r["gene"], set()) for r in rs])
        out[f"source_{src}"] = {
            "n_positions": int(len(rs)),
            "n_positions_with_any_sequence": int((ns > 0).sum()),
            "median_n_seqs": float(np.median(ns)),
            "median_n_eff": round(float(np.median(ne)), 3),
            "mean_n_eff": round(float(ne.mean()), 3),
            "median_detection_floor": round(float(np.median(fl)), 5),
            "frac_depth_ok": round(float(ok.mean()), 4),
            "median_n_clades": float(np.median(cl)),
            "measured_positions": {
                "n": int(mask.sum()),
                "median_n_eff": round(float(np.median(ne[mask])), 3) if mask.any() else None,
                "median_detection_floor": round(float(np.median(fl[mask])), 5) if mask.any() else None,
                "frac_depth_ok": round(float(ok[mask].mean()), 4) if mask.any() else None,
                "median_n_clades": float(np.median(cl[mask])) if mask.any() else None,
            },
        }
    return out


if __name__ == "__main__":
    sys.exit(main())
