#!/usr/bin/env python
"""Q2 / Track 2: read alignment_depth.csv and answer the ruthless test with numbers.

Produces:
  track2-evolutionary/alignment_depth_by_gene.csv   per gene x source summary
  track1-firstprinciples/Q2-depth_sensitivity.json  how the headline moves when the
                                                    reweighting identity threshold moves

WHY THE SENSITIVITY SWEEP IS NOT OPTIONAL
  n_eff is not a property of the alignment, it is a property of the alignment AND
  the identity threshold used to down-weight similar rows.  Reporting a single
  median n_eff without the sweep would be reporting a number as if it were a
  measurement when it is a measurement at one setting.  The thresholds swept are
  0.62 (hmmbuild's historical default region), 0.70, 0.80 (used for the headline)
  and 0.90.
"""
import argparse
import collections
import csv
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRACK2 = os.path.join(HERE, "..", "track2-evolutionary")
REPO = os.path.join(HERE, "..", "..")
NEFF_MIN = float(np.log(0.05) / np.log(0.9))


def load_lib():
    spec = importlib.util.spec_from_file_location("q2_msa_lib", os.path.join(HERE, "Q2-msa_lib.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def q(a, p):
    return round(float(np.percentile(a, p)), 4) if len(a) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msadir", default=r"C:/Temp/ffff-track2/msa")
    ap.add_argument("--sweep", action="store_true")
    args = ap.parse_args()
    lib = load_lib()

    measured = collections.defaultdict(set)
    with open(os.path.join(REPO, "features", "residue_features.csv"), newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["ref_aa_matches_reference_sequence"] == "True":
                measured[row["gene"]].add(int(row["position"]))

    rows = collections.defaultdict(list)
    with open(os.path.join(TRACK2, "alignment_depth.csv"), newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows[(r["gene"], r["source"])].append(r)

    out = []
    for (g, src), rs in sorted(rows.items()):
        ne = np.array([float(r["n_eff"]) for r in rs])
        ns = np.array([int(r["n_seqs"]) for r in rs])
        fl = np.array([float(r["detection_floor"]) for r in rs])
        cl = np.array([int(r["n_clades"]) for r in rs])
        ok = np.array([r["depth_ok"] == "True" for r in rs])
        covered = ns > 0
        mmask = np.array([int(r["screen_position"]) in measured[g] for r in rs])
        out.append(
            {
                "gene": g,
                "source": src,
                "n_positions": len(rs),
                "n_positions_covered": int(covered.sum()),
                "frac_positions_covered": round(float(covered.mean()), 4),
                "n_measured": int(mmask.sum()),
                "n_measured_covered": int((mmask & covered).sum()),
                "median_n_seqs_covered": q(ns[covered], 50),
                "median_n_eff_covered": q(ne[covered], 50),
                "p10_n_eff_covered": q(ne[covered], 10),
                "p90_n_eff_covered": q(ne[covered], 90),
                "median_detection_floor_covered": q(fl[covered], 50),
                "median_n_clades_covered": q(cl[covered], 50),
                "frac_depth_ok_all": round(float(ok.mean()), 4),
                "frac_depth_ok_covered": round(float(ok[covered].mean()), 4) if covered.any() else None,
                "frac_depth_ok_measured": round(float(ok[mmask].mean()), 4) if mmask.any() else None,
                "median_n_eff_measured": q(ne[mmask], 50) if mmask.any() else None,
                "median_detection_floor_measured": q(fl[mmask], 50) if mmask.any() else None,
            }
        )
    with open(os.path.join(TRACK2, "alignment_depth_by_gene.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("wrote alignment_depth_by_gene.csv", len(out), "rows")

    # pooled, conditional on coverage
    pooled = {}
    for src in ("A", "B"):
        rs = [r for (g, s), v in rows.items() if s == src for r in v]
        ne = np.array([float(r["n_eff"]) for r in rs])
        ns = np.array([int(r["n_seqs"]) for r in rs])
        fl = np.array([float(r["detection_floor"]) for r in rs])
        cov = ns > 0
        mm = np.array([int(r["screen_position"]) in measured[r["gene"]] for r in rs])
        pooled[src] = {
            "n_positions": len(rs),
            "n_covered": int(cov.sum()),
            "frac_covered": round(float(cov.mean()), 4),
            "covered": {
                "median_n_seqs": q(ns[cov], 50),
                "median_n_eff": q(ne[cov], 50),
                "p10_n_eff": q(ne[cov], 10),
                "p90_n_eff": q(ne[cov], 90),
                "median_detection_floor": q(fl[cov], 50),
                "p10_detection_floor": q(fl[cov], 10),
                "p90_detection_floor": q(fl[cov], 90),
                "frac_neff_ge_threshold": round(float((ne[cov] >= NEFF_MIN).mean()), 4),
            },
            "covered_and_measured": {
                "n": int((cov & mm).sum()),
                "median_n_eff": q(ne[cov & mm], 50),
                "median_detection_floor": q(fl[cov & mm], 50),
                "frac_neff_ge_threshold": round(float((ne[cov & mm] >= NEFF_MIN).mean()), 4),
            },
        }
    json.dump(pooled, open(os.path.join(TRACK2, "alignment_depth_pooled.json"), "w", encoding="utf-8"), indent=1)
    print(json.dumps(pooled, indent=1))

    if args.sweep:
        sweep = {}
        for thr in (0.62, 0.70, 0.80, 0.90):
            meds, floors, nok, ntot = [], [], 0, 0
            for fn in sorted(os.listdir(args.msadir)):
                if not fn.endswith(".A.fasta"):
                    continue
                recs = lib.read_fasta(os.path.join(args.msadir, fn))
                if len(recs) < 2:
                    continue
                L = len(recs[0][1])
                m = lib.column_matrix([{"seq": s} for _, s in recs[1:]], L)
                occ = m > 0
                w = lib.sequence_weights(m, identity_threshold=thr)
                ne = w @ occ
                cov = occ.sum(axis=0) > 0
                meds.append(ne[cov])
                floors.append(lib.detection_floor(ne[cov]))
                nok += int((ne[cov] >= NEFF_MIN).sum())
                ntot += int(cov.sum())
            ne = np.concatenate(meds)
            fl = np.concatenate(floors)
            sweep[str(thr)] = {
                "median_n_eff_covered": q(ne, 50),
                "median_detection_floor_covered": q(fl, 50),
                "frac_neff_ge_28.43": round(nok / max(1, ntot), 4),
                "n_covered_positions": ntot,
            }
            print(thr, sweep[str(thr)], flush=True)
        json.dump(
            {
                "what_this_is": "median effective depth and detection floor of alignment A as the "
                "sequence-reweighting identity threshold moves. The headline uses 0.80.",
                "neff_min_threshold": round(NEFF_MIN, 3),
                "sweep": sweep,
            },
            open(os.path.join(HERE, "Q2-depth_sensitivity.json"), "w", encoding="utf-8"),
            indent=1,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
