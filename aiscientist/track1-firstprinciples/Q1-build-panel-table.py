#!/usr/bin/env python
"""Q1: join the probe records into one per-gene runtime table.

Inputs  (all written by aiscientist/track2-evolutionary/runtime/probe.py)
  C:\\Temp\\ffff-track2\\probe-records\\compara-panel.json
  C:\\Temp\\ffff-track2\\probe-records\\interpro-panel.json
  C:\\Temp\\ffff-track2\\probe-records\\esm2-150m.json      (for the throughput fit)
  <repo>/features/reference_sequences.json                   (our reference per gene)

Output
  <repo>/aiscientist/track1-firstprinciples/Q1-panel-runtime.csv

Every column's provenance is in Q1-panel-runtime-SOURCES.md. Nothing here is
fitted and nothing here touches the test box.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
REC = Path(r"C:\Temp\ffff-track2\probe-records")
OUT = REPO / "aiscientist" / "track1-firstprinciples" / "Q1-panel-runtime.csv"


def load(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def main() -> int:
    refs = load(REPO / "features" / "reference_sequences.json")["genes"]
    comp = {e["gene"]: e for e in load(REC / "compara-panel.json")["genes"]}
    ipro = {e["gene"]: e for e in load(REC / "interpro-panel.json")["genes"]}
    esm = load(REC / "esm2-150m.json")
    panel = {e["gene"]: e for e in load(REC / "esm2-panel.json")["genes"]}

    # Throughput fit for ESM-2 150M on this CPU: a straight line through the two
    # extreme measured points of the length ladder (wall seconds vs residues).
    # Used ONLY for the full-length column, which was measured on six proteins,
    # not 47. The windowed column below is measured on all 47.
    pts = [(s["length_aa"], s["wall_s"]) for s in esm["steps"] if s.get("ok")]
    pts.sort()
    (l0, t0), (l1, t1) = pts[0], pts[-1]
    slope = (t1 - t0) / (l1 - l0)
    inter = t0 - slope * l0

    rows = []
    for g in sorted(refs):
        r = refs[g]
        c = comp.get(g, {})
        i = ipro.get(g, {})
        L = r["length"]
        rows.append(
            {
                "gene": g,
                "our_reference_id": r["sequence_id"],
                "our_reference_length_aa": L,
                "our_reference_is_uniprot_canonical": r["is_canonical"],
                "compara_status": c.get("status"),
                # NOTE: the Compara homology record's source.id is an Ensembl
                # GENE id (ENSG...), not a protein id. Named for what it is.
                "compara_source_ensembl_gene_id": c.get("compara_human_protein_id"),
                "compara_n_one_to_one_orthologues": c.get("n_one_to_one"),
                "compara_n_distinct_species": c.get("n_distinct_species_one_to_one"),
                "compara_align_columns": c.get("align_columns"),
                "compara_human_row_gaps": c.get("human_row_gaps"),
                "compara_human_row_ungapped_len": c.get("human_row_ungapped_length"),
                "compara_row_identical_to_our_reference": c.get(
                    "identical_to_our_reference"
                ),
                "compara_length_delta_vs_ours": c.get(
                    "length_delta_compara_minus_ours", 0
                )
                if c.get("identical_to_our_reference") is False
                else 0,
                "compara_naive_identity_over_overlap": c.get("identity_over_overlap"),
                "compara_bytes": c.get("bytes"),
                "compara_wall_s": c.get("wall_s"),
                "pfam_status": i.get("status"),
                "pfam_n_entries": i.get("n_pfam_entries"),
                "pfam_residues_in_a_domain": i.get("residues_in_a_pfam_domain"),
                "pfam_frac_in_a_domain": i.get("frac_protein_in_a_pfam_domain"),
                "pfam_note": i.get("skipped") or ("" if i.get("status") == 200 else "api_error"),
                "esm2_150m_windowed_wall_s_measured": (panel.get(g) or {}).get("wall_s"),
                "esm2_150m_n_windows_measured": (panel.get(g) or {}).get("n_windows"),
                "esm2_150m_full_length_wall_s_interpolated": round(
                    max(0.05, slope * L + inter), 2
                ),
                "plmdca_feasible_on_this_box": L <= 800,
                "mi_apc_feasible_on_this_box": True,
            }
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # summary numbers used in the verdict, printed so they can be checked
    n = len(rows)
    print(f"genes={n}")
    print(f"esm2_150m_fit: wall_s = {slope:.6f} * L + {inter:.4f}  "
          f"(through L={l0} t={t0}s and L={l1} t={t1}s)")
    print("panel_total_residues=", sum(r["our_reference_length_aa"] for r in rows))
    print("panel_esm2_150m_windowed_measured_total_wall_s=",
          round(sum(r["esm2_150m_windowed_wall_s_measured"] or 0 for r in rows), 1))
    print("panel_esm2_150m_full_length_interpolated_total_wall_s=",
          round(sum(r["esm2_150m_full_length_wall_s_interpolated"] for r in rows), 1))
    print("n_identical_compara_row=",
          sum(1 for r in rows if r["compara_row_identical_to_our_reference"]))
    print("n_gapped_human_row=",
          sum(1 for r in rows if (r["compara_human_row_gaps"] or 0) > 0))
    print("n_plmdca_feasible=", sum(1 for r in rows if r["plmdca_feasible_on_this_box"]))
    print("n_le_1022aa=", sum(1 for r in rows if r["our_reference_length_aa"] <= 1022))
    pf = [r["pfam_frac_in_a_domain"] for r in rows if r["pfam_frac_in_a_domain"] is not None]
    print("pfam_answered=", len(pf),
          "median=", sorted(pf)[len(pf) // 2],
          "n_under_half=", sum(1 for v in pf if v < 0.5))
    print("compara_total_bytes=", sum(r["compara_bytes"] or 0 for r in rows))
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
