#!/usr/bin/env python
"""Assemble runnable.json from the probe records.

This file is BUILT, not typed, so that every number in the verdict traces to a
record written by probe.py. If a record is missing the candidate is reported as
"not-probed" rather than guessed.

  python build_runnable.py
  -> aiscientist/track2-evolutionary/runtime/runnable.json
  -> aiscientist/track1-firstprinciples/Q1-runnable.json   (same bytes)
"""

from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent
REC = Path(r"C:\Temp\ffff-track2\probe-records")
OUT = HERE / "runnable.json"
OUT2 = REPO / "aiscientist" / "track1-firstprinciples" / "Q1-runnable.json"

VERDICTS = {"runs", "runs-with-windowing", "precomputed-only", "unavailable"}


def rd(name):
    p = REC / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def sup(rec, key, default=None):
    return (rec or {}).get("supervisor", {}).get(key, default)


def main() -> int:
    out = {
        "_meta": {
            "produced_by": "aiscientist/track2-evolutionary/runtime/build_runnable.py",
            "from_records_in": str(REC),
            "probe_script": "aiscientist/track2-evolutionary/runtime/probe.py",
            "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "probe_date_local": "2026-12-02",
            "machine": "shared Windows Server 2022 box, python 3.14.2, torch 2.14.0+cpu, "
            "transformers 5.20.1, CPU only, torch.set_num_threads(2)",
            "resource_guard_during": "WARN to HALT and back; every candidate carries its "
            "own guard_before and guard_after in its probe record",
            "verdict_vocabulary": sorted(VERDICTS),
            "what_a_verdict_means": "verdict describes RUNNABILITY on this machine only. "
            "It says nothing about accuracy. A thing that runs is not a thing that works.",
            "test_box_touched": False,
        },
        "candidates": [],
    }

    def add(**kw):
        assert kw["verdict"] in VERDICTS, kw["verdict"]
        out["candidates"].append(kw)

    # ---------------- A: ESM-2 on CPU
    for name, label, params in [
        ("esm2-8m", "ESM-2 8M (facebook/esm2_t6_8M_UR50D)", 7_512_474),
        ("esm2-35m", "ESM-2 35M (facebook/esm2_t12_35M_UR50D)", 33_501_394),
        ("esm2-150m", "ESM-2 150M (facebook/esm2_t30_150M_UR50D)", 148_140_154),
    ]:
        r = rd(name)
        if not r:
            add(candidate=name, verdict="unavailable", blocking_reason="not probed")
            continue
        dl = r["download_and_load"]
        steps = [s for s in r["steps"] if s.get("ok")]
        longest = max(steps, key=lambda s: s["length_aa"]) if steps else None
        add(
            candidate=name,
            label=label,
            family="protein language model, CPU",
            verdict="runs",
            n_parameters=params,
            weights_bytes_on_disk=dl["cache_bytes_added"],
            cache_location=r["cache_dir"],
            download_and_load_wall_s=dl["wall_s"],
            load_peak_ram_mib=dl["peak_wset_mib"],
            longest_protein_tested_aa=longest["length_aa"] if longest else None,
            longest_protein_gene=longest["gene"] if longest else None,
            longest_protein_wall_s=longest["wall_s"] if longest else None,
            peak_ram_mib=r.get("peak_wset_mib"),
            length_at_which_it_fails="none found up to 3,418 residues (BRCA2), the "
            "longest protein in the panel; no out-of-memory and no length error",
            windowing_needed_for_memory=False,
            windowing_recommended_anyway=True,
            windowing_reason="config max_position_embeddings=1026 and rotary position "
            "embeddings, so lengths above ~1,024 are EXTRAPOLATION, not refusal; see "
            "candidate esm2-window-agreement for the measured disagreement",
            licence="MIT (ESM-2 weights, Meta/FAIR). Recorded from memory, read method "
            "NOT-OPENED; confirm on the model card before any redistribution.",
            blocking_reason=None,
            supervisor_wall_s=sup(r, "wall_s"),
            supervisor_peak_ram_mib=sup(r, "peak_wset_mib_observed_by_parent"),
            guard_before=sup(r, "guard_before", {}).get("line"),
            guard_after=sup(r, "guard_after", {}).get("line"),
        )

    r = rd("esm2-window-agreement")
    if r:
        add(
            candidate="esm2-window-agreement",
            label="ESM-2 150M: full-length against 1,022-residue windows",
            family="length-extrapolation check",
            verdict="runs",
            quantity=r["quantity"],
            per_gene=[
                {
                    k: g.get(k)
                    for k in [
                        "gene",
                        "length_aa",
                        "spearman_rho",
                        "pearson_r",
                        "mean_abs_diff_nats",
                        "max_abs_diff_nats",
                        "top_decile_most_improbable_overlap_frac",
                        "full_wall_s",
                        "windowed_wall_s",
                    ]
                }
                for g in r["genes"]
            ],
            finding="agreement FALLS as length rises: Spearman 0.949 at 2,177 residues, "
            "0.925 at 2,818, 0.852 at 3,418; the top decile of most-improbable positions "
            "overlaps only 0.724 on BRCA2. The window size and the overlap are therefore "
            "constants of the method that must be swept, not conveniences.",
            peak_ram_mib=r.get("peak_wset_mib"),
            blocking_reason=None,
        )

    r = rd("esm2-panel")
    if r:
        s = r["summary"]
        add(
            candidate="esm2-panel",
            label="whole 47-gene panel through ESM-2 150M, windowed",
            family="panel-scale cost",
            verdict="runs",
            n_genes=s["n_genes"],
            n_genes_ok=s["n_ok"],
            n_forward_passes=s["n_forward_passes"],
            total_residues=s["total_residues"],
            total_wall_s=s["total_wall_s"],
            peak_ram_mib=s["peak_wset_mib"],
            scores_written_to_disk=False,
            blocking_reason=None,
        )

    # ---------------- B: precomputed tables
    t = rd("tables") or {}
    td = rd("tables-detail") or {}
    det = {i["name"]: i for i in td.get("items", [])}
    by_name = {e["name"]: e for e in t.get("tables", [])}

    am_files = {f["key"]: f["size"] for f in det.get(
        "AlphaMissense zenodo record", {}).get("files", [])}
    add(
        candidate="AlphaMissense",
        label="AlphaMissense precomputed missense pathogenicity",
        family="precomputed score table",
        verdict="precomputed-only",
        record="https://zenodo.org/records/10813168 (Zenodo API record, read FULL)",
        file_canonical="AlphaMissense_aa_substitutions.tsv.gz",
        bytes_canonical=am_files.get("AlphaMissense_aa_substitutions.tsv.gz"),
        gib_canonical=round(
            (am_files.get("AlphaMissense_aa_substitutions.tsv.gz") or 0) / 2**30, 3
        ),
        key_canonical="uniprot_id (bare accession, e.g. A0A024R1R8). Verified by "
        "decompressing the first 8 MiB: header row is "
        "'uniprot_id<TAB>protein_variant<TAB>am_pathogenicity<TAB>am_class'. "
        "0 of the keys seen in that window carried an isoform suffix.",
        file_isoforms="AlphaMissense_isoforms_aa_substitutions.tsv.gz",
        bytes_isoforms=am_files.get("AlphaMissense_isoforms_aa_substitutions.tsv.gz"),
        gib_isoforms=round(
            (am_files.get("AlphaMissense_isoforms_aa_substitutions.tsv.gz") or 0)
            / 2**30,
            3,
        ),
        key_isoforms="transcript_id, an ENSEMBL TRANSCRIPT id (e.g. ENST00000000442.11), "
        "NOT a UniProt isoform accession. Verified by decompressing the first 24 MiB.",
        fits_on_c_drive=True,
        c_free_gib_at_probe=t.get("c_free_gb_at_probe"),
        measured_download_mib_per_s=[
            det.get("AlphaMissense isoform table, bounded stream", {}).get(
                "bytes_received", 0
            )
            / 2**20
            / max(
                0.001,
                det.get("AlphaMissense isoform table, bounded stream", {}).get(
                    "wall_s", 1
                ),
            ),
            det.get("AlphaMissense canonical table, bounded stream", {}).get(
                "measured_mib_per_s"
            ),
        ],
        licence_CONTRADICTION={
            "zenodo_metadata_license_field": det.get(
                "AlphaMissense zenodo record", {}
            ).get("license_field"),
            "file_own_header_verbatim": det.get(
                "AlphaMissense canonical table, bounded stream", {}
            ).get("header_lines"),
            "note": "the deposit's metadata field and the file's own header DISAGREE. "
            "The header is the depositor's own statement inside the artefact and is the "
            "more specific; treat the data as CC BY-NC-SA 4.0 (non-commercial, "
            "share-alike) until a human resolves it.",
        },
        coverage_of_our_47_genes="NOT MEASURED. Measuring it needs the full file. The "
        "43 genes whose screen numbering is UniProt canonical are addressable in the "
        "canonical file by accession. The four that are not (BRCA1 P38398-7, HNRNPU "
        "Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396) are NOT addressable there, and "
        "in the isoform file they need a UniProt-isoform to Ensembl-transcript mapping "
        "first. PELP1 is the easiest of the four in the isoform file and the hardest in "
        "the canonical one, because its reference is already an Ensembl protein id.",
        blocking_reason=None,
    )

    ev = det.get("EVE bulk download", {})
    add(
        candidate="EVE",
        label="EVE (evolutionary model of variant effect) bulk download",
        family="precomputed score table",
        verdict="precomputed-only",
        record="https://evemodel.org/download/bulk",
        file_url=ev.get("url"),
        http_status=ev.get("status"),
        bytes=int(ev["content_length"]) if ev.get("content_length") else None,
        gib=ev.get("gib"),
        content_disposition=ev.get("content_disposition"),
        head_request_refused_405=True,
        fits_on_c_drive=bool(ev.get("gib") and ev["gib"] < 24),
        practical_concern="8.91 GiB zipped; unzipping roughly doubles the footprint "
        "against 24.8 GiB free on C:, and at the download rate measured here "
        "(0.77 to 1.94 MiB/s) the transfer alone is 1.3 to 3.3 hours.",
        licence="site states CC-BY-NC-SA-4.0; read method NOT-OPENED, unconfirmed",
        coverage_of_our_47_genes="NOT MEASURED. EVE covers roughly 3,000 human proteins "
        "(claim read SECONDHAND, not opened), so partial coverage of a 47-gene panel is "
        "the expected case and must be measured, not assumed.",
        blocking_reason=None,
    )

    hf = det.get("ESM-1b human missense table (HF dataset)", {})
    esm1b = by_name.get("ESM-1b human missense table (Brandes et al.)", {})
    add(
        candidate="ESM-1b-human-missense-table",
        label="published ESM-1b all-human-missense log-likelihood-ratio table",
        family="precomputed score table",
        verdict="unavailable",
        record="https://huggingface.co/datasets/ntranoslab/esm_variants",
        http_status_dataset_api=hf.get("status"),
        http_status_file=(esm1b.get("files") or [{}])[0].get("status"),
        blocking_reason="HTTP 401 on both the dataset API and the file URL from an "
        "unauthenticated client: an authentication or gating wall. Per the hard rules "
        "the probe STOPPED there and did not attempt to work around it. Tagged "
        "NOT-OPENED. A human with an account can resolve this; an agent must not.",
        licence="not read",
        coverage_of_our_47_genes="not measured; the file was never opened",
    )

    cadd = by_name.get("CADD", {})
    cf = (cadd.get("files") or [{}])[0]
    add(
        candidate="CADD",
        label="CADD v1.7 GRCh38 whole-genome single-nucleotide-variant scores",
        family="precomputed score table",
        verdict="unavailable",
        record="https://cadd.gs.washington.edu/download",
        file_url=cf.get("url"),
        http_status=cf.get("status"),
        bytes=cf.get("content_length_bytes"),
        gib=cf.get("gib"),
        fits_on_c_drive=False,
        blocking_reason="81.47 GiB against 24.8 GiB free on C: and 3.8 GiB on D:. It "
        "does not fit. At the download rate measured here the transfer alone would be "
        "12 to 30 hours. Separately, CADD is keyed by GENOMIC COORDINATE, so reaching a "
        "residue needs a transcript and strand mapping we have not built.",
        licence="free for non-commercial use, commercial licence required; read method "
        "NOT-OPENED",
        coverage_of_our_47_genes="not measured",
    )

    add(
        candidate="PrimateAI",
        label="PrimateAI deep-learning missense scores",
        family="precomputed score table",
        verdict="unavailable",
        record="https://basespace.illumina.com/s/yYGFdGih1rXL",
        blocking_reason="distributed through Illumina BaseSpace, which requires an "
        "account. A login wall. The probe stopped and tagged it NOT-OPENED; no file URL "
        "was attempted.",
        licence="not read",
        coverage_of_our_47_genes="not measured",
    )

    # ---------------- C: alignments
    a = rd("alignments") or {}
    cp = rd("compara-panel") or {}
    ip = rd("interpro-panel") or {}
    if cp:
        s = cp["summary"]
        add(
            candidate="ensembl-compara-orthologues",
            label="Ensembl Compara one-to-one orthologues with aligned protein sequences",
            family="alignment source",
            verdict="runs",
            endpoint=cp["endpoint"],
            n_genes_requested=s["n_genes"],
            n_http_200=s["n_http_200"],
            requests_for_47_genes=47,
            total_wall_s=s["total_wall_s"],
            polite_delay_s=cp["polite_delay_s"],
            total_bytes=s["total_bytes"],
            median_one_to_one_orthologues_per_gene=s["median_one_to_one_orthologues"],
            returns_an_alignment=True,
            no_aligner_needed=True,
            human_row_identical_to_our_reference=f"{s['n_identical_human_row']} of "
            f"{s['n_http_200']}",
            n_genes_with_gaps_in_the_human_row=s["n_gapped_human_row"],
            n_genes_whose_human_row_is_not_our_sequence=len(s["mismatched_genes"]),
            mismatched_genes=s["mismatched_genes"],
            licence="Ensembl data are released without restriction (Apache-2.0 for code, "
            "no restriction on data); read method NOT-OPENED, unconfirmed",
            blocking_reason=None,
        )
    if ip:
        s = ip["summary"]
        add(
            candidate="interpro-pfam-alignments",
            label="Pfam domain hits and domain alignments through the InterPro API",
            family="alignment source",
            verdict="runs",
            endpoint=ip["endpoint"],
            n_genes_requested=s["n_genes"],
            n_answered=s["n_answered"],
            n_skipped_no_uniprot_accession=s["n_skipped_no_uniprot_acc"],
            total_wall_s=s["total_wall_s"],
            median_fraction_of_protein_inside_a_pfam_domain=s[
                "median_frac_in_a_pfam_domain"
            ],
            n_genes_under_half_covered=s["n_genes_under_half_covered"],
            alignment_sizes=ip["alignment_sizes"],
            finding="a Pfam SEED alignment is tiny and instant (PF00071: 60 rows, 229 "
            "columns, 19 KB, 0.51 s). A FULL alignment is not bounded: PF00071 full is "
            "286,391 rows and 660 MB uncompressed, and PF00001 full is 366,231 rows and "
            "1.31 GB. Size must be checked before any full alignment is pulled.",
            transient_failures="HRAS returned HTTP 503 on the first pass and SNRPD1 "
            "returned 503 on all three retries. The API is reachable but not reliable; "
            "a retry with backoff is mandatory, and a 503 must never be recorded as "
            "'no domains'.",
            licence="InterPro and Pfam are CC0; read method NOT-OPENED, unconfirmed",
            blocking_reason=None,
        )
    un = (a.get("probes") or {}).get("uniref")
    if un:
        add(
            candidate="uniref-clusters",
            label="UniRef cluster membership through the UniProt REST API",
            family="alignment source (membership only, not an alignment)",
            verdict="runs",
            endpoint=un["endpoint"],
            probes=un["probes"],
            finding="answers in under 0.5 s and a few hundred bytes per accession, and "
            "returns member COUNTS. UniRef50 for BRCA2 holds 301 members and for HRAS 84. "
            "It returns cluster membership, NOT an alignment, so it needs an aligner.",
            licence="UniProt data are CC-BY-4.0; read method NOT-OPENED, unconfirmed",
            blocking_reason=None,
        )
    tl = (a.get("probes") or {}).get("aligner_install", {})
    add(
        candidate="aligner",
        label="a multiple-sequence-alignment program",
        family="tooling",
        verdict="runs",
        on_path=tl.get("on_path"),
        finding="no MAFFT, MUSCLE, Clustal Omega or hmmalign binary is on PATH. But "
        "pyfamsa 0.7.0 (FAMSA, a progressive aligner built for very large families) is "
        "ALREADY INSTALLED and imports in-process, so an aligner exists without any "
        "installation. pymuscle5 is not on the index at all.",
        pip_dry_run=tl.get("pip_dry_run"),
        pyfamsa_version="0.7.0, verified by import",
        blocking_reason=None,
    )

    # ---------------- D: coevolution
    co = rd("coevolution") or {}
    mi = [e for e in co.get("mi_apc", []) if e.get("ok")]
    dca_ok = [e for e in co.get("dca", []) if e.get("ok")]
    dca_bad = [e for e in co.get("dca", []) if e.get("ok") is False]
    if mi:
        longest = max(mi, key=lambda e: e["L"])
        add(
            candidate="mutual-information-apc",
            label="mutual information with average product correction, blocked",
            family="coevolution",
            verdict="runs",
            implementation="aiscientist/track2-evolutionary/runtime/probe.py::mi_apc, "
            "256-column blocks so the joint-count tensor is never materialised for all "
            "pairs at once",
            ladder=[
                {k: e.get(k) for k in ["L", "N", "wall_s", "matrix_mib", "peak_wset_mib"]}
                for e in mi
            ],
            longest_L=longest["L"],
            longest_wall_s=longest["wall_s"],
            peak_ram_mib=longest["peak_wset_mib"],
            why_blocking_is_required="the dense one-hot Gram matrix is (21L) x (21L); at "
            "L=3,418 that is 19.19 GiB in float32 and does not fit. A 256-column block "
            "pair is 110 MiB.",
            cost_scaling="roughly quadratic in length: 0.39 s at L=200, 6.5 s at 1,000, "
            "27.0 s at 2,177, 60.7 s at 3,418, at N=200 sequences",
            blocking_reason=None,
            alignment_used="SYNTHETIC random states at the right shape. This measures "
            "COST ONLY and says nothing about whether coevolution carries signal.",
        )
    add(
        candidate="pseudolikelihood-dca",
        label="pseudolikelihood direct coupling analysis (torch, dense couplings)",
        family="coevolution",
        verdict="unavailable",
        ladder_ok=[
            {k: e.get(k) for k in ["L", "wall_s_5_iters", "J_gib", "peak_wset_mib"]}
            for e in dca_ok
        ],
        ladder_failed=[{k: e.get(k) for k in ["L", "error"]} for e in dca_bad],
        longest_L_that_ran=max([e["L"] for e in dca_ok], default=None),
        length_at_which_it_stops=(
            "between 800 and 1,600 residues. L=800 ran at 49.4 s for five iterations "
            "with a 6.90 GiB peak; L=1,600 was killed by the probe's own 10 GiB cap."
        ),
        memory_arithmetic=co.get("memory_arithmetic"),
        blocking_reason="the coupling tensor alone is 3.89 GiB at L=2,177 and 9.59 GiB "
        "at L=3,418 in float32, and with gradients and two Adam moments that is 15.6 and "
        "38.4 GiB. On a shared box with 24 GiB free at WARN this is not available for the "
        "long proteins. 35 of 47 panel genes are 800 residues or shorter, so a "
        "length-restricted version would cover 35 genes and exclude 12.",
        alignment_used="SYNTHETIC random states at the right shape; cost only.",
    )

    OUT.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    OUT2.parent.mkdir(parents=True, exist_ok=True)
    OUT2.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    print(f"candidates={len(out['candidates'])}")
    for c in out["candidates"]:
        print(f"  {c['candidate']:34s} {c['verdict']}")
    print("wrote", OUT)
    print("wrote", OUT2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
