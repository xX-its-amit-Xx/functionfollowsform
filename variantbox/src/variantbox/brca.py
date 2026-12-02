"""Operator-only BRCA SGE ingestion; retain nucleotide identity, never collapse codons."""
from __future__ import annotations

import json
import math
import re

import numpy as np
import pandas as pd
from Bio import SeqIO

from .common import file_hash, urn_cache_path
from .data import _control_summary
from .sequtil import translate_codon


def parse_brca(cfg):
    raw = cfg.path("raw")
    source = cfg["source"]
    urn, accession = source["urn"], source["transcript"]
    metadata_path, scores_path = [urn_cache_path(raw, urn, s) for s in ("metadata.json", "scores.csv")]
    metadata = json.loads(metadata_path.read_text())
    if metadata["urn"] != urn or metadata["license"]["shortName"] != "CC0":
        raise ValueError("unexpected BRCA source identity or license")
    if source["title_contains"].casefold() not in metadata["title"].casefold():
        raise ValueError("unexpected BRCA assay")
    if not any(g["name"] == cfg["protein_id"] and g.get("targetAccession", {}).get("accession") == accession
               for g in metadata["targetGenes"]):
        raise ValueError("source transcript does not match configuration")
    reference_path = raw / f"{accession}.gb"
    record = SeqIO.read(reference_path, "genbank")
    if record.id != accession:
        raise ValueError("wrong RefSeq version")
    cds_features = [f for f in record.features if f.type == "CDS"]
    if len(cds_features) != 1:
        raise ValueError("expected one annotated CDS")
    cds = str(cds_features[0].extract(record.seq)).upper()
    sequence = str(cds_features[0].qualifiers["translation"][0])
    if "".join(translate_codon(cds[i:i+3]) for i in range(0, len(cds), 3)).rstrip("*") != sequence:
        raise ValueError("CDS translation mismatch")
    frame = pd.read_csv(scores_path)
    if not {"accession", "hgvs_nt", *[a["score_column"] for a in cfg["assays"].values()]}.issubset(frame.columns):
        raise ValueError("missing source columns")
    pattern = re.compile(re.escape(accession) + r":c\.(\d+)([ACGT])>([ACGT])")
    positions, seen, targets = set(), set(), []
    synonymous = {a: [] for a in cfg.assays}
    observations = []
    counts = {"source_rows": len(frame), "excluded_noncoding_or_complex": 0, "excluded_stop": 0,
              "synonymous_rows": 0, "missense_rows": 0, "nonfinite_endpoints": 0}
    for row in frame.to_dict("records"):
        match = pattern.fullmatch(str(row["hgvs_nt"]))
        if not match:
            counts["excluded_noncoding_or_complex"] += 1
            continue
        nt_pos, wt_nt, alt_nt = int(match[1]), match[2], match[3]
        if not 1 <= nt_pos <= len(cds) or cds[nt_pos-1] != wt_nt or wt_nt == alt_nt:
            raise ValueError("nucleotide reference mismatch")
        if row["hgvs_nt"] in seen:
            raise ValueError("duplicate nucleotide variant")
        seen.add(row["hgvs_nt"])
        positions.add(nt_pos)
        pos = (nt_pos-1)//3+1
        offset = (nt_pos-1) % 3
        codon = cds[3*(pos-1):3*pos]
        alt_codon = codon[:offset] + alt_nt + codon[offset+1:]
        wt, alt = translate_codon(codon), translate_codon(alt_codon)
        if wt == "*" or alt == "*":
            counts["excluded_stop"] += 1
            continue
        if wt == alt:
            counts["synonymous_rows"] += 1
            for assay, spec in cfg["assays"].items():
                value = row[spec["score_column"]]
                if pd.notna(value) and math.isfinite(float(value)):
                    synonymous[assay].append(float(value))
            continue
        counts["missense_rows"] += 1
        for assay, spec in cfg["assays"].items():
            value = row[spec["score_column"]]
            if pd.isna(value) or not math.isfinite(float(value)):
                counts["nonfinite_endpoints"] += 1
                continue
            reps = [float(row[c]) if pd.notna(row[c]) and math.isfinite(float(row[c])) else None
                    for c in spec.get("replicate_columns", [])]
            finite = [r for r in reps if r is not None]
            observations.append({"variant_id": row["hgvs_nt"], "assay_id": assay, "score": float(value),
                "replicates": reps, "se": float(np.std(finite, ddof=1)/np.sqrt(len(finite))) if len(finite)>1 else None,
                "source_id": urn, "source_row_id": str(row["accession"])})
    # Target identities depend only on the represented reference positions, never on phenotype values.
    for nt_pos in sorted(positions):
        pos, phase = (nt_pos-1)//3+1, (nt_pos-1)%3
        codon = cds[3*(pos-1):3*pos]
        wt = translate_codon(codon)
        for alt_nt in "ACGT":
            if alt_nt == cds[nt_pos-1]:
                continue
            alt = translate_codon(codon[:phase]+alt_nt+codon[phase+1:])
            if wt != "*" and alt != "*" and alt != wt:
                targets.append({"variant_id": f"{accession}:c.{nt_pos}{cds[nt_pos-1]}>{alt_nt}",
                    "pos": pos, "wt_aa": wt, "alt_aa": alt, "protein_variant": f"{wt}{pos}{alt}",
                    "nt_pos": nt_pos, "wt_nt": cds[nt_pos-1], "alt_nt": alt_nt, "codon_phase": phase})
    variants = pd.DataFrame(targets)
    controls = {a: _control_summary(synonymous[a], cfg["evaluation"]["min_synonymous_controls"],
                                    cfg["evaluation"]["quantile_method"]) for a in cfg.assays}
    sources = {a: {"urn": urn, "url": f"https://www.mavedb.org/score-sets/{urn}",
        "title": metadata["title"], "license": "CC0", "published": metadata["publishedDate"],
        "metadata_sha256": file_hash(metadata_path), "scores_sha256": file_hash(scores_path),
        "reference_sha256": file_hash(reference_path), "transcript": accession,
        "score_column": spec["score_column"], "processing": source["processing"]}
        for a, spec in cfg["assays"].items()}
    audit = {a: {**counts, "missense": sum(o["assay_id"] == a for o in observations),
                 "synonymous": len(synonymous[a])} for a in cfg.assays}
    return sequence, observations, controls, sources, audit, variants
