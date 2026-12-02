"""Operator-only ingestion. Source files and all measurements stay private."""
from __future__ import annotations

import json
import math
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .config import Config
from .sequtil import AA3_TO_1, blosum62
from .common import AMINO_ACIDS, VERSION, digest, file_hash, urn_cache_path, write_json

REPLICATES = [f"standardized_score_replicate_{i}" for i in (1, 2, 3)]


def fetch(cfg: Config) -> dict:
    """Download only explicitly configured public CC0 records, never overwrite a cache."""
    raw = cfg.path("raw")
    raw.mkdir(parents=True, exist_ok=True)
    results = {}
    for spec in cfg["assays"].values():
        urn = spec["urn"]
        for suffix, ext in (("", "metadata.json"), ("/scores", "scores.csv")):
            path = urn_cache_path(raw, urn, ext)
            if not path.exists():
                url = f"https://api.mavedb.org/api/v1/score-sets/{urn}{suffix}"
                with urllib.request.urlopen(url, timeout=60) as response:
                    content = response.read()
                tmp = path.with_suffix(path.suffix + ".download")
                tmp.write_bytes(content)
                tmp.replace(path)
            results[path.name] = file_hash(path)
    if cfg.get("source_kind") == "brca_sge":
        accession = cfg["source"]["transcript"]
        path = raw / f"{accession}.gb"
        if not path.exists():
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={accession}&rettype=gb&retmode=text"
            with urllib.request.urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        results[path.name] = file_hash(path)
    return results


def all_variants(sequence: str) -> pd.DataFrame:
    if not sequence or any(a not in AMINO_ACIDS for a in sequence):
        raise ValueError("reference must contain only standard amino acids")
    return pd.DataFrame([
        {"variant_id": f"{wt}{pos}{alt}", "pos": pos, "wt_aa": wt, "alt_aa": alt}
        for pos, wt in enumerate(sequence, 1) for alt in AMINO_ACIDS if alt != wt
    ])


def _control_summary(values: list[float], minimum: int, method: str) -> dict:
    values = [float(x) for x in values if math.isfinite(x)]
    if not values:
        raise ValueError("no finite synonymous controls")
    low, high = np.quantile(values, [0.025, 0.975], method=method)
    return {"n": len(values), "median": float(np.median(values)),
            "low": float(low) if len(values) >= minimum else None,
            "high": float(high) if len(values) >= minimum else None}


def _parse(cfg: Config):
    sequence = None
    observations, controls, sources, audit = [], {}, {}, {}
    for assay, spec in cfg["assays"].items():
        urn = spec["urn"]
        mp, sp = (urn_cache_path(cfg.path("raw"), urn, s) for s in ("metadata.json", "scores.csv"))
        meta = json.loads(mp.read_text())
        if meta["urn"] != urn or meta["license"]["shortName"] != "CC0":
            raise ValueError("unexpected source identity or license")
        if spec["title_contains"].casefold() not in meta["title"].casefold() or "standardized" not in meta["title"].casefold():
            raise ValueError("unexpected assay condition or score scale")
        gene = next(g for g in meta["targetGenes"] if g["name"] == cfg["protein_id"])
        seq = gene["targetSequence"]["sequence"]
        if gene["targetSequence"]["sequenceType"] != "protein" or (sequence is not None and sequence != seq):
            raise ValueError("inconsistent protein reference sequence")
        sequence = seq
        df = pd.read_csv(sp)
        if not {"accession", "hgvs_pro", "score", *REPLICATES}.issubset(df.columns):
            raise ValueError("missing required source columns")
        pattern = re.compile(rf"^{re.escape(cfg['protein_id'])}:p\.([A-Z][a-z]{{2}})(\d+)([A-Z][a-z]{{2}}|=)$")
        syn, stops, seen = [], [], set()
        counts = {"source_rows": len(df), "excluded_other_or_complex": 0, "excluded_nonfinite": 0,
                  "reference_mismatches": 0, "missense": 0}
        for row in df.to_dict("records"):
            match = pattern.fullmatch(str(row["hgvs_pro"]))
            if not match:
                counts["excluded_other_or_complex"] += 1
                continue
            wt3, position, alt3 = match.groups()
            pos, wt = int(position), AA3_TO_1.get(wt3)
            if not 1 <= pos <= len(seq) or wt != seq[pos - 1]:
                raise ValueError(f"reference residue mismatch in {urn}")
            alt = wt if alt3 == "=" else AA3_TO_1.get(alt3)
            if alt is None:
                raise ValueError("unknown amino acid")
            key = (pos, alt)
            if key in seen:
                raise ValueError(f"duplicate target or control in {urn}")
            seen.add(key)
            score = float(row["score"])
            if not math.isfinite(score):
                counts["excluded_nonfinite"] += 1
                continue
            if wt == alt:
                syn.append(score)
                continue
            if alt == "*":
                stops.append(score)
                continue
            reps = [float(row[c]) if pd.notna(row[c]) and math.isfinite(float(row[c])) else None for c in REPLICATES]
            finite = [r for r in reps if r is not None]
            observations.append({"variant_id": f"{wt}{pos}{alt}", "assay_id": assay, "score": score,
                                 "replicates": reps, "se": float(np.std(finite, ddof=1) / np.sqrt(len(finite))) if len(finite) > 1 else None,
                                 "source_id": urn, "source_row_id": str(row["accession"])})
            counts["missense"] += 1
        controls[assay] = _control_summary(syn, cfg["evaluation"]["min_synonymous_controls"], cfg["evaluation"]["quantile_method"])
        counts["synonymous"] = len(syn)
        counts["stop"] = len(stops)
        counts["stop_median"] = float(np.median(stops)) if stops else None
        correlations = {}
        for i in range(3):
            for j in range(i + 1, 3):
                pairs = [(r["replicates"][i], r["replicates"][j]) for r in observations if r["assay_id"] == assay
                         and r["replicates"][i] is not None and r["replicates"][j] is not None]
                correlations[f"{i+1}_{j+1}"] = float(spearmanr(np.array(pairs)[:, 0], np.array(pairs)[:, 1]).statistic) if len(pairs) > 2 else None
        counts["replicate_spearman"] = correlations
        audit[assay] = counts
        sources[assay] = {"urn": urn, "url": f"https://www.mavedb.org/score-sets/{urn}", "title": meta["title"],
                          "license": "CC0", "published": meta["publishedDate"], "metadata_sha256": file_hash(mp), "scores_sha256": file_hash(sp)}
    return sequence, observations, controls, sources, audit


def _fixture(cfg):
    sequence = "MTEYKLVVVGAG"
    rng = np.random.default_rng(cfg["seed"])
    variants = all_variants(sequence)
    observations = []
    for i, row in enumerate(variants.itertuples()):
        if i == 0:  # entirely unmeasured target
            continue
        for assay in cfg["assays"]:
            if i == 1 and assay == "activity":
                continue
            y = 1 + 0.08 * blosum62(row.wt_aa, row.alt_aa) - 0.5 * (row.pos in (3, 7)) + (0.5 if assay == "activity" and row.pos == 10 else 0)
            reps = (y + rng.normal(0, 0.04, 3)).tolist()
            observations.append({"variant_id": row.variant_id, "assay_id": assay, "score": float(np.mean(reps)),
                                 "replicates": reps, "se": float(np.std(reps, ddof=1)/np.sqrt(3)),
                                 "source_id": "SYNTHETIC_FIXTURE", "source_row_id": f"fixture_{i}_{assay}"})
    controls = {a: {"n": 100, "median": 1.0, "low": 0.9, "high": 1.1} for a in cfg["assays"]}
    return sequence, observations, controls, {"fixture": "Synthetic; no biological claims"}, {}


def ingest(cfg: Config) -> dict:
    """Create a versioned frozen bundle; do not overwrite an existing one."""
    public, private = cfg.path("public"), cfg.path("oracle_private")
    if (public / "manifest.json").exists() or (private / "ledger.sqlite").exists():
        raise FileExistsError("dataset already frozen; use a new dataset version and paths")
    if public.exists() and any(public.iterdir()):
        raise FileExistsError("public destination must be empty; do not mix an existing bundle with new files")
    if cfg.get("source_kind") == "brca_sge":
        from .brca import parse_brca
        sequence, observations, controls, sources, per_assay, variants = parse_brca(cfg)
    else:
        sequence, observations, controls, sources, per_assay = _fixture(cfg) if cfg.is_fixture else _parse(cfg)
        variants = all_variants(sequence)
    valid = set(variants.variant_id)
    if not observations or any(o["variant_id"] not in valid for o in observations):
        raise ValueError("invalid or empty measurement store")
    if len({(o["variant_id"], o["assay_id"]) for o in observations}) != len(observations):
        raise ValueError("duplicate measurement keys")
    public.mkdir(parents=True, exist_ok=True)
    private.mkdir(parents=True, exist_ok=True)
    eligible = {o["variant_id"] for o in observations}
    variants.to_csv(public / "variants.csv", index=False)
    availability = pd.DataFrame([{k: o[k] for k in ("variant_id", "assay_id")} for o in observations])
    availability.to_csv(public / "availability.csv", index=False)
    (public / "reference.fasta").write_text(f">{cfg['protein_id']}\n{sequence}\n")
    assay_info = {a: {"description": spec["description"], "direction": "higher = more of this phenotype",
                      "scale": spec.get("scale", "deposited standardized score"), "synonymous_median": controls[a]["median"],
                      **({"model_center": controls[a]["median"], "model_scale": 1.0, "model_baseline": 0.0}
                         if cfg.get("source_kind") == "brca_sge" else {})}
                  for a, spec in cfg["assays"].items()}
    write_json(public / "assays.json", assay_info)
    (public / "AGENT.md").write_text(
        "# Variant landscape sandbox\n\nPredict every listed variant in every assay. No missense measurements are free.\n"
        "One credit buys one variant's available assay means and replicates. Missing assays are unmeasured.\n"
        "Submit zero-credit predictions first. Pre-register a variant, numerical expectations for each assay,\n"
        "a rationale, an alternative explanation, and what other predictions could change. Then purchase it,\n"
        "write an update citing its event ID, and submit complete checkpoints at the required budgets.\n"
        "Submit a final notebook entry and predictions to close the run. Scores are released privately after submission.\n"
        "Use only the supplied files and your run's tools. No source-table retrieval or other runs' observations.\n"
        "Activity and abundance measure phenotypes; they do not uniquely establish a mechanism.\n")
    measurements = {"schema": VERSION, "observations": observations}
    dataset_hash = digest({"measurements": measurements, "controls": controls, "sequence": sequence, "sources": sources})
    write_json(private / "measurements.json", measurements)
    audit = {"dataset_id": cfg.dataset_id, "dataset_hash": dataset_hash, "fixture": cfg.is_fixture,
             "reference_length": len(sequence), "possible_variants": len(variants), "measured_variants": len(eligible),
             "unmeasured_variants": len(variants)-len(eligible), "measurements": len(observations),
             "per_assay": per_assay, "sources": sources, "controls": controls,
             "quantile_method": cfg["evaluation"]["quantile_method"],
             "prior_target_inspection": cfg.get("prior_target_inspection", "KRAS source counts/reference validation were inspected during design; no target performance tuning."),
             "budget_selection": cfg.get("budget_selection")}
    if cfg.get("source_kind") == "brca_sge":
        audit["coverage_scope"] = "Single-nucleotide-accessible missense variants at represented coding positions; not full-protein saturation. DNA identities remain distinct."
    write_json(cfg.path("evaluator_private") / "ingest_audit.json", audit)
    write_json(cfg.path("evaluator_private") / "truth.json", {"dataset_hash": dataset_hash, "observations": observations, "controls": controls})
    files = {p.name: file_hash(p) for p in sorted(public.iterdir()) if p.is_file()}
    write_json(public / "manifest.json", {"schema": VERSION, "dataset_id": cfg.dataset_id, "dataset_hash": dataset_hash,
        "protein_id": cfg["protein_id"], "fixture": cfg.is_fixture, "role": cfg["role"], "assays": list(cfg["assays"]),
        "n_variants": len(variants), "purchase_unit": "one_variant_all_available_assays", "budget": cfg["budget"],
        "engine": cfg["engine"], "calibration": cfg.get("calibration"), "config_hash": cfg.hash(),
        "source_kind": cfg.get("source_kind", "labelseq"),
        "budget_selection": cfg.get("budget_selection"),
        "public_control_fields": ["synonymous_median"], "files": files})
    return audit
