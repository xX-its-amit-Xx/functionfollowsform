import json

import pandas as pd
import pytest

from variantbox.common import manifest, urn_cache_path
from variantbox.data import _parse, ingest


def test_public_bundle_has_only_permitted_fields(landscape):
    cfg, _ = landscape
    public = cfg.path("public")
    assert {p.name for p in public.iterdir()} == {"variants.csv", "availability.csv", "reference.fasta", "assays.json", "AGENT.md", "manifest.json"}
    assert list(pd.read_csv(public/"variants.csv")) == ["variant_id", "pos", "wt_aa", "alt_aa"]
    assert list(pd.read_csv(public/"availability.csv")) == ["variant_id", "assay_id"]
    bundle = manifest(public)
    assert bundle["n_variants"] == 12*19
    assert not any("source_row" in p.read_text() or "replicates" in p.read_text() for p in public.glob("*.json"))
    assert all(set(a) == {"description", "direction", "scale", "synonymous_median"} for a in json.loads((public/"assays.json").read_text()).values())


def test_existing_bundle_cannot_be_overwritten(landscape):
    cfg, _ = landscape
    with pytest.raises(FileExistsError):
        ingest(cfg)


def test_public_file_checksums_are_verified(landscape):
    cfg, _ = landscape
    (cfg.path("public")/"variants.csv").write_text("tampered\n")
    with pytest.raises(ValueError, match="checksum"):
        manifest(cfg.path("public"))


@pytest.mark.parametrize("change", ["reference", "duplicate", "condition", "license"])
def test_source_identity_and_reference_checks(tmp_path, change):
    from variantbox.config import Config
    cfg = Config(raw={"protein_id": "TEST", "paths": {"raw": "raw"},
        "assays": {"a": {"urn": "urn:test", "title_contains": "abundance — baseline"}},
        "evaluation": {"min_synonymous_controls": 20, "quantile_method": "linear"}}, root=tmp_path, source_path=tmp_path/"config")
    raw = cfg.path("raw")
    raw.mkdir()
    metadata = {"urn": "urn:test", "license": {"shortName": "CC0"}, "title": "TEST abundance — baseline (standardized)",
        "publishedDate": "2026-10-16", "targetGenes": [{"name": "TEST", "targetSequence": {"sequence": "MA", "sequenceType": "protein"}}]}
    rows = [{"accession": "row1", "hgvs_pro": "TEST:p.Ala2Gly", "score": 0.5},
            {"accession": "row2", "hgvs_pro": "TEST:p.Ala2=", "score": 1.0}]
    if change == "reference":
        rows[0]["hgvs_pro"] = "TEST:p.Gly2Ala"
    elif change == "duplicate":
        rows.append(dict(rows[0]))
    elif change == "condition":
        metadata["title"] = "TEST abundance — another condition (standardized)"
    elif change == "license":
        metadata["license"]["shortName"] = "unknown"
    for row in rows:
        row.update({f"standardized_score_replicate_{i}": row["score"] for i in (1, 2, 3)})
    urn_cache_path(raw, "urn:test", "metadata.json").write_text(json.dumps(metadata))
    pd.DataFrame(rows).to_csv(urn_cache_path(raw, "urn:test", "scores.csv"), index=False)
    with pytest.raises(ValueError):
        _parse(cfg)
