from pathlib import Path

import pytest

from variantbox.config import load_config
from variantbox.data import ingest
from variantbox.engine import LandscapeEngine
from variantbox.lab import LandscapeLab

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def landscape(tmp_path):
    cfg = load_config(ROOT / "configs/landscape_demo.yaml", root=tmp_path)
    ingest(cfg)
    lab = LandscapeLab(cfg.path("public"), cfg.path("oracle_private"))
    yield cfg, lab
    lab.close()


@pytest.fixture
def ready(landscape):
    cfg, lab = landscape
    session = lab.create_run("external")
    engine = LandscapeEngine(cfg.path("public"))
    lab.submit(session["run_id"], engine.predictions())
    return cfg, lab, session["run_id"], engine


def pre(lab, rid, variant, value=1.0):
    return lab.append_note(rid, {"phase": "pre", "planned_experiment": {"variant_id": variant},
        "predicted_outcomes": [{"hypothesis_id": "test", "assay_id": a, "predicted_score": value, "expectation": "Near reference"} for a in lab.assays],
        "rationale": "Test transfer between related substitutions.", "alternatives": ["The effect is specific to this residue."],
        "next_action": "Update predictions for related substitutions."})["entry_id"]


def post(lab, rid, result):
    lab.append_note(rid, {"phase": "post", "result_event_id": result["event_id"], "observed_summary": "Recorded assay results returned.",
                          "revision": "Revise expectations using the returned measurements."})


def finish(lab, rid, predictions):
    lab.submit(rid, predictions)
    lab.append_note(rid, {"phase": "final", "revision": "Freeze the current predictions."})
    lab.submit(rid, predictions, "final")
