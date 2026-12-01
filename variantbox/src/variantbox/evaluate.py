"""Operator-only scoring and trace audit; never exposed through the agent API."""
from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score

from .common import canonical, digest, manifest, write_json


def _spearman(y, p):
    if len(y) < 3 or np.ptp(y) == 0 or np.ptp(p) == 0:
        return None
    value = float(spearmanr(y, p).statistic)
    return value if np.isfinite(value) else None


def _macro(values):
    # Strict macro average: any undefined endpoint makes the aggregate undefined.
    return float(np.mean(values)) if values and all(v is not None for v in values) else None


def _delta(current, reference):
    return current-reference if current is not None and reference is not None else None


def score(predictions, truth, controls, variants, excluded=(), bootstrap=0, seed=0):
    remaining = truth[~truth.variant_id.isin(excluded)]
    joined = remaining.merge(pd.DataFrame(predictions), on=["variant_id", "assay_id"], validate="one_to_one", suffixes=("_true", "_pred"))
    if len(joined) != len(remaining) or not np.isfinite(joined.score_pred).all():
        raise ValueError("incomplete predictions")
    joined = joined.merge(variants[["variant_id", "pos"]], on="variant_id", validate="many_to_one")
    per_assay = {}
    for assay in controls:
        group = joined[joined.assay_id == assay]
        y, p = group.score_true.to_numpy(), group.score_pred.to_numpy()
        result = {"n": len(group), "spearman": _spearman(y, p), "mae": float(np.mean(np.abs(y-p))) if len(y) else None}
        for name, threshold, direction in (("reduced", controls[assay]["low"], -1), ("increased", controls[assay]["high"], 1)):
            labels = (y < threshold) if name == "reduced" and threshold is not None else (y > threshold) if threshold is not None else None
            result[name] = {"threshold": threshold, "n_positive": int(labels.sum()) if labels is not None else None,
                "prevalence": float(labels.mean()) if labels is not None and len(labels) else None,
                "auprc": float(average_precision_score(labels, direction*p)) if labels is not None and 0 < labels.sum() < len(labels) else None}
        per_assay[assay] = result
    out = {"n_measurements": len(joined), "n_remaining_variants": int(joined.variant_id.nunique()),
           "n_excluded_variants": len(set(excluded)), "per_assay": per_assay,
           "macro_spearman": _macro([v["spearman"] for v in per_assay.values()]),
           "macro_auprc_reduced": _macro([v["reduced"]["auprc"] for v in per_assay.values()]),
           "macro_auprc_increased": _macro([v["increased"]["auprc"] for v in per_assay.values()])}
    if bootstrap:
        rng, residues = np.random.default_rng(seed), joined.pos.unique()
        arrays = {}
        for a in controls:
            group = joined[joined.assay_id == a]
            arrays[a] = {pos: g[["score_true", "score_pred"]].to_numpy() for pos, g in group.groupby("pos")}
        draws = []
        for _ in range(bootstrap):
            picked = rng.choice(residues, len(residues), replace=True)
            values = []
            for by_position in arrays.values():
                parts = [by_position[p] for p in picked if p in by_position]
                data = np.concatenate(parts) if parts else np.empty((0, 2))
                values.append(_spearman(data[:, 0], data[:, 1]))
            value = _macro(values)
            if value is not None:
                draws.append(value)
        out["macro_spearman_ci95_residue_bootstrap"] = np.quantile(draws, [0.025, 0.975]).tolist() if draws else None
        out["bootstrap_valid_samples"] = len(draws)
    return out


def audit(db, run_id):
    errors, events, notes = [], [], {}
    for entry_id, body, sha in db.execute("SELECT entry_id,body,sha256 FROM notes WHERE run_id=? ORDER BY seq", (run_id,)):
        if hashlib.sha256(body.encode()).hexdigest() != sha:
            errors.append("notebook hash mismatch")
        notes[entry_id] = {"entry_id": entry_id, "sha256": sha, **json.loads(body)}
    previous, active_pre, pending_result, spent, appeared = None, None, None, 0, set()
    for body, sha in db.execute("SELECT body,sha256 FROM events WHERE run_id=? ORDER BY seq", (run_id,)):
        event = json.loads(body)
        if hashlib.sha256(body.encode()).hexdigest() != sha or event["previous_sha256"] != previous:
            errors.append("event chain mismatch")
        previous = sha
        payload = event["payload"]
        if event["kind"] == "notebook":
            note = notes.get(payload["entry_id"])
            if not note or note["sha256"] != payload["sha256"]:
                errors.append("missing or mismatched notebook entry")
            elif payload["phase"] == "pre":
                if pending_result:
                    errors.append("experiment lacks post-result update")
                active_pre = note
            elif payload["phase"] == "post":
                if note["result_event_id"] != pending_result:
                    errors.append("post entry cites the wrong result")
                pending_result = None
        elif event["kind"] == "purchase":
            if not active_pre or active_pre["entry_id"] != payload["pre_entry_id"] or active_pre["planned_experiment"].get("variant_id") != payload["variant_id"]:
                errors.append("purchase does not match prior registration")
            if payload["variant_id"] in appeared or payload["charge"] != 1:
                errors.append("duplicate purchase or incorrect charge")
            appeared.add(payload["variant_id"])
            spent += payload["charge"]
            if payload["spent"] != spent:
                errors.append("purchase spend mismatch")
            active_pre, pending_result = None, event["event_id"]
        events.append({**event, "sha256": sha})
    if pending_result:
        errors.append("final observation lacks an update")
    actual_spent = db.execute("SELECT spent FROM runs WHERE run_id=?", (run_id,)).fetchone()[0]
    if spent != actual_spent:
        errors.append("ledger spend mismatch")
    snapshots = []
    for kind, s, body, sha in db.execute("SELECT kind,spent,body,sha256 FROM snapshots WHERE run_id=? ORDER BY spent", (run_id,)):
        if hashlib.sha256(body.encode()).hexdigest() != sha:
            errors.append("submission hash mismatch")
            continue
        snapshot = json.loads(body)
        purchased = [e["payload"]["variant_id"] for e in events if e["kind"] == "purchase" and e["payload"]["spent"] <= s]
        if snapshot["spent"] != s or snapshot["revealed_variants"] != purchased:
            errors.append("checkpoint reveal mask mismatch")
        if not any(e["kind"] == "submission" and e["payload"] == {"kind": kind, "spent": s, "sha256": sha} for e in events):
            errors.append("submission is not in the event chain")
        snapshots.append({"kind": kind, "spent": s, "sha256": sha})
    return {"valid": not errors, "errors": errors, "charged_variants": spent}, events, list(notes.values()), snapshots


def evaluate(cfg, run_id, *, bootstrap=None):
    public = cfg.path("public")
    bundle = manifest(public)
    ledger = cfg.path("oracle_private") / "ledger.sqlite"
    with sqlite3.connect(ledger) as db:
        row = db.execute("SELECT state,policy,seed,spent,total,settings FROM runs WHERE run_id=?", (run_id,)).fetchone()
        if not row:
            raise ValueError("unknown run")
        state, policy, seed, spent, total, settings = row
        if state not in ("SUBMITTED", "SCORED"):
            raise PermissionError("scores are available only after final submission")
        settings = json.loads(settings)
        if settings["dataset_hash"] != bundle["dataset_hash"] or settings["public_manifest_hash"] != digest(bundle):
            raise ValueError("run and dataset configuration differ")
        truth_file = json.loads((cfg.path("evaluator_private") / "truth.json").read_text())
        expected = db.execute("SELECT value FROM metadata WHERE key='bundle'").fetchone()[0]
        if digest({"manifest": bundle, "measurements": truth_file["observations"]}) != expected:
            raise ValueError("private truth changed since the run was created")
        ingest_audit = json.loads((cfg.path("evaluator_private") / "ingest_audit.json").read_text())
        sequence = "".join(s for s in (public / "reference.fasta").read_text().splitlines() if not s.startswith(">"))
        fingerprint = digest({"measurements": {"schema": bundle["schema"], "observations": truth_file["observations"]},
                              "controls": truth_file["controls"], "sequence": sequence, "sources": ingest_audit["sources"]})
        if fingerprint != bundle["dataset_hash"]:
            raise ValueError("private thresholds or source metadata changed")
        integrity, events, notes, snapshots = audit(db, run_id)
        if not integrity["valid"]:
            raise ValueError("trace integrity audit failed: " + "; ".join(integrity["errors"]))
        cps = {s: json.loads(b) for s, b in db.execute("SELECT spent,body FROM snapshots WHERE run_id=? AND kind='checkpoint'", (run_id,))}
        if 0 not in cps:
            raise ValueError("missing zero-credit snapshot")
        final = json.loads(db.execute("SELECT body FROM snapshots WHERE run_id=? AND kind='final'", (run_id,)).fetchone()[0])
        base = cps[0]["predictions"]
        # A final early-stop snapshot is eligible for carry-forward at later budgets.
        timeline = {**cps, spent: final}
        truth, variants = pd.DataFrame(truth_file["observations"]), pd.read_csv(public / "variants.csv")
        controls = truth_file["controls"]
        if policy in ("static", "random", "diversity", "adaptive", "llm"):
            from .engine import LandscapeEngine
            engine = LandscapeEngine(public, settings["engine"])
            reveals = {v: json.loads(b) for v, b in db.execute("SELECT variant_id,payload FROM reveals WHERE run_id=? ORDER BY rowid", (run_id,))}
            replay = []
            for snapshot in sorted([*cps.values(), final], key=lambda s: s["spent"]):
                for variant in snapshot["revealed_variants"]:
                    if variant not in replay:
                        engine.update(reveals[variant]["observations"])
                        replay.append(variant)
                expected_predictions = {(p["variant_id"], p["assay_id"]): p["score"] for p in engine.predictions()}
                if any(not np.isclose(p["score"], expected_predictions[(p["variant_id"], p["assay_id"])], rtol=1e-9, atol=1e-10) for p in snapshot["predictions"]):
                    raise ValueError("shared-engine predictions do not match purchased observations")
            integrity["shared_engine_replay"] = True
        curve = []
        for budget in settings["budget"]["checkpoints"]:
            actual = max(s for s in timeline if s <= budget)
            snapshot = timeline[actual]
            current = score(snapshot["predictions"], truth, controls, variants, snapshot["revealed_variants"])
            matched = score(base, truth, controls, variants, snapshot["revealed_variants"])
            curve.append({"credits": budget, "actual_spent": actual, "carried_forward": actual != budget,
                          "scores": current, "zero_credit_on_same_targets": matched,
                          "delta_macro_spearman": _delta(current["macro_spearman"], matched["macro_spearman"])})
        n_boot = cfg["evaluation"]["bootstrap_samples"] if bootstrap is None else bootstrap
        final_score = score(final["predictions"], truth, controls, variants, final["revealed_variants"], n_boot, seed=0)
        matched_final = score(base, truth, controls, variants, final["revealed_variants"])
        xs = [c["credits"] for c in curve]
        def area(values):
            return float(np.trapezoid(values, xs)/total) if total and all(v is not None for v in values) else None
        out = {"run_id": run_id, "dataset_id": bundle["dataset_id"], "dataset_hash": bundle["dataset_hash"],
               "policy": policy, "seed": seed, "credits_spent": spent, "credits_total": total,
               "checkpoints": curve, "final": final_score, "final_zero_credit_on_same_targets": matched_final,
               "delta_final_minus_matched_zero": _delta(final_score["macro_spearman"], matched_final["macro_spearman"]),
               "learning_curve_auc_macro_spearman": area([c["scores"]["macro_spearman"] for c in curve]),
               "learning_curve_auc_matched_delta": area([c["delta_macro_spearman"] for c in curve]),
               "macro_rule": "undefined if any endpoint is undefined", "audit": integrity,
               "scoring_population": "measured variants unpurchased at each checkpoint; populations differ across policies"}
        run_dir = cfg.path("runs") / run_id
        write_json(run_dir / "scores.json", out)
        write_json(run_dir / "trace.json", {"events": events, "notebook": notes, "snapshots": snapshots, "settings": settings})
        notebook = [f"# {run_id}\n"]
        for note in notes:
            notebook += [f"## {note['phase']} · {note['entry_id']}\n", note.get("rationale", ""),
                         note.get("observed_summary") or "", note.get("revision", ""), note.get("next_action", ""), ""]
        (run_dir / "notebook.md").write_text("\n\n".join(notebook))
        db.execute("UPDATE runs SET state='SCORED' WHERE run_id=?", (run_id,))
    return out
