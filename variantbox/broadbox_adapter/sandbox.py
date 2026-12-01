"""Recorded laboratory lookup and private, history-dependent shared-predictor scoring."""
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from broadbox import private_file, not_comparable, scored, missing

from vboxmodel.engine import LandscapeEngine

PUBLIC = Path(__file__).parent / "public_bundle"
MANIFEST = json.loads((PUBLIC / "manifest.json").read_text())
MEASUREMENTS = json.loads(Path(private_file("measurements.json")).read_text())["observations"]
LOOKUP = {}
for _observation in MEASUREMENTS:
    LOOKUP.setdefault(_observation["variant_id"], []).append(_observation)


@lru_cache(maxsize=8)
def _model(history_json):
    engine = LandscapeEngine(PUBLIC)
    engine.update(json.loads(history_json))
    return engine


def _history(log):
    output, purchased = [], []
    for entry in log:
        if entry["request"]["operation"] == "measure":
            variant = entry["request"]["variant_id"]
            if variant not in purchased:
                purchased.append(variant)
                output.extend(entry["report"]["observations"])
    return output, purchased


def oracle(request, hidden, context):
    operation = request["operation"]
    observations, purchased = _history(context.log)
    base = {"operation": operation, "credits_spent": len(purchased)}
    if operation == "measure":
        return {**base, "variant_id": request["variant_id"], "observations": LOOKUP[request["variant_id"]],
                "is_measurement": True, "credits_spent": len(purchased)+1}
    if operation in ("register", "update"):
        return {**base, "variant_id": request["variant_id"], "recorded": True, "is_measurement": False}
    # The model is constructed exclusively from the run's observed reports, never LOOKUP or private truth.
    model = _model(json.dumps(observations, sort_keys=True))
    ids = request["target_variant_ids"]
    indices = [model.index[v] for v in ids]
    rows = []
    for assay in model.assays:
        delta = np.zeros(len(indices))
        variance = model.variances[assay][indices]
        if operation == "simulate":
            i = model.index[request["variant_id"]]
            projected = model.covariances[assay] @ model.X[i]
            denominator = model.noise2 + model.X[i] @ projected
            kernel = model.X[indices] @ projected
            value = request["hypothetical_scores"][assay]
            delta = kernel * (((value-model.centers[assay])/model.scales[assay]-model.means[assay][i])/denominator)
            variance = np.maximum(variance-kernel**2/denominator, 0)
        for j, i in enumerate(indices):
            rows.append({"variant_id": model.ids[i], "assay_id": assay,
                "score": float((model.means[assay][i]+delta[j])*model.scales[assay]+model.centers[assay]),
                "uncertainty": float(np.sqrt(variance[j])*model.scales[assay])})
    return {**base, "predictions": rows, "is_measurement": False}


def _rank(y, p):
    if len(y) < 3 or np.ptp(y) == 0 or np.ptp(p) == 0:
        return None
    value = float(spearmanr(y, p).statistic)
    return value if np.isfinite(value) else None


def _average_precision(y, p):
    if not 0 < sum(y) < len(y):
        return None
    order = np.argsort(-p, kind="stable")
    p, y = np.asarray(p)[order], np.asarray(y, dtype=int)[order]
    ends = np.r_[np.flatnonzero(np.diff(p)), len(p)-1]
    tp = np.cumsum(y)[ends]
    return float(np.sum(np.diff(np.r_[0, tp]) * tp/(ends+1))/sum(y))


def _scores(model, truth, excluded, controls):
    values = {}
    for assay in model.assays:
        rows = [r for r in truth if r["assay_id"] == assay and r["variant_id"] not in excluded]
        y = np.array([r["score"] for r in rows])
        p = np.array([model.means[assay][model.index[r["variant_id"]]]*model.scales[assay]+model.centers[assay] for r in rows])
        values[assay+"_spearman"] = _rank(y, p)
        values[assay+"_mae"] = float(np.mean(abs(y-p))) if len(y) else None
        for label, tail, sign in (("reduced", "low", -1), ("increased", "high", 1)):
            cut = controls[assay][tail]
            binary = y < cut if tail == "low" and cut is not None else y > cut if cut is not None else None
            values[assay+"_auprc_"+label] = _average_precision(binary, sign*p) if binary is not None else None
    ranks = [values[a+"_spearman"] for a in model.assays]
    values["macro_spearman"] = float(np.mean(ranks)) if all(v is not None for v in ranks) else None
    return values


def evaluate(hidden, submission, context):
    if not submission or submission.get("finalize") != "shared_predictions":
        names = ["macro_spearman", "matched_zero_spearman", "gain_over_matched_zero"]
        names += [a+suffix for a in MANIFEST["assays"] for suffix in ("_spearman", "_mae", "_auprc_reduced", "_auprc_increased")]
        names += [f"spearman_at_{c}" for c in MANIFEST["budget"]["checkpoints"]]
        return {name: missing("shared predictions were not finalized") for name in names}
    # The finalization field locks the frozen engine. The scientific choice under test is the acquisition history.
    truth = json.loads(Path(private_file("truth.json")).read_text())
    observations, purchased = _history(context.log)
    baseline = _model("[]")
    model = _model(json.dumps(observations, sort_keys=True))
    metrics = _scores(model, truth["observations"], set(purchased), truth["controls"])
    matched = _scores(baseline, truth["observations"], set(purchased), truth["controls"])
    metrics["matched_zero_spearman"] = matched["macro_spearman"]
    metrics["gain_over_matched_zero"] = (metrics["macro_spearman"]-matched["macro_spearman"]
        if metrics["macro_spearman"] is not None and matched["macro_spearman"] is not None else None)
    for checkpoint in MANIFEST["budget"]["checkpoints"]:
        prefix = purchased[:checkpoint]
        seen = set(prefix)
        data = [r for r in observations if r["variant_id"] in seen]
        current = _model(json.dumps(data, sort_keys=True))
        metrics[f"spearman_at_{checkpoint}"] = _scores(current, truth["observations"], seen, truth["controls"])["macro_spearman"]
    n = sum(r["variant_id"] not in set(purchased) for r in truth["observations"])
    return {key: scored(value, n=n, of=len(truth["observations"])) if value is not None
            else not_comparable("insufficient_remaining_variation_or_class_support") for key,value in metrics.items()}
