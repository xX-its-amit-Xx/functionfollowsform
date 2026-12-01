"""Development-only engine/budget calibration. Refuses target datasets."""
from __future__ import annotations

import numpy as np

from .api import LocalClient
from .common import write_json
from .episode import run_episode
from .evaluate import evaluate
from .lab import LandscapeLab


def calibrate(cfg, precisions=(0.5, 2.0), noises=(0.25,), seeds=3):
    if cfg["role"] != "calibration":
        raise PermissionError("calibration must use a development protein")
    if seeds < 2:
        raise ValueError("use at least two random seeds")
    lab = LandscapeLab(cfg.path("public"), cfg.path("oracle_private"))
    results = []
    try:
        for precision in precisions:
            for noise in noises:
                settings = {**cfg["engine"], "prior_precision": precision, "noise": noise}
                for policy, seed in [("static", 0), ("diversity", 0), ("adaptive", 0), *[("random", s) for s in range(seeds)]]:
                    session = lab.create_run(policy, seed, engine=settings, calibration=True)
                    run_episode(cfg.path("public"), LocalClient(lab, session), policy, seed)
                    result = evaluate(cfg, session["run_id"], bootstrap=0)
                    results.append({"precision": precision, "noise": noise, "policy": policy, "seed": seed,
                        "run_id": session["run_id"], "auc_matched_delta": result["learning_curve_auc_matched_delta"],
                        "curve": [{"credits": c["credits"], "matched_delta": c["delta_macro_spearman"],
                                   "macro_spearman": c["scores"]["macro_spearman"]} for c in result["checkpoints"]]})
                    print(f"development {policy} seed={seed} precision={precision} noise={noise} complete", flush=True)
        candidates = []
        for precision in precisions:
            for noise in noises:
                subset = [r for r in results if r["precision"] == precision and r["noise"] == noise and r["policy"] == "random"]
                for point, credits in enumerate(cfg["budget"]["checkpoints"]):
                    gains = [r["curve"][point]["matched_delta"] for r in subset]
                    if all(g is not None for g in gains):
                        candidates.append({"precision": precision, "noise": noise, "credits": credits,
                            "random_mean_matched_gain": float(np.mean(gains)), "random_sd": float(np.std(gains, ddof=1))})
        positive = [c for c in candidates if c["credits"] > 0]
        if not positive:
            raise ValueError("no defined development scores")
        best = max(positive, key=lambda c: c["random_mean_matched_gain"])
        near_best = [c for c in positive if c["random_mean_matched_gain"] >= 0.9*best["random_mean_matched_gain"]]
        selected = min(near_best, key=lambda c: (c["credits"], -c["random_mean_matched_gain"])) if near_best else best
        report = {"development_dataset": cfg.dataset_id, "dataset_hash": lab.manifest["dataset_hash"],
            "selection_rule": "random-only: smallest budget reaching 90% of best mean matched Spearman gain; best engine at chosen budget",
            "target_results_used": False, "recommended": selected,
            "recommended_engine": {**cfg["engine"], "prior_precision": selected["precision"], "noise": selected["noise"]},
            "candidates": candidates, "runs": results,
            "limitation": "Transfer to another protein is unverified; this is a small calibration, not a power analysis."}
        write_json(cfg.path("runs") / "calibration.json", report)
        return report
    finally:
        lab.close()
