"""One episode end to end: build the view, drive the policy, snapshot, write artifacts.

A run directory holds exactly what the evaluator consumes:

    molecular_predictions_credits{0,2,5,10}.csv   over the sealed pairs
    molecular_truth.csv                           the sealed pairs' truth
    sealed_pairs.csv                              what the oracle refuses
    ledger.jsonl, notebook.jsonl                  the trace
    episode.json                                  what was bought, why, and the fit

The loop lives here, not in the policies: the budget, the preregistration, the reveal,
the refit and the checkpoints are the same for every policy, and a policy that owned
them could get them wrong. A snapshot is taken after 0, 2, 5 and 10 charged credits,
once the engine has already been refitted on the value that credit bought. A policy
that spends less than ten carries its last snapshot forward, so every policy has four
files and the evaluator's fixed denominator holds across the whole curve.

`episode.json` records the episode's own anchor fit: how many anchor variants it had,
the shrinkage, and every fitted coefficient. That is the audit trail for the claim that
no coefficient was chosen across the split, and it is the first place to look when a
channel earns nothing.
"""

from __future__ import annotations

import csv
import json
import random
import shutil
import statistics as st
from pathlib import Path

from mechanismbox.audit import flatlined, voi_trace
from mechanismbox.dataset import Dataset, Pair, write_truth
from mechanismbox.engine import Engine, EngineConfig, PublicView, default_config
from mechanismbox.oracle import REPLICATE_PRICE, BUDGET, Oracle
from mechanismbox.policies import POLICIES
from mechanismbox.splits import Split, write_sealed_pairs
from mechanismbox.submission import RunRecord, Submission, TerminalStatus, freeze

CHECKPOINTS = (0, 2, 5, 10)
ATTEMPT_CAP = 4 * BUDGET
PREDICTION_COLUMNS = ("variant_id", "assay_id", "predicted_score", "disruption_probability")


def build_view(dataset: Dataset, split: Split) -> PublicView:
    """The agent's whole world: anchor values, the menu's identities, the targets."""
    return PublicView(
        anchors={pair: dataset.z(pair) for pair in split.anchor},
        menu=frozenset(split.query),
        sealed_targets=frozenset(split.sealed),
        variants=dict(dataset.variants),
    )


def run_episode(
    dataset: Dataset,
    split: Split,
    policy_name: str,
    seed: int,
    run_dir: Path,
    config: EngineConfig | None = None,
    replicate_price: int = REPLICATE_PRICE,
) -> dict[str, object]:
    if policy_name not in POLICIES:
        raise ValueError(f"unknown policy {policy_name}; have {sorted(POLICIES)}")
    run_dir.mkdir(parents=True, exist_ok=True)
    view = build_view(dataset, split)
    oracle = Oracle.for_split(dataset, split, run_dir, replicate_price=replicate_price)
    engine = Engine(view, config if config is not None else default_config())
    policy = POLICIES[policy_name]()
    rng = random.Random(seed)
    run_id = f"{policy_name}-s{seed}-split{split.seed}"

    # Entry 1 before any data, then the zero-evidence submission, then the budget opens.
    # The prior has to be frozen before the first reveal or the delta is not a delta.
    oracle.open_notebook(
        f"policy {policy_name}, seed {seed}, split {split.seed}: "
        f"{len(split.anchor)} anchor pairs visible, {len(split.sealed)} sealed targets, "
        f"budget {BUDGET}. Predictions below are formed from public evidence only."
    )
    snapshots: dict[int, Path] = {}
    _snapshot(engine, split.sealed, run_dir, 0, snapshots)
    prior = _submission(engine, split.sealed, run_id, "prior", 0)
    freeze(prior, run_dir)
    vectors: list[dict[str, float]] = [dict(prior.predictions)]
    purchases: list[dict[str, object]] = []
    status = TerminalStatus.COMPLETED
    detail = ""

    # A refusal costs no credit, so a policy that keeps asking for sealed or invalid
    # pairs would never reduce `remaining`. The cap bounds that rather than trusting
    # the policy, which starts to matter once `choose` is an LLM.
    for _ in range(ATTEMPT_CAP):
        if oracle.remaining <= 0:
            status = TerminalStatus.BUDGET_EXHAUSTED
            break
        choice = policy.choose(view, engine, oracle.remaining, rng)
        if choice is None:
            if oracle.spent == 0:
                status = TerminalStatus.ABSTAINED
                detail = "policy declined to spend any credit"
            break
        result = oracle.purchase(
            choice.pair, list(choice.hypothesis_ids), choice.rationale
        )
        if result.z is not None:
            weight = policy.read(view, engine, choice.pair, result.z)
            view.reveal(choice.pair, result.z, weight)
            engine.fit()
        else:
            weight = 0.0
        purchases.append(
            {
                "pair": list(choice.pair),
                "status": result.status,
                "charge": result.charge,
                "remaining": result.remaining,
                "observed_z": result.z,
                "observation_weight": weight,
                "prior_ids": list(choice.prior_ids),
                "gates": list(choice.gates),
            }
        )
        if result.charge:
            vectors.append(_predict_vector(engine, split.sealed))
            if oracle.spent in CHECKPOINTS:
                _snapshot(engine, split.sealed, run_dir, oracle.spent, snapshots)
    oracle.finalize(f"{policy_name}: spent {oracle.spent} of {BUDGET} credits")

    posterior = _submission(engine, split.sealed, run_id, "posterior", oracle.spent)
    freeze(posterior, run_dir)
    steps = voi_trace(vectors)
    flat, flat_reason = flatlined(steps, window=min(5, max(1, len(steps))))
    record = RunRecord(
        run_id=run_id,
        status=status,
        credits_spent=oracle.spent,
        budget=BUDGET,
        prior_digest=prior.digest,
        posterior_digest=posterior.digest,
        detail=detail,
    )

    for credits in CHECKPOINTS:
        if credits not in snapshots:  # a policy that spent less carries the last one forward
            source = snapshots[max(c for c in snapshots if c <= credits)]
            target = run_dir / f"molecular_predictions_credits{credits}.csv"
            shutil.copyfile(source, target)
            snapshots[credits] = target

    write_truth(dataset, run_dir / "molecular_truth.csv", split.sealed)
    write_sealed_pairs(split, run_dir / "sealed_pairs.csv")
    episode = {
        "policy": policy_name,
        "seed": seed,
        "split_seed": split.seed,
        "budget": BUDGET,
        "credits_spent": oracle.spent,
        "run": record.to_dict(),
        "value_of_information": {
            "movement_per_credit": [round(s.movement, 8) for s in steps],
            "flatlined": flat,
            "reason": flat_reason,
        },
        "pairs": {
            "anchor": len(split.anchor),
            "menu": len(split.query),
            "sealed": len(split.sealed),
        },
        "purchases": purchases,
        "policy_summary": policy.summary(),
        "engine": {
            "channels": sorted(engine.config.channels),
            "calibration": engine.calibration.report(),
            "protein_context": engine.config.knowledge.summary(),
            "arm_reliability": {k: round(v, 4) for k, v in engine.arm_reliability().items()},
            "median_sealed_region_support": _median_support(engine, split.sealed),
            "sealed_variants_with_protein_context": _protein_coverage(engine, split.sealed),
        },
    }
    (run_dir / "episode.json").write_text(json.dumps(episode, indent=2) + "\n", encoding="utf-8")
    return episode


def _predict_vector(engine: Engine, sealed: tuple[Pair, ...]) -> dict[str, float]:
    """The held-out probability vector, keyed for the submission and the VOI trace."""
    return {
        f"{variant_id}|{assay_id}": engine.judge(variant_id, assay_id).disruption_probability
        for variant_id, assay_id in sorted(sealed)
    }


def _submission(
    engine: Engine, sealed: tuple[Pair, ...], run_id: str, stage: str, spent: int
) -> Submission:
    """Build the frozen, hashed artifact the run is graded on.

    Without this the trace records every action and none of the answers, which is how 13 of
    15 runs in the audited archive became permanently unscoreable.
    """
    predictions = _predict_vector(engine, sealed)
    return Submission.build(
        run_id=run_id,
        stage=stage,
        predictions=predictions,
        labels={k: (1 if v >= 0.5 else 0) for k, v in predictions.items()},
        credits_spent=spent,
    )


def _median_support(engine: Engine, sealed: tuple[Pair, ...]) -> float:
    """Free evidence behind the median sealed target: the saturation number."""
    supports = [engine.region_support(v) for v in {variant for variant, _ in sealed}]
    return float(st.median(supports)) if supports else 0.0


def _protein_coverage(engine: Engine, sealed: tuple[Pair, ...]) -> dict[str, int]:
    """How many sealed variants a protein file actually covers, so a null is visible.

    The protein channel can only earn anything on the variants it describes. Recording
    the count next to the score is what separates "the context did not help" from "the
    context was not there", which are different findings.
    """
    variants = {variant for variant, _ in sealed}
    known = sum(
        1
        for variant_id in variants
        if engine.residue_context(engine.view.variants[variant_id]).known
    )
    return {"sealed_variants": len(variants), "with_context": known}


def _snapshot(
    engine: Engine,
    sealed: tuple[Pair, ...],
    run_dir: Path,
    credits: int,
    snapshots: dict[int, Path],
) -> Path:
    path = run_dir / f"molecular_predictions_credits{credits}.csv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(PREDICTION_COLUMNS)
        for variant_id, assay_id in sorted(sealed):
            prediction = engine.judge(variant_id, assay_id)
            writer.writerow(
                [
                    variant_id,
                    assay_id,
                    f"{prediction.predicted_score:.6f}",
                    f"{prediction.disruption_probability:.6f}",
                ]
            )
    snapshots[credits] = path
    return path
