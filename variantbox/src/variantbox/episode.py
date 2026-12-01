"""Public-only agent runner and acquisition policies. Never opens private paths."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .common import manifest
from .engine import LandscapeEngine

SYSTEM = """You investigate a protein by choosing single missense variants to measure. One experimental credit reveals
that variant's available activity and abundance results. Your objective is to improve the shared prediction engine on
all remaining measured variants. You choose experiments; the shared engine makes the scored predictions. No result is
free. Form testable expectations, consider alternatives, and revise them using evidence. Phenotypes do not uniquely
establish mechanisms. Use only supplied evidence. Candidate suggestions are advisory: you may choose any unpurchased
available variant. Never claim to have measured a variant without a returned event. Be concise."""

CHOICE_SCHEMA = {"type": "object", "properties": {
    "variant_id": {"type": "string", "description": "Available unpurchased variant, e.g. G12D; empty string to stop"},
    "rationale": {"type": "string"}, "alternative": {"type": "string"},
    "expected_outcomes": {"type": "array", "items": {"type": "object", "properties": {
        "assay_id": {"type": "string"}, "predicted_score": {"type": "number"}, "expectation": {"type": "string"}},
        "required": ["assay_id", "predicted_score", "expectation"], "additionalProperties": False}},
    "implications": {"type": "string", "description": "What predictions elsewhere could change under either outcome?"}},
    "required": ["variant_id", "rationale", "alternative", "expected_outcomes", "implications"], "additionalProperties": False}
UPDATE_SCHEMA = {"type": "object", "properties": {
    "observed_summary": {"type": "string"}, "revision": {"type": "string"}, "next_action": {"type": "string"}},
    "required": ["observed_summary", "revision", "next_action"], "additionalProperties": False}


class LLMChooser:
    def __init__(self, model, candidate_count=24, client=None, usage_path=None):
        if client is None:
            import anthropic
            client = anthropic.Anthropic()
        self.client, self.model, self.candidate_count = client, model, candidate_count
        self.usage = []
        self.usage_path = usage_path

    def _call(self, name, schema, context):
        response = self.client.messages.create(
            model=self.model, max_tokens=8192, system=SYSTEM,
            output_config={"effort": "medium", "format": {"type": "json_schema", "schema": schema}},
            messages=[{"role": "user", "content": "Record the " + name + " decision in the required JSON format.\n" + json.dumps(context, allow_nan=False)}])
        self.usage.append({"input_tokens": response.usage.input_tokens, "output_tokens": response.usage.output_tokens})
        if self.usage_path is not None:
            from .common import write_json
            write_json(Path(self.usage_path), {"model": self.model, "api_calls": len(self.usage), "api_usage": self.usage})
        if response.stop_reason in ("max_tokens", "refusal"):
            raise RuntimeError("model response incomplete: " + response.stop_reason)
        text = "".join(block.text for block in response.content if block.type == "text")
        if not text:
            raise RuntimeError("model did not return a structured scientific decision")
        return json.loads(text)

    def choose(self, context):
        return self._call("choose_experiment", CHOICE_SCHEMA, context)

    def update(self, context):
        return self._call("update_interpretation", UPDATE_SCHEMA, context)


def _expectations(engine, variant):
    i = engine.index[variant]
    return [{"hypothesis_id": "shared_sequence_model", "assay_id": a,
             "predicted_score": float(engine.means[a][i]*engine.scales[a]),
             "expectation": "Posterior forecast; a departure would suggest effects missing from the current sequence model."}
            for a in engine.assays]


def _post(result, pre, chooser=None):
    if chooser:
        update = chooser.update({"pre_registration": pre, "returned_result": result})
    else:
        expected = {o["assay_id"]: o["predicted_score"] for o in pre["predicted_outcomes"]}
        parts = [f"{o['assay_id']}: observed {o['score']:.6g}, expected {expected[o['assay_id']]:.6g}"
                 for o in result["observations"] if o["status"] == "observed"]
        update = {"observed_summary": "; ".join(parts),
                  "revision": "Update the shared sequence posterior with this variant's recorded results; transfer depends on feature similarity and is not a mechanistic conclusion.",
                  "next_action": "Recompute predictions and acquisition scores using the updated posterior."}
    return {"phase": "post", "result_event_id": result["event_id"], "evidence_ids": [result["event_id"]], **update}


def run_episode(public: Path, client, policy="adaptive", seed=0, chooser=None, verbose=False):
    """Run or resume a provisioned session. Receives no operator config or data paths."""
    if policy not in ("static", "random", "diversity", "adaptive", "llm"):
        raise ValueError("unknown policy")
    if policy == "llm" and chooser is None:
        raise ValueError("LLM chooser required")
    bundle = manifest(Path(public))
    budget = client.call("budget")
    if budget["policy"] != policy or budget["seed"] != seed:
        raise ValueError("policy and seed must match the provisioned run")
    settings = budget["settings"]
    if settings["dataset_hash"] != bundle["dataset_hash"]:
        raise ValueError("session does not match public dataset")
    from .common import digest
    if settings["public_manifest_hash"] != digest(bundle):
        raise ValueError("session public configuration differs")
    engine = LandscapeEngine(public, settings["engine"])
    available = pd.read_csv(Path(public) / "availability.csv")
    by_assay = {a: set(available.loc[available.assay_id == a, "variant_id"]) for a in engine.assays}
    eligible = set(available.variant_id)
    history = client.call("observations")
    purchased = [r["variant_id"] for r in history]
    for result in history:
        engine.update(result["observations"])
    notes = client.call("notebook")
    rng = np.random.default_rng(seed)
    # Fixed random permutation makes resume independent of the number of previous draws.
    random_order = [engine.ids[i] for i in rng.permutation(len(engine.ids)) if engine.ids[i] in eligible]
    if budget["state"] in ("SUBMITTED", "SCORED"):
        return {"run_id": budget["run_id"], "credits_spent": budget["spent"], "already_submitted": True}
    if budget["state"] == "INITIALIZED":
        if not notes:
            client.call("append_note", entry={"phase": "initial", "rationale": "Start with a frozen sequence-only prior and no missense observations.",
                "alternatives": ["Residue-specific effects may differ from transferable substitution effects."],
                "next_action": "Submit full zero-credit predictions before acquiring evidence."})
        client.call("submit", predictions=engine.predictions())
    if budget["state"] == "OBSERVED":
        pre = next(n for n in reversed(notes) if n["phase"] == "pre")
        client.call("append_note", entry=_post(history[-1], pre, chooser))
    while True:
        budget = client.call("budget")
        if budget["checkpoint_due"]:
            client.call("submit", predictions=engine.predictions())
        if policy == "static" or budget["remaining"] == 0:
            break
        notes = client.call("notebook")
        if any(n["phase"] == "final" for n in notes):
            break  # Recover after an interrupted final submission.
        if budget["state"] == "PRE_REGISTERED":
            pre = next(n for n in reversed(notes) if n["phase"] == "pre")
            variant, entry_id = pre["planned_experiment"]["variant_id"], pre["entry_id"]
        else:
            remaining = [v for v in engine.ids if v in eligible and v not in purchased]
            if not remaining:
                break
            indices = np.array([engine.index[v] for v in remaining])
            acquisition = engine.acquisition(by_assay)
            if policy == "random":
                variant = next(v for v in random_order if v not in purchased)
            elif policy == "diversity":
                if purchased:
                    selected = engine.X[[engine.index[v] for v in purchased]]
                    # Squared distances to each purchased feature vector; no hidden labels.
                    distance = (engine.X[indices]**2).sum(1)[:, None]+(selected**2).sum(1)[None, :]-2*engine.X[indices]@selected.T
                    variant = remaining[int(np.argmax(np.maximum(distance, 0).min(1)))]
                else:
                    variant = remaining[int(np.argmax((engine.X[indices]**2).sum(1)))]
            else:
                variant = remaining[int(np.argmax(acquisition[indices]))]
            pre = {"phase": "pre", "planned_experiment": {"variant_id": variant}, "predicted_outcomes": _expectations(engine, variant),
                   "rationale": {"random": "Seeded random baseline: estimate learning from an unbiased sample of available variants.",
                                  "diversity": "Choose a variant distant from purchased variants in the permitted sequence feature space.",
                                  "adaptive": "Choose high posterior uncertainty, with a small weight for effects that changed after observations."}.get(policy, ""),
                   "alternatives": ["Observed severity may be specific to this residue rather than transferable across similar substitutions."],
                   "next_action": "Compare the forecast with the result, then revise predictions for variants sharing residue and substitution features."}
            if chooser:
                order = sorted(remaining, key=lambda v: -acquisition[engine.index[v]])[:chooser.candidate_count]
                sequence = "".join(s for s in (Path(public)/"reference.fasta").read_text().splitlines() if not s.startswith(">"))
                context = {"protein": bundle["protein_id"], "sequence": sequence, "budget": budget,
                    "assays": json.loads((Path(public)/"assays.json").read_text()),
                    "unavailable_variants": sorted(set(engine.ids)-eligible), "purchased_variants": purchased,
                    "endpoint_missingness": {a: sorted(eligible-by_assay[a]) for a in engine.assays},
                    "candidate_suggestions": [{"variant_id": v, "acquisition": float(acquisition[engine.index[v]]),
                                               "forecasts": _expectations(engine, v)} for v in order],
                    "all_purchased_means": [{"variant_id": r["variant_id"],
                        **{o["assay_id"]: round(o["score"], 6) for o in r["observations"] if o["status"] == "observed"}} for r in history],
                    "recent_results": history[-6:], "recent_notes": notes[-6:]}
                decision = chooser.choose(context)
                variant = decision["variant_id"]
                if not variant:
                    break
                if variant not in remaining:
                    raise ValueError("LLM selected an unavailable or purchased variant")
                pre.update(planned_experiment={"variant_id": variant}, rationale=decision["rationale"],
                    alternatives=[decision["alternative"]], next_action=decision["implications"],
                    predicted_outcomes=[{"hypothesis_id": "agent_expectation", **o} for o in decision["expected_outcomes"]])
            entry_id = client.call("append_note", entry=pre)["entry_id"]
        result = client.call("purchase", variant_id=variant, pre_entry_id=entry_id)
        if result["status"] != "observed":
            raise RuntimeError("purchase rejected: " + result["status"])
        client.call("append_note", entry=_post(result, pre, chooser))
        engine.update(result["observations"])
        purchased.append(variant)
        history.append(result)
        if verbose and (len(purchased) % 25 == 0 or budget["total"] <= 10):
            print(f"{budget['run_id']} {policy}: {len(purchased)}/{budget['total']} variants purchased", flush=True)
    # Save the exact early-stop state as well as configured milestones.
    notes = client.call("notebook")
    if not any(n["phase"] == "final" for n in notes):
        client.call("submit", predictions=engine.predictions())
        client.call("append_note", entry={"phase": "final", "revision": "Submit the posterior based only on this run's purchased measurements. Generalization and mechanistic claims require independent evaluation.",
                    "next_action": "Freeze predictions for private evaluation."})
    client.call("submit", predictions=engine.predictions(), kind="final")
    return {"run_id": client.session["run_id"], "policy": policy, "credits_spent": len(purchased),
            "seed": seed, "model": getattr(chooser, "model", None),
            "api_usage": chooser.usage if chooser else [], "scores": "withheld until operator evaluation"}
