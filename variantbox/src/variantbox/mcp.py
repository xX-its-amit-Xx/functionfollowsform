"""Scoped MCP tools over the authenticated lab; no operator operations."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .common import manifest
from .schemas import LandscapeNote


def build_mcp(public: Path, client):
    try:
        from mcp.server.fastmcp import FastMCP
    except ImportError:
        raise RuntimeError('Install the sandbox extra: uv pip install -e ".[sandbox]"') from None
    public = Path(public)
    bundle = manifest(public)
    variants = pd.read_csv(public / "variants.csv").to_dict("records")
    availability = pd.read_csv(public / "availability.csv")
    from .planning import PlanningSession
    planning = PlanningSession(public, client)
    mcp = FastMCP("VariantBox")

    @mcp.tool()
    def describe_world() -> dict:
        """Read the reference, permitted assay metadata and experiment protocol. No target scores."""
        return {"dataset": bundle, "assays": json.loads((public/"assays.json").read_text()),
                "reference": (public/"reference.fasta").read_text(), "protocol": (public/"AGENT.md").read_text(),
                "notebook_schema": LandscapeNote.model_json_schema(),
                "pre_entry_requirements": "planned_experiment.variant_id; one predicted_outcome per assay with hypothesis_id, assay_id, expectation and predicted_score; rationale; alternatives; next_action describing implications elsewhere",
                "post_entry_requirements": "result_event_id of latest purchase; observed_summary; revision",
                "final_entry_requirements": "revision; complete the latest post entry and due checkpoints first"}

    @mcp.tool()
    def list_variants(offset: int = 0, limit: int = 100) -> dict:
        """List substitution identities and available assays. Contains no measured values."""
        if offset < 0 or not 1 <= limit <= 500:
            raise ValueError("offset must be nonnegative; limit must be 1..500")
        rows = [{**v, "available_assays": availability.loc[availability.variant_id == v["variant_id"], "assay_id"].tolist()}
                for v in variants[offset:offset+limit]]
        return {"variants": rows, "total": len(variants), "next_offset": offset+limit if offset+limit < len(variants) else None}

    @mcp.tool()
    def get_budget() -> dict:
        """Read this run's credit balance, state, frozen engine settings and due checkpoints."""
        return client.call("budget")

    @mcp.tool()
    def read_observations() -> list[dict]:
        """Read only this run's purchased measurements; no charge."""
        return client.call("observations")

    @mcp.tool()
    def read_notebook() -> list[dict]:
        """Read this run's append-only notebook."""
        return client.call("notebook")

    @mcp.tool()
    def append_notebook(entry: LandscapeNote) -> dict:
        """Append an initial/pre/post/final entry. See describe_world for requirements."""
        return client.call("append_note", entry=entry.model_dump(mode="json"))

    @mcp.tool()
    def purchase_variant(variant_id: str, pre_entry_id: str) -> dict:
        """Spend one credit for a registered variant's available endpoints. Retries are cached."""
        return client.call("purchase", variant_id=variant_id, pre_entry_id=pre_entry_id)

    @mcp.tool()
    def prediction_preview(offset: int = 0, limit: int = 100,
                           variant_ids: list[str] | None = None,
                           positions: list[int] | None = None) -> dict:
        """Inspect chosen model predictions and posterior uncertainty. No measurements or recommended queries."""
        return planning.inspect(offset, limit, variant_ids, positions)

    @mcp.tool()
    def simulate_measurement(variant_id: str, hypothetical_scores: dict[str, float],
                             target_variant_ids: list[str]) -> dict:
        """Explore how agent-supplied hypothetical outcomes would change its model. No lab query, credit charge, or model mutation."""
        return planning.simulate(variant_id, hypothetical_scores, target_variant_ids)

    @mcp.tool()
    def submit_shared_predictions(kind: str = "checkpoint") -> dict:
        """Submit a complete snapshot from the shared engine; kind is checkpoint or final. No score returned."""
        return client.call("submit", predictions=planning.predictions(), kind=kind)

    return mcp


def run_mcp(public: Path, client):
    build_mcp(public, client).run(transport="stdio")
