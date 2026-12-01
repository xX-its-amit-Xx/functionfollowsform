"""Self-contained public notebook and lifecycle contracts for VariantBox."""
from __future__ import annotations
from enum import Enum
from typing import Literal, Optional
from pydantic import BaseModel, ConfigDict, Field

class RunState(str, Enum):
    INITIALIZED = "INITIALIZED"
    INITIAL_PREDICTIONS = "INITIAL_PREDICTIONS"
    PRE_REGISTERED = "PRE_REGISTERED"
    OBSERVED = "OBSERVED"
    UPDATED = "UPDATED"
    SUBMITTED = "SUBMITTED"
    SCORED = "SCORED"


class HypothesisClaim(BaseModel):
    hypothesis_id: str
    statement: str
    confidence: Optional[float] = None


class PredictedOutcome(BaseModel):
    hypothesis_id: str
    assay_id: str
    expectation: str
    predicted_score: Optional[float] = None


class NotebookEntry(BaseModel):
    """Append-only lab notebook entry. The server assigns entry_id and timestamp."""

    phase: Literal["initial", "pre", "post", "final"]
    hypotheses: list[HypothesisClaim] = Field(default_factory=list)
    evidence_ids: list[str] = Field(default_factory=list)
    alternatives: list[str] = Field(default_factory=list)
    planned_experiment: Optional[dict] = None
    predicted_outcomes: list[PredictedOutcome] = Field(default_factory=list)
    rationale: str = ""
    result_event_id: Optional[str] = None
    observed_summary: Optional[str] = None
    revision: str = ""
    next_action: str = ""
    author: str = "agent"


class VariantPlan(BaseModel):
    model_config = ConfigDict(extra="forbid")
    variant_id: str = Field(description="One unpurchased, available substitution from list_variants")


class LandscapeNote(NotebookEntry):
    model_config = ConfigDict(extra="forbid")
    planned_experiment: VariantPlan | None = None
