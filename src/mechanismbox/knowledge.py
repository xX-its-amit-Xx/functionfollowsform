"""The knowledge layer: evidence-backed priors, scoped retrieval, compact rendering.

A prior earns a record here only if it would change what the agent *does*. Every
record therefore carries an imperative `action`, and a record whose evidence is all
`reasoned` cannot claim `high` confidence (the model enforces it, so the rule cannot
rot into a style note).

Three public functions and two context builders:

    load_priors()              -> every validated prior, failing loudly on a bad file
    select(context, limit=...) -> the ranked, capped subset relevant to one decision
    render(priors)             -> prompt text inside a stated budget
    brief(context)             -> render(select(context)), the one call a policy needs

`policies.py` can consume this without being edited. One line inside its acquisition
loop, next to the `engine.distribution(...)` call it already makes:

    from mechanismbox import knowledge
    priors = knowledge.brief(knowledge.context_for_purchase(
        assay_id=spec.assay_id,
        cell_support=engine.cell_support(spec.variant_id, spec.assay_id),
        credits_remaining=oracle.get_budget(run_id).remaining,
    ))

and the returned string goes into the preregistration `rationale` (or, for an LLM
policy, into the system prompt). After a reveal, `context_for_observation(...)` swaps
the purchase priors for the ones about reading a result. Nothing here imports the
harness, so the call sites above are named by their interface rather than by import:
`spec.assay_id`, `engine.cell_support(...)` and `oracle.get_budget(...).remaining` are
the acquisition loop's own locals. The harness modules were removed from the tree
while this layer was written, so the call is documented rather than exercised.

Ranking and cap
---------------
`select` scores each prior and keeps the top `limit` (default 7, hard ceiling 12).
The score is a sum of four terms, in descending weight:

    2.0 * (number of context tags the prior's scope lists)
    1.5 * (the context's decision is one the prior's scope lists)
    1.0 / 0.6 / 0.3  for confidence high / medium / low
    0.5 / 0.25 / 0.0 for transferable yes / partly / no

Tag overlap dominates because it is the only term that measures fit to *this*
situation; confidence and transferability only order priors that fit equally well.
A prior is dropped before scoring unless it matches the decision or at least one tag,
so an irrelevant prior cannot reach the agent on confidence alone. `always: true`
marks the few priors that hold at every decision; they bypass the drop filter and
nothing else. Ties break on id, so selection is deterministic.

The cap is the point of the function. Seven priors is roughly 1,000 tokens (see
RENDER_TOKEN_BUDGET); a larger set is how an agent drowns, which is the failure mode
this layer exists to prevent.
"""

from __future__ import annotations

import json
import math
import re
from enum import Enum
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from pydantic import BaseModel, ConfigDict, Field, model_validator

SCHEMA_VERSION = "1"

DEFAULT_LIMIT = 7
HARD_CAP = 12

# render() is budgeted in characters, which is exact and checkable, and reports the
# token estimate under the convention below. 4 characters per token is the usual
# English approximation; it is an estimate, not a tokenizer.
CHARS_PER_TOKEN = 4
RENDER_CHAR_BUDGET = 4000
RENDER_TOKEN_BUDGET = RENDER_CHAR_BUDGET // CHARS_PER_TOKEN  # 1000


class KnowledgeError(RuntimeError):
    """A malformed prior file, a duplicate id, or an unknown context tag."""


class EvidenceKind(str, Enum):
    MEASURED_BY_US = "measured_by_us"
    REPORTED_BY_AUTHORS = "reported_by_authors"
    REASONED = "reasoned"


class Confidence(str, Enum):
    HIGH = "high"
    MEDIUM = "medium"
    LOW = "low"


class Transfer(str, Enum):
    YES = "yes"
    PARTLY = "partly"
    NO = "no"


class Decision(str, Enum):
    """The four points in the episode loop where a prior can change behaviour."""

    CHOOSE_EXPERIMENT = "choose_experiment"
    INTERPRET_OBSERVATION = "interpret_observation"
    PREDICT_LABEL = "predict_label"
    REPORT_CONCLUSION = "report_conclusion"


CONFIDENCE_WEIGHT: dict[Confidence, float] = {
    Confidence.HIGH: 1.0,
    Confidence.MEDIUM: 0.6,
    Confidence.LOW: 0.3,
}
TRANSFER_WEIGHT: dict[Transfer, float] = {
    Transfer.YES: 0.5,
    Transfer.PARTLY: 0.25,
    Transfer.NO: 0.0,
}
TAG_WEIGHT = 2.0
DECISION_WEIGHT = 1.5


class Evidence(BaseModel):
    """One number with its provenance. `value` is what `render` prints."""

    model_config = ConfigDict(frozen=True)

    value: str | None = None
    finding: str
    provenance: str
    kind: EvidenceKind

    @model_validator(mode="after")
    def _cited_unless_reasoned(self) -> Evidence:
        if self.kind is not EvidenceKind.REASONED and not (self.value or "").strip():
            raise ValueError(f"{self.kind.value} evidence must carry its number")
        if not self.finding.strip() or not self.provenance.strip():
            raise ValueError("evidence needs both a finding and a provenance")
        return self


class Scope(BaseModel):
    """When the prior applies, so the irrelevant ones can be filtered out."""

    model_config = ConfigDict(frozen=True)

    decisions: tuple[Decision, ...]
    applies_when: str
    tags: tuple[str, ...]

    @model_validator(mode="after")
    def _non_empty(self) -> Scope:
        if not self.decisions:
            raise ValueError("scope must name at least one decision")
        if not self.tags:
            raise ValueError("scope must carry at least one tag")
        if len(set(self.tags)) != len(self.tags):
            raise ValueError("scope tags must be unique")
        if not self.applies_when.strip():
            raise ValueError("scope must say when it applies")
        return self


class Transferable(BaseModel):
    model_config = ConfigDict(frozen=True)

    verdict: Transfer
    why: str

    @model_validator(mode="after")
    def _one_line(self) -> Transferable:
        if not self.why.strip() or "\n" in self.why:
            raise ValueError("transferable.why must be one non-empty line")
        return self


class Prior(BaseModel):
    model_config = ConfigDict(frozen=True)

    id: str = Field(pattern=r"^[A-Z]{2}-[a-z0-9]+(-[a-z0-9]+)*$")
    claim: str
    action: str
    scope: Scope
    evidence: tuple[Evidence, ...]
    citation: str
    confidence: Confidence
    transferable: Transferable
    always: bool = False
    group: str = ""

    @model_validator(mode="after")
    def _writing_bar(self) -> Prior:
        if "\n" in self.claim or not self.claim.strip().endswith("."):
            raise ValueError(f"{self.id}: claim must be one sentence ending in a period")
        if len(self.claim) > 240:
            raise ValueError(f"{self.id}: claim is {len(self.claim)} chars; keep it to one sentence")
        if not self.action.strip() or "\n" in self.action:
            raise ValueError(f"{self.id}: action must be one non-empty imperative line")
        if not self.citation.strip():
            raise ValueError(f"{self.id}: citation must not be empty")
        if not self.evidence:
            raise ValueError(f"{self.id}: a prior needs evidence")
        if self.confidence is Confidence.HIGH and all(
            e.kind is EvidenceKind.REASONED for e in self.evidence
        ):
            raise ValueError(
                f"{self.id}: all-reasoned evidence cannot support high confidence"
            )
        return self

    @property
    def lead_value(self) -> str:
        """The number `render` shows, or a reasoned marker when there is none."""
        for e in self.evidence:
            if e.value:
                return e.value
        return "reasoned, no number"

    @property
    def lead_kind(self) -> EvidenceKind:
        for e in self.evidence:
            if e.value:
                return e.kind
        return self.evidence[0].kind


class PriorFile(BaseModel):
    model_config = ConfigDict(frozen=True)

    group: str
    schema_version: str
    priors: tuple[Prior, ...]

    @model_validator(mode="after")
    def _file_shape(self) -> PriorFile:
        if self.schema_version != SCHEMA_VERSION:
            raise ValueError(
                f"schema_version {self.schema_version!r}; this loader reads {SCHEMA_VERSION!r}"
            )
        if not self.priors:
            raise ValueError(f"group {self.group!r} has no priors")
        return self


# ------------------------------------------------------------------------ loading


def priors_dir() -> Path:
    """`<repo>/knowledge/priors`, resolved from this module's own location."""
    return Path(__file__).resolve().parents[2] / "knowledge" / "priors"


def load_priors(root: Path | str | None = None) -> tuple[Prior, ...]:
    """Every prior in `root`, validated. Raises `KnowledgeError` on anything wrong.

    Loudly, on purpose: a prior file that silently half-loads would hand the agent a
    thinner context than it thinks it has, and nothing downstream could notice.
    """
    directory = Path(root) if root is not None else priors_dir()
    if not directory.is_dir():
        raise KnowledgeError(f"no prior directory at {directory}")
    paths = sorted(directory.glob("*.json"))
    if not paths:
        raise KnowledgeError(f"no *.json prior files in {directory}")

    out: list[Prior] = []
    seen: dict[str, Path] = {}
    for path in paths:
        try:
            payload = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            raise KnowledgeError(f"{path.name}: unreadable prior file ({exc})") from exc
        try:
            parsed = PriorFile.model_validate(payload)
        except Exception as exc:  # pydantic ValidationError and TypeError alike
            raise KnowledgeError(f"{path.name}: invalid prior file ({exc})") from exc
        if parsed.group != path.stem:
            raise KnowledgeError(
                f"{path.name}: declares group {parsed.group!r}; name the file after the group"
            )
        for prior in parsed.priors:
            if prior.id in seen:
                raise KnowledgeError(
                    f"{path.name}: duplicate prior id {prior.id!r} (also in {seen[prior.id].name})"
                )
            seen[prior.id] = path
            out.append(prior.model_copy(update={"group": parsed.group}))
    return tuple(out)


def known_tags(priors: Sequence[Prior] | None = None) -> frozenset[str]:
    """Every tag any prior declares. A context tag outside this set is a caller bug."""
    pool = priors if priors is not None else load_priors()
    return frozenset(t for p in pool for t in p.scope.tags)


# ------------------------------------------------------------------------- context


class Context(BaseModel):
    """One decision, described in the terms the priors are scoped by."""

    model_config = ConfigDict(frozen=True)

    decision: Decision | None = None
    tags: tuple[str, ...] = ()
    note: str = ""

    @model_validator(mode="after")
    def _unique(self) -> Context:
        if len(set(self.tags)) != len(self.tags):
            raise ValueError("context tags must be unique")
        return self


def _as_context(context: Context | Mapping[str, Any]) -> Context:
    if isinstance(context, Context):
        return context
    try:
        return Context.model_validate(dict(context))
    except Exception as exc:
        raise KnowledgeError(f"invalid context: {exc}") from exc


# ------------------------------------------------------------------------- ranking


def _score(prior: Prior, context: Context) -> float:
    tags = set(prior.scope.tags) & set(context.tags)
    hits = TAG_WEIGHT * len(tags)
    if context.decision is not None and context.decision in prior.scope.decisions:
        hits += DECISION_WEIGHT
    return (
        hits
        + CONFIDENCE_WEIGHT[prior.confidence]
        + TRANSFER_WEIGHT[prior.transferable.verdict]
    )


def _relevant(prior: Prior, context: Context) -> bool:
    if prior.always:
        return True
    if set(prior.scope.tags) & set(context.tags):
        return True
    return context.decision is not None and context.decision in prior.scope.decisions


def select(
    context: Context | Mapping[str, Any],
    limit: int = DEFAULT_LIMIT,
    *,
    priors: Sequence[Prior] | None = None,
) -> list[Prior]:
    """The priors relevant to one decision, ranked, never more than `limit`.

    An empty context returns the `always` priors only: with nothing to match on,
    guessing is worse than handing back the handful that hold unconditionally.
    """
    if not 1 <= limit <= HARD_CAP:
        raise KnowledgeError(f"limit must be 1..{HARD_CAP} (got {limit})")
    ctx = _as_context(context)
    pool = list(priors) if priors is not None else list(load_priors())
    unknown = set(ctx.tags) - known_tags(pool)
    if unknown:
        raise KnowledgeError(
            f"unknown context tag(s) {sorted(unknown)}; see knowledge.known_tags()"
        )
    candidates = [p for p in pool if _relevant(p, ctx)]
    candidates.sort(key=lambda p: (-_score(p, ctx), p.id))
    return candidates[:limit]


# ----------------------------------------------------------------------- rendering

_KIND_TAG: dict[EvidenceKind, str] = {
    EvidenceKind.MEASURED_BY_US: "ours",
    EvidenceKind.REPORTED_BY_AUTHORS: "authors",
    EvidenceKind.REASONED: "reasoned",
}


def _line(prior: Prior) -> str:
    return (
        f"- {prior.id} [{prior.confidence.value}] {prior.claim}\n"
        f"  DO: {prior.action}\n"
        f"  EV: {prior.lead_value} ({_KIND_TAG[prior.lead_kind]})"
    )


def render(priors: Iterable[Prior]) -> str:
    """Compact prompt text: every claim with its action, its number and its source.

    Budget: RENDER_CHAR_BUDGET characters, about RENDER_TOKEN_BUDGET tokens at
    CHARS_PER_TOKEN. The budget is enforced here rather than trusted, by dropping
    priors from the tail (the lowest-ranked, since `select` returns them ranked) and
    saying so, so no caller can blow its context by passing a long list.
    """
    items = list(priors)
    if not items:
        return "PRIORS: none in scope."
    header = "PRIORS (evidence-backed; DO lines are instructions, EV is the number and its source)"
    kept: list[str] = []
    dropped = 0
    size = len(header)
    for prior in items:
        line = _line(prior)
        if size + len(line) + 1 > RENDER_CHAR_BUDGET - 80:
            dropped = len(items) - len(kept)
            break
        kept.append(line)
        size += len(line) + 1
    body = "\n".join([header, *kept])
    if dropped:
        body += f"\n- ({dropped} lower-ranked prior(s) omitted to stay inside the context budget)"
    return body


def token_estimate(text: str) -> int:
    """Characters / CHARS_PER_TOKEN, rounded up. An estimate, not a tokenizer."""
    return math.ceil(len(text) / CHARS_PER_TOKEN)


def brief(
    context: Context | Mapping[str, Any],
    limit: int = DEFAULT_LIMIT,
    *,
    priors: Sequence[Prior] | None = None,
) -> str:
    """`render(select(context))`. The entry point a policy calls in one line."""
    return render(select(context, limit, priors=priors))


# ------------------------------------------------------- contexts from harness types

_UNTREATED = {"dropout", "untreated", "none", "nodrug"}

# Arm ids arrive in two shapes in practice: `<editor>_<cell_line>_<condition>`
# (`BE3_HT29_Cisplatin`) and `<cell_line>_<editor>` (`A375_BE3`, the Hanna screens' own
# form). Reading position 0 as the editor returned no tags at all for the second shape,
# so no arm-scoped prior could fire on it and the call site translated the id instead.
# Finding the editor by what it looks like rather than by where it sits reads both, which
# is where the fix belongs: a caller should not have to rewrite its own identifiers to be
# understood. A base editor is named for its class and generation (BE3, BE4, ABE8e, CBE),
# a nuclease for its enzyme (SpCas9, wtCas9, dCas9, Cas12a). The length bound is what
# keeps a drug or cell line that merely begins with "be" from being read as an editor.
_EDITOR_PATTERN = re.compile(r"^(?:[a-z]{0,2}be\d*[a-z]?|[a-z]*cas\d+[a-z]*)$")


def _arm_tags(assay_id: str) -> list[str]:
    """Tags implied by an arm id, in either of the two shapes above.

    A drug arm always names its drug, so an id carrying no condition token is the
    untreated arm rather than an arm of unknown condition. That is what makes `A375_BE3`,
    which has no condition field at all, resolve to `untreated_arm`, exactly as the
    translated `be3_a375_untreated` used to.
    """
    parts = [part.lower() for part in assay_id.split("_") if part]
    index = next(
        (i for i, part in enumerate(parts) if _EDITOR_PATTERN.match(part)), None
    )
    if index is None:
        return []
    editor = parts[index]
    rest = parts[:index] + parts[index + 1 :]
    condition = "_".join(rest[1:])  # rest[0] is the cell line in both shapes
    return [
        "knockout_arm" if "cas" in editor else "base_editor_arm",
        "untreated_arm" if not condition or condition in _UNTREATED else "drug_arm",
    ]


_CONSEQUENCE_TAGS: dict[str, tuple[str, ...]] = {
    "splice_acceptor_variant": ("splice", "truncating"),
    "splice_donor_variant": ("splice", "truncating"),
    "stop_gained": ("truncating",),
    "missense_variant": ("missense",),
    "synonymous_variant": ("synonymous",),
}

# `cell_support` as documented is a count of observations of one variant, and a variant
# is measured in at most one arm per screen, so six on this panel. The threshold was 10,
# which the documented call could never reach: `saturation` could only ever fire for a
# caller passing some other quantity. Six is the ceiling and it is also the right reading
# of the word, because every arm of a variant observed means there is nothing left to buy
# for it. A panel with more arms raises both numbers together.
SATURATED_SUPPORT = 6
LOW_CREDITS = 3


def context_for_purchase(
    *,
    assay_id: str,
    consequence: str | None = None,
    clinical_significance: str | None = None,
    cell_support: int | None = None,
    credits_remaining: int | None = None,
    arms_available: int | None = None,
    note: str = "",
) -> Context:
    """The context for "is this pair worth a credit?".

    `arms_available` is how many arms the menu offers for this variant. More than one
    makes the purchase a choice *between arms*, which is the situation the cross-arm
    priors are scoped to and which no field of this context used to be able to describe.
    """
    tags = ["budget_spend", *_arm_tags(assay_id)]
    tags += list(_CONSEQUENCE_TAGS.get((consequence or "").lower(), ()))
    if clinical_significance:
        tags.append("clinvar_label")
    if consequence is None or clinical_significance is None:
        # An absent annotation is itself a fact about the decision, not a blank.
        tags.append("missing_data")
    if cell_support is not None:
        if cell_support >= SATURATED_SUPPORT:
            tags.append("saturation")
        elif cell_support == 0:
            # Nothing but controls to anchor on, so the controls are the decision.
            tags += ["controls", "threshold"]
    if credits_remaining is not None and credits_remaining <= LOW_CREDITS:
        tags.append("low_budget")
    if arms_available is not None and arms_available > 1:
        tags.append("cross_arm")
    return Context(
        decision=Decision.CHOOSE_EXPERIMENT, tags=tuple(dict.fromkeys(tags)), note=note
    )


def context_for_observation(
    *,
    assay_id: str,
    fate: str,
    z: float | None = None,
    consequence: str | None = None,
    note: str = "",
) -> Context:
    """The context for "what does this revealed result mean?"."""
    fate_value = getattr(fate, "value", fate)
    tags = list(_arm_tags(assay_id))
    tags += {
        "died": ["depletion"],
        "grew_better": ["enrichment"],
        "unchanged": ["null_result"],
    }.get(str(fate_value), [])
    if z is not None:
        tags.append("strong_effect" if abs(z) >= 4 else "intermediate_effect")
    tags += list(_CONSEQUENCE_TAGS.get((consequence or "").lower(), ()))
    return Context(
        decision=Decision.INTERPRET_OBSERVATION,
        tags=tuple(dict.fromkeys(tags)),
        note=note,
    )
