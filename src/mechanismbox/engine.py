"""The prediction engine: public view, per-episode anchor fit, one judgement per variant.

What the metric actually rewards
--------------------------------
`macro_assay_spearman` is the mean over arms of a per-assay Spearman. Inside one arm the
prediction is `base[arm] + scale[arm] * standardised(variant)` with `scale > 0`, which is
monotone in `standardised(variant)`. So the primary metric is a function of the
**per-variant standardised ranking** alone, and the per-arm location and spread move MAE
and the probability but cannot move the headline number. Everything here is therefore
aimed at ranking variants, and the per-arm terms exist only to put the answer back on
the arm's own scale.

Channels
--------
Four, each a column of one regression rather than a hand-weighted term:

    neighbourhood  distance-weighted mean standardised z within the gene, the strongest
                   single signal measured (+0.178 alone on block-held-out folds)
    class          shrunk mean standardised z of variants sharing the wild-type residue
                   (+0.130 alone)
    chemistry      six reference quantities for the substitution itself, from
                   `chemistry.py`. This is the axis the previous engine lacked: it scored
                   leucine-to-proline and leucine-to-isoleucine almost identically.
    protein        four quantities from `knowledge/protein/<gene>.json`, from
                   `protein.py`, zero-valued and flagged when no file covers the gene.

Where the coefficients come from, and why it is not the previous round's mistake
-------------------------------------------------------------------------------
The previous engine blended class and neighbourhood 0.6/0.4, with both constants chosen
on folds over the whole slice. That makes the absolute level optimistic, because the
constants saw the data they were later scored on.

Nothing here is fitted across the split. `AnchorFit` solves one ridge regression per
episode on that episode's **public anchors only**, under leave-one-block-out:

    when a feature is computed for an anchor variant, every observation in that
    variant's own 25-residue block is excluded.

That rule is the whole point. `splits.py` assigns whole residue blocks to anchor, query
or sealed, so a sealed variant never has an observation inside its own block, while an
anchor variant has its immediate neighbours sitting right beside it. Fitting on anchors
without leave-one-block-out would learn how good the neighbourhood term is *for an
anchor*, which is a regime the sealed targets are never in, and would overweight it.
Leave-one-block-out reproduces the sealed regime exactly, using only the public residue
position to do it.

So the numbers divide cleanly: every quantity that multiplies nothing is reference data
with a citation (`chemistry.py`), every quantity that multiplies something is fitted
inside one episode on public anchors, and the only constants chosen by looking at
episode scores are the structural ones below, chosen on seeds 101-120 and never on the
reported seeds.

Sealed values cannot reach any of it, by construction rather than by care:

    * the engine's only data argument is a `PublicView`;
    * `PublicView` holds sealed pairs as *identities* and `reveal()` raises on one;
    * `PublicView.observations()` re-checks the sealed set on every fit, so a leak
      introduced later fails on the next fit instead of passing quietly;
    * `AnchorFit` is handed `observations()` and nothing else, so the fit cannot see a
      sealed value even if one were somehow stored.

The seam an LLM replaces
------------------------
`judge_variant(VariantContext) -> Prediction` is the one place a prediction is formed for
one variant. It takes structured context (the substitution's reference chemistry, the
residue's protein annotation, the two evidence channels, the arm's scale) and returns
`(predicted_score, disruption_probability)`. Swapping it for an LLM call touches no loop,
no policy and no artifact writer. The linear judge is the default implementation of that
seam, not a thing the seam is built around: the fallback blend is expressed as a weight
vector so that even a degenerate fit flows through the same single function.
"""

from __future__ import annotations

import math
import statistics as st
from dataclasses import dataclass, field
from typing import Mapping, Sequence

from mechanismbox import chemistry, protein
from mechanismbox.dataset import ARMS, Pair, Variant
from mechanismbox.splits import BLOCK_SIZE

NEIGHBOUR_WINDOW = 400.0
CLASS_PSEUDOCOUNT = 4.0
NEIGHBOUR_PSEUDOCOUNT = 2.0
HIT_THRESHOLD = -2.0

# Structural constants. Chosen on development seeds 101-120 and on no other seed.
RIDGE = 0.5  # shrinkage on standardised columns, relative to the row weight total
MIN_FIT_ROWS = 24  # below this the ridge fit is not trusted and FALLBACK_WEIGHTS is used

# The previous engine's fixed blend, kept as a weight vector so a degenerate fit still
# flows through `judge_variant` rather than through a second prediction path.
FALLBACK_WEIGHTS: Mapping[str, float] = {"class": 0.6, "neighbourhood": 0.4}

CHANNEL_FEATURES: Mapping[str, tuple[str, ...]] = {
    "neighbourhood": ("neighbourhood",),
    "class": ("class",),
    "chemistry": chemistry.FEATURE_NAMES,
    "protein": protein.FEATURE_NAMES,
}
CHANNELS = tuple(CHANNEL_FEATURES)
ALL_CHANNELS = frozenset(CHANNELS)
INTERCEPT = "_intercept"


class SealedLeak(AssertionError):
    """Raised the moment a sealed pair's value would enter the agent's view."""


@dataclass
class PublicView:
    """Everything the agent may see. A value for a sealed pair cannot be stored here."""

    anchors: dict[Pair, float]
    menu: frozenset[Pair]
    sealed_targets: frozenset[Pair]
    variants: dict[str, Variant]
    revealed: dict[Pair, tuple[float, float]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.sealed_targets.isdisjoint(self.anchors):
            raise SealedLeak("anchors contain a sealed pair")
        if not self.sealed_targets.isdisjoint(self.menu):
            raise SealedLeak("the query menu contains a sealed pair")

    def reveal(self, pair: Pair, z: float, weight: float = 1.0) -> None:
        if pair in self.sealed_targets:
            raise SealedLeak(f"refusing to record a sealed value for {pair}")
        if pair not in self.menu:
            raise SealedLeak(f"{pair} is not on the query menu")
        self.revealed[pair] = (z, weight)

    def observations(self) -> dict[Pair, tuple[float, float]]:
        """Anchors plus reveals, re-checked against the sealed set on every call."""
        observed = {pair: (z, 1.0) for pair, z in self.anchors.items()}
        observed.update(self.revealed)
        leaked = self.sealed_targets & set(observed)
        if leaked:
            raise SealedLeak(f"{len(leaked)} sealed pairs reached the engine")
        return observed


@dataclass(frozen=True)
class EngineConfig:
    """Which channels are live, how hard the fit is shrunk, and the protein files.

    `channels` is the ablation switch: a channel that is off contributes zeroed features
    and is dropped from the regression, so `neighbourhood` alone reproduces a pure
    positional engine and the additions can be priced one at a time.
    """

    channels: frozenset[str] = ALL_CHANNELS
    ridge: float = RIDGE
    knowledge: protein.ProteinKnowledge = field(
        default_factory=lambda: protein.ProteinKnowledge(records={})
    )
    # Set to skip the per-episode fit and use a given weight vector instead. Its one use
    # is `FALLBACK_WEIGHTS`, which reproduces the previous round's fixed 0.6/0.4 blend,
    # so the "before" row of every table is a configuration a reviewer can rerun rather
    # than a number quoted from a README.
    fixed_weights: Mapping[str, float] | None = None

    def __post_init__(self) -> None:
        unknown = self.channels - ALL_CHANNELS
        if unknown:
            raise ValueError(f"unknown channel(s) {sorted(unknown)}; have {CHANNELS}")
        if not self.channels:
            raise ValueError("at least one channel must be live")

    @property
    def features(self) -> tuple[str, ...]:
        return tuple(
            name
            for channel in CHANNELS
            if channel in self.channels
            for name in CHANNEL_FEATURES[channel]
        )


def default_config(
    channels: frozenset[str] | None = None,
    ridge: float = RIDGE,
    protein_root: str | None = None,
    fixed_weights: Mapping[str, float] | None = None,
) -> EngineConfig:
    """The shipped configuration: every channel live, protein files read if present."""
    return EngineConfig(
        channels=ALL_CHANNELS if channels is None else channels,
        ridge=ridge,
        knowledge=protein.load(protein_root),
        fixed_weights=fixed_weights,
    )


# ------------------------------------------------------------------ the LLM seam


@dataclass(frozen=True)
class VariantContext:
    """Structured context for one (variant, arm) prediction point. All of it public.

    This is the argument an LLM judge would be handed. It carries the biology in
    readable form (`substitution`, `residue`) and the same facts in numeric form
    (`features`), so a replacement judge can use either and neither has to be rebuilt.
    """

    variant_id: str
    gene: str
    position: int
    ref: str
    alt: str
    assay_id: str
    substitution: chemistry.Substitution
    residue: protein.ResidueContext
    neighbourhood: float
    neighbourhood_density: float
    class_mean: float
    prior: float
    features: Mapping[str, float]
    weights: Mapping[str, float]
    arm_base: float
    arm_scale: float
    residual_sd: float


@dataclass(frozen=True)
class Prediction:
    predicted_score: float
    disruption_probability: float


def judge_variant(context: VariantContext) -> Prediction:
    """The single point where one variant's prediction is formed. Swap this for an LLM.

    The standardised estimate is the fitted intercept plus the weighted features. The
    score is that estimate on the arm's own scale, and the probability is
    `P(z <= -2)`, which is what `disrupted` means in this dataset, taken as a logistic
    in the gap between the predicted score and that threshold. The probability is
    monotone in the negated score, so it cannot reorder anything the score ordered and
    AUPRC does not depend on the temperature.
    """
    standardised = context.weights.get(INTERCEPT, 0.0) + sum(
        weight * context.features.get(name, 0.0)
        for name, weight in context.weights.items()
        if name != INTERCEPT
    )
    score = context.arm_base + context.arm_scale * standardised
    gap = (score - HIT_THRESHOLD) / max(0.25, context.residual_sd)
    probability = 1.0 / (1.0 + math.exp(max(-30.0, min(30.0, gap))))
    return Prediction(predicted_score=score, disruption_probability=probability)


# ----------------------------------------------------------- the per-episode fit


@dataclass(frozen=True)
class AnchorFit:
    """One ridge solution over the episode's public anchors, plus how it was obtained."""

    weights: Mapping[str, float]
    rows: int
    features: tuple[str, ...]
    ridge: float
    residual_sd: float
    fallback: str = ""

    def report(self) -> dict[str, object]:
        return {
            "rows": self.rows,
            "ridge": self.ridge,
            "fallback": self.fallback,
            "residual_sd": round(self.residual_sd, 4),
            "weights": {name: round(value, 5) for name, value in sorted(self.weights.items())},
        }


def _solve(matrix: list[list[float]], vector: list[float]) -> list[float] | None:
    """Gaussian elimination with partial pivoting. None when the system is singular."""
    size = len(vector)
    augmented = [row[:] + [vector[index]] for index, row in enumerate(matrix)]
    for column in range(size):
        pivot = max(range(column, size), key=lambda r: abs(augmented[r][column]))
        if abs(augmented[pivot][column]) < 1e-12:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        for row in range(column + 1, size):
            factor = augmented[row][column] / scale
            if factor:
                for col in range(column, size + 1):
                    augmented[row][col] -= factor * augmented[column][col]
    out = [0.0] * size
    for row in reversed(range(size)):
        total = augmented[row][size] - sum(
            augmented[row][col] * out[col] for col in range(row + 1, size)
        )
        out[row] = total / augmented[row][row]
    return out


def fit_ridge(
    rows: Sequence[Mapping[str, float]],
    targets: Sequence[float],
    weights: Sequence[float],
    features: Sequence[str],
    ridge: float,
) -> dict[str, float] | None:
    """Weighted ridge on standardised columns, returned on the original feature scale.

    Standardising before penalising is what makes one `ridge` number mean the same thing
    to a 0/1 flag and to a volume difference in cubic angstroms. The penalty is scaled by
    the total row weight, so `ridge` reads as a relative shrinkage: at 1.0 a column with
    average leverage keeps about half its unpenalised coefficient, independent of how
    many anchors the episode happens to have.

    A column with no spread across the anchors carries no information and is dropped
    rather than inverted. Returns None when nothing is left to fit.
    """
    total = sum(weights)
    if total <= 0 or len(rows) < 2:
        return None
    mean = {
        name: sum(w * row.get(name, 0.0) for w, row in zip(weights, rows)) / total
        for name in features
    }
    sd = {
        name: math.sqrt(
            max(
                0.0,
                sum(w * (row.get(name, 0.0) - mean[name]) ** 2 for w, row in zip(weights, rows))
                / total,
            )
        )
        for name in features
    }
    keep = [name for name in features if sd[name] > 1e-9]
    if not keep:
        return None
    target_mean = sum(w * t for w, t in zip(weights, targets)) / total
    design = [
        [(row.get(name, 0.0) - mean[name]) / sd[name] for name in keep] for row in rows
    ]
    size = len(keep)
    normal = [[0.0] * size for _ in range(size)]
    moment = [0.0] * size
    for weight, row, target in zip(weights, design, targets):
        centred = target - target_mean
        for left in range(size):
            moment[left] += weight * row[left] * centred
            for right in range(left, size):
                normal[left][right] += weight * row[left] * row[right]
    for left in range(size):
        for right in range(left):
            normal[left][right] = normal[right][left]
        normal[left][left] += ridge * total
    beta = _solve(normal, moment)
    if beta is None:
        return None
    out = {name: beta[index] / sd[name] for index, name in enumerate(keep)}
    out[INTERCEPT] = target_mean - sum(
        beta[index] * mean[name] / sd[name] for index, name in enumerate(keep)
    )
    return out


class Engine:
    """The shared prediction engine. Refit after every reveal; it is cheap."""

    def __init__(self, view: PublicView, config: EngineConfig | None = None) -> None:
        self.view = view
        self.config = config if config is not None else EngineConfig()
        self.fit()

    # ------------------------------------------------------------------ fitting

    def fit(self) -> None:
        observed = self.view.observations()
        self.base: dict[str, float] = {}
        self.scale: dict[str, float] = {}
        for arm in ARMS:
            values = [z for (_, a), (z, _) in observed.items() if a == arm]
            self.base[arm] = st.mean(values) if values else 0.0
            spread = st.pstdev(values) if len(values) > 1 else 1.0
            self.scale[arm] = spread if spread > 0 else 1.0
        self.std = {
            pair: ((z - self.base[pair[1]]) / self.scale[pair[1]], weight)
            for pair, (z, weight) in observed.items()
        }
        total_weight = sum(weight for _, weight in self.std.values())
        self.prior = (
            sum(value * weight for value, weight in self.std.values()) / total_weight
            if total_weight
            else 0.0
        )
        self._index()
        self.anchor_fit = self._fit_anchors()
        self.weights = self.anchor_fit.weights
        self.residual_sd = self.anchor_fit.residual_sd

    def _index(self) -> None:
        """Per-gene observation points and per-(residue, block) class sums.

        The block sums exist so leave-one-block-out is a subtraction rather than a
        rescan: `class` is needed once per anchor variant on every refit.
        """
        self._points: dict[str, list[tuple[int, int, float, float]]] = {}
        self.by_ref: dict[str, list[Pair]] = {}
        self.class_weight: dict[str, float] = {}
        self._class_sum: dict[str, float] = {}
        self._block_weight: dict[tuple[str, int], float] = {}
        self._block_sum: dict[tuple[str, int], float] = {}
        self._observed_variants: dict[str, list[Pair]] = {}
        for pair, (value, weight) in self.std.items():
            variant = self.view.variants[pair[0]]
            block = variant.position // BLOCK_SIZE
            self._points.setdefault(variant.gene, []).append(
                (variant.position, block, value, weight)
            )
            self.by_ref.setdefault(variant.ref, []).append(pair)
            self.class_weight[variant.ref] = self.class_weight.get(variant.ref, 0.0) + weight
            self._class_sum[variant.ref] = (
                self._class_sum.get(variant.ref, 0.0) + value * weight
            )
            key = (variant.ref, block)
            self._block_weight[key] = self._block_weight.get(key, 0.0) + weight
            self._block_sum[key] = self._block_sum.get(key, 0.0) + value * weight
            self._observed_variants.setdefault(pair[0], []).append(pair)
        self.class_mean = {
            ref: (self._class_sum[ref] + CLASS_PSEUDOCOUNT * self.prior)
            / (self.class_weight[ref] + CLASS_PSEUDOCOUNT)
            for ref in self.by_ref
        }

    def _fit_anchors(self) -> AnchorFit:
        """One row per observed variant, every feature computed leave-one-block-out."""
        features = self.config.features
        if self.config.fixed_weights is not None:
            return AnchorFit(
                weights=dict(self.config.fixed_weights),
                rows=0,
                features=features,
                ridge=self.config.ridge,
                residual_sd=1.0,
                fallback="fixed weights supplied; no fit was run",
            )
        rows: list[Mapping[str, float]] = []
        targets: list[float] = []
        weights: list[float] = []
        for variant_id, pairs in self._observed_variants.items():
            weight = sum(self.std[pair][1] for pair in pairs)
            if weight <= 0:
                continue
            target = sum(self.std[pair][0] * self.std[pair][1] for pair in pairs) / weight
            variant = self.view.variants[variant_id]
            rows.append(self._features(variant, exclude_block=variant.position // BLOCK_SIZE))
            targets.append(target)
            weights.append(weight)
        if len(rows) < MIN_FIT_ROWS:
            return AnchorFit(
                weights=dict(FALLBACK_WEIGHTS),
                rows=len(rows),
                features=features,
                ridge=self.config.ridge,
                residual_sd=1.0,
                fallback=f"only {len(rows)} anchor variants, need {MIN_FIT_ROWS}",
            )
        solved = fit_ridge(rows, targets, weights, features, self.config.ridge)
        if solved is None:
            return AnchorFit(
                weights=dict(FALLBACK_WEIGHTS),
                rows=len(rows),
                features=features,
                ridge=self.config.ridge,
                residual_sd=1.0,
                fallback="the ridge system had no usable column",
            )
        return AnchorFit(
            weights=solved,
            rows=len(rows),
            features=features,
            ridge=self.config.ridge,
            residual_sd=self._residual_sd(rows, targets, weights, solved),
            fallback="",
        )

    def _residual_sd(
        self,
        rows: Sequence[Mapping[str, float]],
        targets: Sequence[float],
        weights: Sequence[float],
        solved: Mapping[str, float],
    ) -> float:
        """Spread of the leave-one-block-out residuals, in z units.

        It is the probability's temperature and nothing else. Taking it from the
        held-out fit residuals rather than from in-sample ones keeps it from being
        optimistically small, and costs nothing because the rows already exist.
        """
        typical = st.mean([self.scale[arm] for arm in ARMS])
        residuals = []
        for row, target, weight in zip(rows, targets, weights):
            if weight <= 0:
                continue
            fitted = solved.get(INTERCEPT, 0.0) + sum(
                value * row.get(name, 0.0)
                for name, value in solved.items()
                if name != INTERCEPT
            )
            residuals.append((target - fitted) * typical)
        return st.pstdev(residuals) if len(residuals) > 1 else 1.0

    # ----------------------------------------------------------------- channels

    def neighbourhood(
        self, variant_id: str, exclude_block: int | None = None
    ) -> tuple[float, float]:
        """(estimate, evidence density). The density is the saturation number."""
        variant = self.view.variants[variant_id]
        total = 0.0
        density = 0.0
        for position, block, value, weight in self._points.get(variant.gene, ()):
            if block == exclude_block:
                continue
            distance = abs(position - variant.position)
            if distance > NEIGHBOUR_WINDOW:
                continue
            share = weight / (1.0 + distance / NEIGHBOUR_WINDOW)
            total += share * value
            density += share
        estimate = (total + NEIGHBOUR_PSEUDOCOUNT * self.prior) / (
            density + NEIGHBOUR_PSEUDOCOUNT
        )
        return estimate, density

    def class_term(self, variant_id: str, exclude_block: int | None = None) -> float:
        ref = self.view.variants[variant_id].ref
        weight = self.class_weight.get(ref, 0.0)
        total = self._class_sum.get(ref, 0.0)
        if exclude_block is not None:
            weight -= self._block_weight.get((ref, exclude_block), 0.0)
            total -= self._block_sum.get((ref, exclude_block), 0.0)
        return (total + CLASS_PSEUDOCOUNT * self.prior) / (
            max(0.0, weight) + CLASS_PSEUDOCOUNT
        )

    def residue_context(self, variant: Variant) -> protein.ResidueContext:
        if "protein" not in self.config.channels:
            return protein.UNKNOWN_RESIDUE
        return self.config.knowledge.residue(variant.gene, variant.position)

    def _features(
        self, variant: Variant, exclude_block: int | None = None
    ) -> dict[str, float]:
        """The feature row for one variant. Channels that are off contribute zeros."""
        live = self.config.channels
        out: dict[str, float] = {}
        if "neighbourhood" in live:
            out["neighbourhood"] = self.neighbourhood(variant.variant_id, exclude_block)[0]
        if "class" in live:
            out["class"] = self.class_term(variant.variant_id, exclude_block)
        out.update(
            chemistry.substitution(variant.ref, variant.alt).features()
            if "chemistry" in live
            else chemistry.zero_features()
        )
        out.update(
            self.config.knowledge.residue(variant.gene, variant.position).features()
            if "protein" in live
            else protein.zero_features()
        )
        return out

    # -------------------------------------------------------------- predictions

    def context(self, variant_id: str, assay_id: str) -> VariantContext:
        """Assemble the structured context `judge_variant` is handed."""
        variant = self.view.variants[variant_id]
        neighbour, density = self.neighbourhood(variant_id)
        return VariantContext(
            variant_id=variant_id,
            gene=variant.gene,
            position=variant.position,
            ref=variant.ref,
            alt=variant.alt,
            assay_id=assay_id,
            substitution=chemistry.substitution(variant.ref, variant.alt),
            residue=self.residue_context(variant),
            neighbourhood=neighbour,
            neighbourhood_density=density,
            class_mean=self.class_term(variant_id),
            prior=self.prior,
            features=self._features(variant),
            weights=self.weights,
            arm_base=self.base[assay_id],
            arm_scale=self.scale[assay_id],
            residual_sd=self.residual_sd,
        )

    def judge(self, variant_id: str, assay_id: str) -> Prediction:
        return judge_variant(self.context(variant_id, assay_id))

    def predict(self, variant_id: str, assay_id: str) -> float:
        return self.judge(variant_id, assay_id).predicted_score

    def disruption_probability(self, variant_id: str, assay_id: str) -> float:
        return round(self.judge(variant_id, assay_id).disruption_probability, 6)

    def standardised(self, variant_id: str) -> float:
        """The per-variant estimate every per-assay Spearman is a function of.

        Reported for diagnostics. It is recovered from `judge_variant` rather than
        recomputed, so there is still exactly one expression of the prediction and a
        replacement judge cannot leave this disagreeing with the artifacts.
        """
        arm = ARMS[0]
        return (
            self.judge(variant_id, arm).predicted_score - self.base[arm]
        ) / self.scale[arm]

    # --------------------------------------------------------------- diagnostics

    def cell_support(self, variant_id: str, assay_id: str) -> int:
        """Observations of this variant, 0..6: the literal reading of knowledge.py's call.

        Six arms is the ceiling, which is why `knowledge.SATURATED_SUPPORT` is 6: every
        arm of a variant observed means there is nothing further to buy for it.
        """
        return len(self._observed_variants.get(variant_id, ()))

    def region_support(self, variant_id: str) -> int:
        """Free evidence already covering this cell, in whole observation-units.

        A different quantity from `cell_support`, and the one a purchase decision about a
        *sealed* variant needs: a sealed variant has no observation of its own in any
        arm, so `cell_support` is 0 for every candidate and cannot separate them, while
        the regional density runs 52-62 on this slice and does.
        """
        return round(self.neighbourhood(variant_id)[1])

    def arm_reliability(self) -> dict[str, float]:
        """Per-arm mean cross-arm Spearman, measured on what the engine has seen."""
        by_variant: dict[str, dict[str, float]] = {}
        for (variant_id, arm), (value, _) in self.std.items():
            by_variant.setdefault(variant_id, {})[arm] = value
        out: dict[str, float] = {}
        for arm in ARMS:
            scores = []
            for other in ARMS:
                if other == arm:
                    continue
                shared = [v for v in by_variant.values() if arm in v and other in v]
                if len(shared) > 2:
                    rho = spearman([v[arm] for v in shared], [v[other] for v in shared])
                    if rho is not None:
                        scores.append(rho)
            out[arm] = st.mean(scores) if scores else 0.0
        return out


# --------------------------------------------------------------------- rank helpers


def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: values[index])
    out = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        average = (start + 1 + end) / 2.0
        for index in range(start, end):
            out[order[index]] = average
        start = end
    return out


def spearman(left: list[float], right: list[float]) -> float | None:
    if len(set(left)) < 2 or len(set(right)) < 2:
        return None
    left, right = ranks(left), ranks(right)
    mean_left = sum(left) / len(left)
    mean_right = sum(right) / len(right)
    numerator = sum((a - mean_left) * (b - mean_right) for a, b in zip(left, right))
    scale_left = math.sqrt(sum((a - mean_left) ** 2 for a in left))
    scale_right = math.sqrt(sum((b - mean_right) ** 2 for b in right))
    if not scale_left or not scale_right:
        return None
    return numerator / (scale_left * scale_right)
