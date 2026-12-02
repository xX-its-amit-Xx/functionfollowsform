"""The prediction engine: public view, one weight vector, one judgement per variant.

What the metric actually rewards
--------------------------------
`macro_assay_spearman` is the mean over arms of a per-assay Spearman. Inside one arm the
prediction is `base[arm] + scale[arm] * standardised(variant)` with `scale > 0`, which is
monotone in `standardised(variant)`. So the primary metric is a function of the
**per-variant standardised ranking** alone, and the per-arm location and spread move MAE
and the probability but cannot move the headline number. Everything here is aimed at
ranking variants; the per-arm terms exist to put the answer back on the arm's own scale,
and the weight vector's overall scale is free for the same reason.

Four channels
-------------
    neighbourhood  distance-weighted mean standardised z within the gene
    class          shrunk mean standardised z of variants sharing the wild-type residue
    chemistry      reference quantities for the substitution itself, from `chemistry.py`.
                   This is the axis the previous engine lacked: it scored
                   leucine-to-proline and leucine-to-isoleucine almost identically,
                   because `alt` reached no term at all.
    protein        the residue's own annotation from `knowledge/protein/<gene>.json`, via
                   `protein.py`, constant and flagged for a gene with no file.

Where the numbers come from
---------------------------
The features are estimated inside each episode from that episode's public data. The
weights that combine them are fixed constants, chosen on development seeds 101-120 and
on no other seed.

The weights are fixed because fitting them was built, measured and thrown away. The
measurement, on the development seeds: for each feature, the correlation an episode could
estimate from its own public anchors under leave-one-block-out, against that feature's
actual Spearman on sealed truth.

    feature         anchor r          sealed rho    sign agreed
    neighbourhood   +0.069 +- 0.168     +0.1164       10 of 20
    class           -0.028 +- 0.128     +0.0734       14 of 20
    glycine_out     +0.098 +- 0.065     +0.1166       17 of 20
    blosum          +0.077 +- 0.071     +0.0776       15 of 20
    volume          +0.075 +- 0.062     +0.0599       12 of 20
    charge          +0.008 +- 0.084     -0.0515       12 of 20
    hydropathy      +0.035 +- 0.077     +0.0074        6 of 20

Ninety-nine anchor variants cannot pin down a weight whose true correlation is near 0.1.
For the two evidence channels an episode's own anchors cannot even get the sign right,
and a flipped sign on the dominant channel inverts the entire ranking. Three fitted
designs were scored against the previous round's fixed blend at +0.1337:

    one joint ridge over all four channels                        +0.016
    fixed evidence weights, joint ridge sub-model on the residual +0.130
    fixed evidence weights, marginal shrunk slopes per feature    +0.131 falling to
                                                                  +0.110 as its weight
                                                                  rose

The joint ridge lost by a factor of eight. The staged versions lost less because they
were allowed to do less. All three lost, at every shrinkage tried, so the engine does not
fit its weights: variance beat bias by more than the adaptation was worth.

The same sweep run with fixed weights found a broad plateau that beats the previous
engine, consistent across both halves of the development seeds, and that plateau is what
`CHANNEL_WEIGHTS` holds. The honest cost of choosing it that way is that four numbers saw
twenty seeds, and the check on that is the held-out report over seeds 1-40.

The inverted substitution and context signs
-------------------------------------------
Two of the four channels carry the opposite sign to the one structural biology predicts,
and this is the round's least comfortable result, so it is stated in full rather than
buried in a weight.

On this slice a more dissimilar substitution, the loss of a glycine, and a residue the
protein files rate as intolerant or individually critical all predict a **higher** z,
which is **less** dropout. Giving those weights their structural sign costs 0.062 macro
Spearman on 17 of 20 development seeds; the measured sign earns +0.017 over having no
protein channel at all.

What was ruled out:

    not a feature-orientation slip  the same direction appears in each episode's own
                                    public anchor values, the `anchor r` column above,
                                    and not only against sealed truth
    not a wrong direction convention  the authors' own `hit` calls sit at the low end of
                                    z, mean -3.02 against -0.50, so `lower_is_disrupted`
                                    is right and low z really is the disrupted end
    not a gene contrast             BRCA1 anchors average z = -1.21 and BRCA2 anchors
                                    -2.10, so a feature that merely separates the genes
                                    earns pooled Spearman. A plain gene indicator earns
                                    +0.020 that way without moving either gene's own
                                    Spearman at all. The protein channel is not that: it
                                    moves BRCA2's own Spearman from +0.026 to +0.084
    not a correction to this engine  with the `neighbourhood` term removed entirely, the
                                    protein channel still earns +0.049 pooled and lifts
                                    BRCA2's own Spearman from +0.054 to +0.138, so it is
                                    independent signal and not a patch over the 400
                                    residue window's smear

What was not established is the mechanism. The most likely candidate is the one the
knowledge layer already records as `MA-null-is-weak`: a base editor only installs a
variant if the edit works, an unedited cell does not drop out, and BRCA1 and BRCA2 are
not strongly essential in any of these five lines, so the dropout signal is small and
whatever varies with how hard a substitution is to install can dominate it. That would
make these two weights properties of a cytosine-base-editor dropout screen rather than
of protein structure. It is a hypothesis, it is not tested here, and nothing in this
module depends on it being right.

The practical consequence is a warning, not a caveat: these weights are calibrated to
this slice. Re-measure them with `cli.py ablate` on any other gene panel, which is why
`EngineConfig.overrides` and `--weights` exist.

Tried and rejected
------------------
A per-gene shrunk mean of standardised z, the natural completion of the per-arm
standardisation the engine already does, given that the two genes differ by 0.9 in mean
z. Measured +0.004 to +0.008 on 10 to 11 of 20 development seeds, which is a coin flip,
so it is not here. Worth retrying on a panel of six genes, where the between-gene spread
is larger than it is between two.

Leave-one-block-out
-------------------
The engine's one in-episode self-check, the held-out residual spread behind the
probability column, is computed under leave-one-block-out:

    when a feature is computed for an anchor variant, every observation in that
    variant's own 25-residue block is excluded.

`splits.py` assigns whole residue blocks to anchor, query or sealed, so a sealed variant
never has an observation inside its own block while an anchor variant has its immediate
neighbours sitting right beside it. Without that rule the residual would describe a
regime no sealed target is ever in. It uses only the public residue position to do it.

Sealed values cannot reach any of it, by construction rather than by care:

    * the engine's only data argument is a `PublicView`;
    * `PublicView` holds sealed pairs as *identities* and `reveal()` raises on one;
    * `PublicView.observations()` re-checks the sealed set on every fit, so a leak
      introduced later fails on the next fit instead of passing quietly;
    * every feature and every calibration row comes from `observations()` alone.

The seam an LLM replaces
------------------------
`judge_variant(VariantContext) -> Prediction` is the one place a prediction is formed for
one variant. It takes structured context (the substitution's reference chemistry, the
residue's protein annotation, the two evidence channels, the arm's scale) and returns
`(predicted_score, disruption_probability)`. Swapping it for an LLM call touches no loop,
no policy and no artifact writer. Every feature reaches it, including the ones the linear
judge weights at zero, so a replacement judge is not limited to what a dot product could
use.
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
MIN_CALIBRATION_ROWS = 24  # below this the held-out residual spread is not trusted

# The weight vector, grouped by channel so the ablation can switch a group off. Chosen on
# development seeds 101-120 and on no other seed. A weight of exactly 0 is a measured
# null, not an omission: the feature still reaches `VariantContext`, and the measurement
# that zeroed it is recorded beside it.
CHANNEL_WEIGHTS: Mapping[str, Mapping[str, float]] = {
    # The two evidence channels. 0.45/0.55 replaces the previous round's 0.6/0.4; the
    # shift toward the positional term is worth +0.009 paired on the development seeds.
    "class": {"class": 0.45},
    "neighbourhood": {"neighbourhood": 0.55},
    # Substitution chemistry. These two are the features whose sign is visible in an
    # episode's own public anchors and the two that earn anything: together +0.034
    # paired, on 17 of 20 development seeds.
    "chemistry": {
        "glycine_out": 0.4,
        "blosum": 0.3,
        # Measured nulls on this slice, each at its own best weight, paired:
        "volume": 0.0,  # +0.005, 9 of 20 seeds
        "hydropathy": 0.0,  # never positive; anchor sign agreed on 6 of 20 seeds
        "charge": 0.0,  # +0.003, 11 of 20 seeds
        # Unreachable rather than uninformative: a cytosine base editor cannot build a
        # proline, so `alt` is never P on this slice, the column is constant, and it
        # ranks nothing. The feature is right and will matter on a slice that has one.
        "proline_in": 0.0,
    },
    # Protein context, from the files a second agent wrote without seeing any screen
    # result. The magnitudes were chosen on the development seeds, and so, uncomfortably,
    # was the sign. See `The inverted substitution and context signs` in the docstring:
    # the structural reading gives these weights the other sign, and that costs 0.062 on
    # 17 of 20 development seeds. These are the measured values and they are not
    # explained. Re-measure them on any other gene panel before trusting them.
    "protein": {
        "intolerance": 0.30,
        "critical": 0.30,
        # Measured nulls on this slice, paired against the vector above:
        "structured": 0.0,  # -0.001 at 0.1 and -0.008 at 0.3; the fold word adds nothing
        # No direction of its own. It marks which rows the two above are informed on,
        # which matters to a reader and to any future fit, not to a fixed weight. It is
        # also constant whenever every scored gene has a file, as both do here.
        "has_context": 0.0,
    },
}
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
    """Which channels are live, which weights are overridden, and the protein files.

    `channels` is the ablation switch, and it is also how the previous round's engine is
    reproduced: `{"neighbourhood", "class"}` *is* that engine, two evidence channels with
    nothing on top. So the "before" row of every table is a configuration a reviewer can
    rerun, not a number quoted from an earlier README.

    `overrides` is how the weights are recalibrated without editing the module, which is
    the one thing that has to stay easy: the two chemistry weights are calibrated to this
    base-editor slice, and a different gene panel should re-measure them.
    """

    channels: frozenset[str] = ALL_CHANNELS
    overrides: Mapping[str, float] = field(default_factory=dict)
    knowledge: protein.ProteinKnowledge = field(
        default_factory=lambda: protein.ProteinKnowledge(records={})
    )

    def __post_init__(self) -> None:
        unknown = self.channels - ALL_CHANNELS
        if unknown:
            raise ValueError(f"unknown channel(s) {sorted(unknown)}; have {CHANNELS}")
        if not self.channels:
            raise ValueError("at least one channel must be live")
        stray = set(self.overrides) - set(self.features)
        if stray:
            raise ValueError(
                f"override(s) {sorted(stray)} name no live feature; have {self.features}"
            )

    @property
    def features(self) -> tuple[str, ...]:
        return tuple(
            name
            for channel in CHANNELS
            if channel in self.channels
            for name in CHANNEL_FEATURES[channel]
        )

    @property
    def weights(self) -> dict[str, float]:
        """The live channels' weights, with the overrides applied and zeros dropped."""
        merged: dict[str, float] = {}
        for channel in CHANNELS:
            if channel in self.channels:
                merged.update(CHANNEL_WEIGHTS[channel])
        merged.update(self.overrides)
        return {name: weight for name, weight in merged.items() if weight}


def default_config(
    channels: frozenset[str] | None = None,
    protein_root: str | None = None,
    overrides: Mapping[str, float] | None = None,
) -> EngineConfig:
    """The shipped configuration: every channel live, protein files read if present."""
    return EngineConfig(
        channels=ALL_CHANNELS if channels is None else channels,
        overrides=dict(overrides or {}),
        knowledge=protein.load(protein_root),
    )


# ------------------------------------------------------------------ the LLM seam


@dataclass(frozen=True)
class VariantContext:
    """Structured context for one (variant, arm) prediction point. All of it public.

    This is the argument an LLM judge would be handed. It carries the biology in readable
    form (`substitution`, `residue`) and the same facts in numeric form (`features`), so
    a replacement judge can use either and neither has to be rebuilt.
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


def _apply(weights: Mapping[str, float], row: Mapping[str, float]) -> float:
    """A weight vector against one feature row: intercept plus the weighted features."""
    return weights.get(INTERCEPT, 0.0) + sum(
        weight * row.get(name, 0.0)
        for name, weight in weights.items()
        if name != INTERCEPT
    )


def judge_variant(context: VariantContext) -> Prediction:
    """The single point where one variant's prediction is formed. Swap this for an LLM.

    The standardised estimate is the weighted features. The score is that estimate on the
    arm's own scale, and the probability is `P(z <= -2)`, which is what `disrupted` means
    in this dataset, taken as a logistic in the gap between the score and that threshold.
    The probability is monotone in the negated score, so it cannot reorder anything the
    score ordered, and AUPRC does not depend on the temperature.
    """
    score = context.arm_base + context.arm_scale * _apply(
        context.weights, context.features
    )
    gap = (score - HIT_THRESHOLD) / max(0.25, context.residual_sd)
    probability = 1.0 / (1.0 + math.exp(max(-30.0, min(30.0, gap))))
    return Prediction(predicted_score=score, disruption_probability=probability)


# --------------------------------------------------------- the per-episode state


@dataclass(frozen=True)
class Calibration:
    """The weight vector in force, and how well it does on held-out anchor blocks.

    `residual_sd` is the probability column's temperature and the engine's only
    in-episode self-check. It scales nothing the primary metric or AUPRC can see, both
    being rank quantities, so it is a diagnostic that happens to also be useful.
    `held_out_correlation` is the engine's own estimate of its quality from public data,
    and the one number in `episode.json` that would move first if a channel broke.
    """

    weights: Mapping[str, float]
    anchor_variants: int
    residual_sd: float
    held_out_correlation: float | None

    def report(self) -> dict[str, object]:
        return {
            "anchor_variants": self.anchor_variants,
            "residual_sd": round(self.residual_sd, 4),
            "held_out_correlation": (
                None
                if self.held_out_correlation is None
                else round(self.held_out_correlation, 4)
            ),
            "weights": {
                name: round(value, 5) for name, value in sorted(self.weights.items())
            },
        }


class Engine:
    """The shared prediction engine. Refit after every reveal; it is cheap."""

    def __init__(self, view: PublicView, config: EngineConfig | None = None) -> None:
        self.view = view
        self.config = config if config is not None else EngineConfig()
        self.weights = self.config.weights
        self.fit()

    # ------------------------------------------------------------------ fitting

    def fit(self) -> None:
        """Re-estimate every feature's inputs from the observations now in view."""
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
        self.calibration = self._calibrate()
        self.residual_sd = self.calibration.residual_sd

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
            self.class_weight[variant.ref] = (
                self.class_weight.get(variant.ref, 0.0) + weight
            )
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

    def _calibrate(self) -> Calibration:
        """Score the weight vector on held-out anchor blocks, for the probability's scale.

        One row per observed variant, every feature computed leave-one-block-out, so the
        rows sit in the same evidence regime as the sealed targets. Nothing here changes
        a weight; it measures them, which is what makes `episode.json` worth reading.
        """
        rows: list[Mapping[str, float]] = []
        targets: list[float] = []
        for variant_id, pairs in self._observed_variants.items():
            weight = sum(self.std[pair][1] for pair in pairs)
            if weight <= 0:
                continue
            targets.append(
                sum(self.std[pair][0] * self.std[pair][1] for pair in pairs) / weight
            )
            variant = self.view.variants[variant_id]
            rows.append(
                self._features(variant, exclude_block=variant.position // BLOCK_SIZE)
            )
        if len(rows) < MIN_CALIBRATION_ROWS:
            return Calibration(self.weights, len(rows), 1.0, None)
        fitted = [_apply(self.weights, row) for row in rows]
        typical = st.mean([self.scale[arm] for arm in ARMS])
        residuals = [(t - f) * typical for t, f in zip(targets, fitted)]
        return Calibration(
            weights=self.weights,
            anchor_variants=len(rows),
            residual_sd=st.pstdev(residuals) if len(residuals) > 1 else 1.0,
            held_out_correlation=spearman(targets, fitted),
        )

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
            out["neighbourhood"] = self.neighbourhood(
                variant.variant_id, exclude_block
            )[0]
        if "class" in live:
            out["class"] = self.class_term(variant.variant_id, exclude_block)
        out.update(
            chemistry.substitution(variant.ref, variant.alt).features()
            if "chemistry" in live
            else chemistry.zero_features()
        )
        out.update(
            self.residue_context(variant).features()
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

        Recovered from `judge_variant` rather than recomputed, so there is exactly one
        expression of the prediction and a replacement judge cannot leave this
        disagreeing with the artifacts.
        """
        arm = ARMS[0]
        return (self.judge(variant_id, arm).predicted_score - self.base[arm]) / self.scale[
            arm
        ]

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
        the regional density runs 50-62 on this slice and does.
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
                    rho = spearman(
                        [v[arm] for v in shared], [v[other] for v in shared]
                    )
                    if rho is not None:
                        scores.append(rho)
            out[arm] = st.mean(scores) if scores else 0.0
        return out


# --------------------------------------------------------------------- rank helpers


def ranks(values: Sequence[float]) -> list[float]:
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


def spearman(left: Sequence[float], right: Sequence[float]) -> float | None:
    if len(set(left)) < 2 or len(set(right)) < 2:
        return None
    ranked_left, ranked_right = ranks(left), ranks(right)
    mean_left = sum(ranked_left) / len(ranked_left)
    mean_right = sum(ranked_right) / len(ranked_right)
    numerator = sum(
        (a - mean_left) * (b - mean_right) for a, b in zip(ranked_left, ranked_right)
    )
    scale_left = math.sqrt(sum((a - mean_left) ** 2 for a in ranked_left))
    scale_right = math.sqrt(sum((b - mean_right) ** 2 for b in ranked_right))
    if not scale_left or not scale_right:
        return None
    return numerator / (scale_left * scale_right)
