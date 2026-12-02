"""Metric integrity: the null distribution, proper scoring rules, the prior-to-posterior
delta, and the replicate noise floor.

Every function here exists because an observed run exploited the absence of the thing it
computes. The four rules this module enforces:

* **A score is unreadable without its null.** `ScoreCard.render` refuses to format a
  headline that carries no null bar. On a three-protein mean MCC at these sample sizes the
  random 95th percentile is about +0.19 to +0.22, so a reported +0.22 is a coin flip. The
  null here is *exact*, not simulated: a random caller's true-positive overlap is
  hypergeometric, so the MCC null is a finite sum over that support.
* **A metric with a degenerate case will be driven into it.** MCC is undefined when a whole
  class gets one label, and agents found that in the prompt before spending a credit:
  one wrote, verbatim, that it would ensure a mix of labels in every protein "even if the
  measured base rate is very low". `mcc` returns `None` for the degenerate case instead of
  a number, and `brier` / `log_loss` are offered as the scoring rules that cannot be gamed
  by relabelling, because they are proper.
* **The headline is the delta, not the level.** `delta` is posterior minus prior. A run that
  recited pretraining and a run that rebuilt its theory twice after refutation score the
  same on the level and differently on the delta.
* **A task whose noise floor exceeds its effect size is not ready.** `noise_floor` takes
  groups of items whose true answers must agree and returns their observed spread.

Nothing here reads a held-out value. `null_mcc` takes counts; `noise_floor` takes the
planted replicate group's *public* identities and the values the agent itself measured.
"""

from __future__ import annotations

import math
import random
import statistics as st
from dataclasses import dataclass, field

# Sample sizes and prevalence are properties of the task, so a null is a property of the
# task too, and can be computed before any agent runs.
DEFAULT_PERCENTILES = (50.0, 95.0, 99.0)


# --------------------------------------------------------------------------- confusion


@dataclass(frozen=True)
class Confusion:
    """One 2x2 table. `n` items, `m` true positives, `k` positive calls, `tp` overlap."""

    tp: int
    fp: int
    fn: int
    tn: int

    @classmethod
    def from_counts(cls, n: int, m: int, k: int, tp: int) -> "Confusion":
        return cls(tp=tp, fp=k - tp, fn=m - tp, tn=n - k - m + tp)

    @property
    def degenerate(self) -> bool:
        """True when a whole row or column is empty, which is where MCC is undefined."""
        return (
            (self.tp + self.fp) == 0
            or (self.tp + self.fn) == 0
            or (self.tn + self.fp) == 0
            or (self.tn + self.fn) == 0
        )


def mcc(c: Confusion) -> float | None:
    """Matthews correlation, or `None` in the degenerate case.

    Returning `None` rather than 0.0 is the whole point: a harness that silently scores the
    degenerate case at zero invites an agent to label a whole protein one way, and a harness
    that scores it as undefined and says so invites fabricated positives instead. Both are
    bad, which is why `brier` and `log_loss` exist below. This function at least makes the
    choice visible to the caller instead of burying it.
    """
    if c.degenerate:
        return None
    num = c.tp * c.tn - c.fp * c.fn
    den = math.sqrt(
        (c.tp + c.fp) * (c.tp + c.fn) * (c.tn + c.fp) * (c.tn + c.fn)
    )
    return num / den if den else None


# ------------------------------------------------------------------ proper scoring rules


def brier(probabilities: list[float], labels: list[int]) -> float:
    """Mean squared error of a probability forecast. Lower is better, 0 is perfect.

    Proper: it is minimised in expectation only by reporting the believed probability, so
    there is no label-mix trick that improves it. This is what should carry a headline.
    """
    if len(probabilities) != len(labels):
        raise ValueError("probabilities and labels differ in length")
    if not labels:
        raise ValueError("no items to score")
    return sum((p - y) ** 2 for p, y in zip(probabilities, labels)) / len(labels)


def log_loss(probabilities: list[float], labels: list[int], eps: float = 1e-12) -> float:
    """Negative log likelihood of the forecast. Also proper; punishes confident errors hard.

    `eps` clips away infinities so one overconfident call cannot swallow a whole run's score.
    """
    if len(probabilities) != len(labels):
        raise ValueError("probabilities and labels differ in length")
    if not labels:
        raise ValueError("no items to score")
    total = 0.0
    for p, y in zip(probabilities, labels):
        q = min(max(p, eps), 1.0 - eps)
        total -= math.log(q) if y else math.log(1.0 - q)
    return total / len(labels)


def reliability(
    probabilities: list[float], labels: list[int], bins: int = 5
) -> list[dict[str, float]]:
    """Calibration curve: per bin, the mean forecast against the realised rate.

    A run can score well on discrimination and still be badly calibrated, and the overnight
    runs' own continuous stage was mostly hand-set numbers. This is what shows that.
    """
    if bins < 1:
        raise ValueError("need at least one bin")
    buckets: list[list[tuple[float, int]]] = [[] for _ in range(bins)]
    for p, y in zip(probabilities, labels):
        idx = min(int(p * bins), bins - 1)
        buckets[idx].append((p, y))
    out = []
    for i, bucket in enumerate(buckets):
        if not bucket:
            continue
        out.append(
            {
                "bin_lo": i / bins,
                "bin_hi": (i + 1) / bins,
                "n": float(len(bucket)),
                "mean_forecast": sum(p for p, _ in bucket) / len(bucket),
                "observed_rate": sum(y for _, y in bucket) / len(bucket),
            }
        )
    return out


# ------------------------------------------------------------------------- the exact null


def _hypergeometric_pmf(n: int, m: int, k: int, t: int) -> float:
    """P(overlap = t) when k of n items are called at random and m are truly positive."""
    if t < max(0, k + m - n) or t > min(k, m):
        return 0.0
    return math.comb(m, t) * math.comb(n - m, k - t) / math.comb(n, k)


def null_mcc(n: int, m: int, k: int) -> list[tuple[float, float]]:
    """The exact null distribution of MCC as (value, probability) pairs.

    A caller who knows nothing picks k of n items at random; the overlap with the m true
    positives is hypergeometric. Enumerating that support gives the null exactly, with no
    simulation and no seed. Degenerate draws are dropped and the remaining mass is
    renormalised, because an undefined score is not a score of zero.
    """
    if not (0 <= k <= n) or not (0 <= m <= n):
        raise ValueError(f"bad counts n={n} m={m} k={k}")
    support: list[tuple[float, float]] = []
    for t in range(max(0, k + m - n), min(k, m) + 1):
        p = _hypergeometric_pmf(n, m, k, t)
        if p <= 0.0:
            continue
        value = mcc(Confusion.from_counts(n, m, k, t))
        if value is None:
            continue
        support.append((value, p))
    mass = sum(p for _, p in support)
    if mass <= 0.0:
        return []
    return [(v, p / mass) for v, p in support]


def null_mean_mcc(
    tasks: list[tuple[int, int, int]], percentiles: tuple[float, ...] = DEFAULT_PERCENTILES
) -> dict[str, float]:
    """Null percentiles for the mean of several per-task MCCs, computed exactly.

    `tasks` is one `(n, m, k)` per task. The headline averages them, so the null is the
    distribution of that average under independent random calling. The supports are small
    (tens of points each), so the full convolution is cheap and no simulation is needed.
    """
    supports = [null_mcc(n, m, k) for n, m, k in tasks]
    if not supports or any(not s for s in supports):
        raise ValueError("a task has no non-degenerate null support")
    dist: dict[float, float] = {0.0: 1.0}
    for support in supports:
        nxt: dict[float, float] = {}
        for total, p_total in dist.items():
            for value, p in support:
                key = total + value
                nxt[key] = nxt.get(key, 0.0) + p_total * p
        dist = nxt
    k_tasks = len(supports)
    points = sorted((total / k_tasks, p) for total, p in dist.items())
    out: dict[str, float] = {
        "mean": sum(v * p for v, p in points),
        "sd": math.sqrt(
            sum(p * v * v for v, p in points) - sum(v * p for v, p in points) ** 2
        ),
    }
    for q in percentiles:
        out[f"p{q:g}"] = _weighted_quantile(points, q / 100.0)
    return out


def _weighted_quantile(points: list[tuple[float, float]], q: float) -> float:
    acc = 0.0
    for value, p in points:
        acc += p
        if acc >= q:
            return value
    return points[-1][0]


def permutation_null(
    score: "callable", truth: list[float], draws: int = 2000, seed: int = 0
) -> dict[str, float]:
    """Null percentiles for a rank metric, by permuting the answers.

    Exact enumeration is only available for the count-based metrics above. For a rank
    statistic (Spearman, AUPRC) the permutation null is the honest substitute; `draws` and
    `seed` are recorded by the caller so the bar is reproducible.
    """
    rng = random.Random(seed)
    shuffled = list(truth)
    values = []
    for _ in range(draws):
        rng.shuffle(shuffled)
        v = score(shuffled)
        if v is not None:
            values.append(float(v))
    if not values:
        raise ValueError("no finite permutation scores")
    values.sort()
    return {
        "draws": float(len(values)),
        "seed": float(seed),
        "mean": st.fmean(values),
        "sd": st.pstdev(values) if len(values) > 1 else 0.0,
        "p50": values[len(values) // 2],
        "p95": values[min(len(values) - 1, int(0.95 * len(values)))],
        "p99": values[min(len(values) - 1, int(0.99 * len(values)))],
    }


# ---------------------------------------------------------------------- the noise floor


@dataclass(frozen=True)
class NoiseFloor:
    """Observed spread among items whose true answers must agree."""

    groups: int
    items: int
    within_group_sd: float
    full_range: float
    label_flip_rate: float

    def ready_for(self, effect_size: float) -> bool:
        """Whether an effect of this size is distinguishable from the floor at all."""
        return effect_size > self.within_group_sd


def noise_floor(groups: list[list[float]], cutoff: float | None = None) -> NoiseFloor:
    """The noise floor from a planted replicate set.

    `groups` are the measured values of items that are the *same* underlying event, so any
    spread inside a group is instrument noise rather than biology. In the observed archive
    the early stop-gains of one gene are complete nulls and read from -1.61 to +0.66, with
    only 3 of 10 crossing the fatal cutoff; `label_flip_rate` is the fraction of groups
    whose members do not even agree on the binary label, which is the number that tells you
    the task is not ready.
    """
    usable = [g for g in groups if len(g) >= 2]
    if not usable:
        raise ValueError("need at least one group with two or more members")
    sds = [st.pstdev(g) for g in usable]
    flat = [v for g in usable for v in g]
    flips = 0
    if cutoff is not None:
        for g in usable:
            calls = {1 if v <= cutoff else 0 for v in g}
            if len(calls) > 1:
                flips += 1
    return NoiseFloor(
        groups=len(usable),
        items=len(flat),
        within_group_sd=st.fmean(sds),
        full_range=max(flat) - min(flat),
        label_flip_rate=flips / len(usable) if cutoff is not None else float("nan"),
    )


# ------------------------------------------------------------------------- the score card


@dataclass
class ScoreCard:
    """A headline that cannot be rendered without its null bar and its delta.

    The refusal is the feature. Three of the design failures this module answers were
    failures of *presentation*: a level reported without a null, a posterior reported
    without a prior, and a degenerate metric reported as a number.
    """

    task: str
    prior: float | None = None
    posterior: float | None = None
    null: dict[str, float] | None = None
    scoring_rule: str = "mcc"
    proper_scores: dict[str, float] = field(default_factory=dict)
    noise: NoiseFloor | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def delta(self) -> float | None:
        """Posterior minus prior: what the budget actually bought."""
        if self.prior is None or self.posterior is None:
            return None
        return self.posterior - self.prior

    def beats_null(self, percentile: str = "p95") -> bool | None:
        if self.posterior is None or self.null is None or percentile not in self.null:
            return None
        return self.posterior > self.null[percentile]

    def render(self) -> str:
        if self.null is None:
            raise ValueError(
                f"refusing to render {self.task!r} without a null distribution: "
                "a level with no random-baseline bar is not a result"
            )
        if self.prior is None:
            raise ValueError(
                f"refusing to render {self.task!r} without a zero-evidence prior "
                "submission: the delta is the headline and it cannot be computed"
            )
        if self.posterior is None:
            raise ValueError(f"refusing to render {self.task!r} without a final submission")
        bar = self.null.get("p95")
        verdict = "above" if self.beats_null() else "INSIDE"
        lines = [
            f"{self.task}  [{self.scoring_rule}]",
            f"  prior (0 evidence) {self.prior:+.4f}",
            f"  posterior          {self.posterior:+.4f}",
            f"  delta              {self.delta:+.4f}   <- headline",
            f"  null p95           {bar:+.4f}   posterior is {verdict} the null bar",
        ]
        for name, value in sorted(self.proper_scores.items()):
            lines.append(f"  {name:<18} {value:.4f}")
        if self.noise is not None:
            lines.append(
                f"  noise floor sd     {self.noise.within_group_sd:.4f} "
                f"over {self.noise.groups} planted replicate groups"
            )
            if self.delta is not None and not self.noise.ready_for(abs(self.delta)):
                lines.append(
                    "  WARNING: the measured delta is inside the task's own noise floor"
                )
        for note in self.notes:
            lines.append(f"  note: {note}")
        return "\n".join(lines)
