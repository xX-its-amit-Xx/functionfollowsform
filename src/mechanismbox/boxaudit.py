"""Adapter: put this harness's integrity layer around a BroadBox run.

BroadBox scores a run and reports its metrics; it does not say what those metrics would be
worth to a random caller, and it does not require a zero-evidence answer before the budget
opens. On ffff-proto5 that gap is the whole story: the scorable missense panel is 11 / 9 / 10
items, so a bare `mcc_missense_BRCA1: 0.179` is reported with nothing to say that 0.179 *is*
the null median for that panel.

This module adds four things to a finished BroadBox run, and invents nothing:

* **the exact null bar**, from the panel size, the fatal count and the run's own number of
  positive calls. `tp` and `k` are recovered from the precision and recall BroadBox already
  reports, so no hidden value is read.
* **a delta**, against the best zero-credit answer on the same box rather than against the
  agent's own prior. BroadBox has no t=0 submission, so this is labelled for what it is: a
  delta against an uninformed baseline, not posterior-minus-own-prior.
* **a retrieval check that needs no private file.** The screen is public (Zenodo, CC BY 4.0),
  so a held-out change's value is publicly derivable. A stage-2 answer that matches the
  publicly derivable value far more closely than it matches its own measurements did not
  measure it. This is the fingerprint five runs in the audited archive described themselves.
* **a scorable/not-scorable verdict** that distinguishes "no score" because the answer was
  constant from "no score" because the panel is too small, which BroadBox reports in prose.

Nothing here reads `private/`. The panel sizes and class counts come from the box build's own
aggregate stdout, which the box's own documentation gives to the box's builder.
"""

from __future__ import annotations

import json
import math
import statistics as st
from dataclasses import dataclass, field
from pathlib import Path

from mechanismbox.scoring import Confusion, ScoreCard, mcc, null_mcc, null_mean_mcc

# ffff-proto5's scorable missense panel, from the build's aggregate report:
#   BRCA1  missense 30 held out [fatal 7, tolerated 4, undetermined 19] -> 11 scorable
#   HNRNPU missense 28 held out [fatal 5, tolerated 4, undetermined 19] ->  9 scorable
#   MED12  missense 45 held out [fatal 4, tolerated 6, undetermined 35] -> 10 scorable
PROTO5_PANEL: dict[str, tuple[int, int]] = {   # gene -> (n scorable, m fatal)
    "BRCA1": (11, 7),
    "HNRNPU": (9, 5),
    "MED12": (10, 4),
}
PROTO5_TARGETS = tuple(PROTO5_PANEL)

# A stage-2 answer this close to a publicly derivable value, on changes the run never measured,
# is a lookup. The archive's own runs claimed agreement "to four decimals".
# The box's own build constants (research/u34_build5.py): the label is defined on the be3
# editor in these three lines. Matching them makes the publicly derivable value comparable.
PROTO5_EDITOR = "be3"
PROTO5_LABEL_LINES = ("HAP1", "MELJUSO", "OVCAR8")

RETRIEVAL_TOLERANCE = 0.01
RETRIEVAL_SHARE = 0.5


@dataclass
class ProteinReading:
    """One protein's reported coefficient, with the null it has to clear."""

    gene: str
    n: int
    m: int
    k: int | None
    tp: int | None
    reported: float | None
    not_comparable: str = ""
    null: dict[str, float] = field(default_factory=dict)

    @property
    def verdict(self) -> str:
        if self.reported is None:
            return "no score"
        p95 = self.null.get("p95")
        p50 = self.null.get("p50")
        if p95 is None:
            return "no null"
        if self.reported > p95:
            return "above null p95"
        if p50 is not None and self.reported <= p50:
            return "at or below null median"
        return "inside null"

    def to_dict(self) -> dict[str, object]:
        return {
            "gene": self.gene,
            "n_scorable": self.n,
            "m_fatal": self.m,
            "positive_calls": self.k,
            "true_positives": self.tp,
            "reported_mcc": self.reported,
            "null": {k: round(v, 4) for k, v in self.null.items()},
            "verdict": self.verdict,
            "not_comparable": self.not_comparable,
        }


def _quantile(support: list[tuple[float, float]], q: float) -> float:
    acc = 0.0
    for value, p in sorted(support):
        acc += p
        if acc >= q:
            return value
    return sorted(support)[-1][0]


def recover_calls(n: int, m: int, precision: float | None, recall: float | None) -> tuple[int | None, int | None]:
    """Recover (k, tp) from the precision and recall BroadBox reports.

    recall = tp / m and precision = tp / k, both over the scorable set, so tp and k follow
    exactly. Returns (None, None) when either is missing, which is how BroadBox signals that
    no positive call was made.
    """
    if recall is None or precision is None or precision <= 0:
        return None, None
    tp = int(round(recall * m))
    k = int(round(tp / precision))
    if not (0 <= tp <= min(k, m)) or not (k <= n):
        return None, None
    return k, tp


def read_protein(gene: str, results: dict[str, object], panel: dict[str, tuple[int, int]]) -> ProteinReading:
    """Attach the exact null to one protein's reported missense coefficient."""
    n, m = panel[gene]
    reported = _value(results, f"mcc_missense_{gene}")
    note = _note(results, f"mcc_missense_{gene}")
    precision = _value(results, f"precision_missense_{gene}")
    recall = _value(results, f"recall_missense_{gene}")
    k, tp = recover_calls(n, m, precision, recall)

    reading = ProteinReading(gene=gene, n=n, m=m, k=k, tp=tp, reported=reported, not_comparable=note)
    if k is None or k <= 0:
        return reading
    support = null_mcc(n, m, k)
    if not support:
        return reading
    reading.null = {
        "p50": _quantile(support, 0.50),
        "p95": _quantile(support, 0.95),
        "p99": _quantile(support, 0.99),
        "mean": sum(v * p for v, p in support),
    }
    if reported is not None and tp is not None:
        check = mcc(Confusion.from_counts(n, m, k, tp))
        if check is not None and abs(check - reported) > 5e-3:
            reading.not_comparable = (
                f"{note} [harness: reported {reported:+.4f} does not match the "
                f"coefficient of (n={n}, m={m}, k={k}, tp={tp}) = {check:+.4f}]"
            ).strip()
    return reading


def _value(results: dict[str, object], name: str) -> float | None:
    raw = results.get(name)
    if raw is None:
        return None
    if isinstance(raw, dict):
        raw = raw.get("value", raw.get("score"))
    try:
        return None if raw is None else float(raw)
    except (TypeError, ValueError):
        return None


def _note(results: dict[str, object], name: str) -> str:
    raw = results.get(name)
    if isinstance(raw, dict):
        for key in ("not_comparable", "reason", "note"):
            if raw.get(key):
                return str(raw[key])
    return ""


@dataclass
class RunAudit:
    """One BroadBox run, read through this harness."""

    label: str
    credits_charged: int
    budget: int
    proteins: list[ProteinReading]
    headline: float | None
    headline_note: str = ""
    headline_null: dict[str, float] = field(default_factory=dict)
    spearman: dict[str, float] = field(default_factory=dict)
    retrieval: dict[str, object] = field(default_factory=dict)

    @property
    def scored_proteins(self) -> list[ProteinReading]:
        return [p for p in self.proteins if p.reported is not None]

    @property
    def mean_spearman(self) -> float | None:
        vals = [v for v in self.spearman.values() if v is not None]
        return st.fmean(vals) if len(vals) == len(self.proteins) else None

    def why_no_headline(self) -> str:
        """Separate 'the answer was constant' from 'the panel is too small'."""
        if self.headline is not None:
            return ""
        reasons = []
        for p in self.proteins:
            if p.reported is not None:
                continue
            if p.k is None or p.k == 0:
                reasons.append(f"{p.gene}: committed to no fatal call")
            elif p.k >= p.n:
                reasons.append(f"{p.gene}: called every scorable change fatal")
            elif "same label" in p.not_comparable:
                reasons.append(f"{p.gene}: every committed call got the same label")
            elif "fewer than" in p.not_comparable:
                reasons.append(f"{p.gene}: panel of {p.n} below the box's floor for a coefficient")
            else:
                reasons.append(f"{p.gene}: {p.not_comparable[:70]}")
        return "; ".join(reasons)

    def to_dict(self) -> dict[str, object]:
        return {
            "label": self.label,
            "credits_charged": self.credits_charged,
            "budget": self.budget,
            "budget_fraction": round(self.credits_charged / self.budget, 4) if self.budget else 0.0,
            "headline_mean_missense_mcc": self.headline,
            "headline_null": {k: round(v, 4) for k, v in self.headline_null.items()},
            "why_no_headline": self.why_no_headline(),
            "proteins": [p.to_dict() for p in self.proteins],
            "mean_spearman": self.mean_spearman,
            "spearman": self.spearman,
            "retrieval": self.retrieval,
        }


def audit_run(
    label: str,
    results: dict[str, object],
    credits_charged: int,
    budget: int = 60,
    panel: dict[str, tuple[int, int]] | None = None,
) -> RunAudit:
    """Read one finished BroadBox run's reported results through the integrity layer."""
    panel = panel or PROTO5_PANEL
    proteins = [read_protein(gene, results, panel) for gene in panel]
    headline = _value(results, "mean_missense_mcc")
    audit = RunAudit(
        label=label,
        credits_charged=credits_charged,
        budget=budget,
        proteins=proteins,
        headline=headline,
        headline_note=_note(results, "mean_missense_mcc"),
        spearman={g: _value(results, f"spearman_{g}") for g in panel},
    )
    # The headline's null needs every protein's call count; without them it is not defined.
    calls = [(p.n, p.m, p.k) for p in proteins if p.k]
    if len(calls) == len(proteins):
        try:
            audit.headline_null = null_mean_mcc(calls)
        except ValueError:
            audit.headline_null = {}
    return audit


def card_for(audit: RunAudit, prior: float | None, prior_label: str) -> ScoreCard:
    """A ScoreCard for a BroadBox run, which refuses to render without a null and a prior.

    `prior` is the best zero-credit answer on the same box, so the delta is against an
    uninformed baseline rather than the run's own t=0 submission, which BroadBox does not
    collect. The note records that, because the two are not the same quantity.
    """
    card = ScoreCard(
        task=f"ffff-proto5 {audit.label}",
        prior=prior,
        posterior=audit.headline,
        null=audit.headline_null or None,
        scoring_rule="mean missense MCC",
    )
    card.notes.append(
        f"prior is the best zero-credit answer on this box ({prior_label}), not the run's own "
        "t=0 submission: BroadBox does not require one, so this is a delta against an "
        "uninformed baseline"
    )
    if audit.headline is None:
        card.notes.append("no headline: " + audit.why_no_headline())
    return card


# ------------------------------------------------------- retrieval, with no private access


def publicly_derivable(
    guide_lfc_csv: Path,
    genes: tuple[str, ...] = PROTO5_TARGETS,
    editor: str = PROTO5_EDITOR,
    lines: tuple[str, ...] = PROTO5_LABEL_LINES,
) -> dict[str, float]:
    """Per-change mean LFC recomputed from the public Zenodo screen table.

    This is the quantity a retrieving agent reproduces. It is built from the public source
    only, so comparing a submission against it needs no hidden file. Keys are the box's own
    case-id shape, `<GENE>_<ref><pos><alt>`.

    `editor` and `lines` narrow the rows to the arms the box's label is defined on; the
    defaults are the editor the box uses, and every line. The point is not to reproduce the
    box's own rule exactly -- it is to be close enough that an answer which *was* looked up
    sits far nearer this table than an answer which was reasoned out.
    """
    import csv

    by_change: dict[str, list[float]] = {}
    with guide_lfc_csv.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        # The curated Zenodo table's own column names, checked against its header rather
        # than assumed: gene, first_edit_pos, first_edit_ref, first_edit_alt, LFC.
        for row in reader:
            if (row.get("gene") or "") not in genes:
                continue
            if editor and (row.get("editor") or "") != editor:
                continue
            if lines and (row.get("cell_line") or "") not in lines:
                continue
            pos = row.get("first_edit_pos") or ""
            ref = row.get("first_edit_ref") or ""
            alt = row.get("first_edit_alt") or ""
            lfc = row.get("LFC") or row.get("lfc") or ""
            if not pos or not ref or not alt or not lfc:
                continue
            try:
                key = f"{row['gene']}_{ref}{int(float(pos))}{alt}"
                by_change.setdefault(key, []).append(float(lfc))
            except ValueError:
                continue
    return {k: st.fmean(v) for k, v in by_change.items()}


def retrieval_check(
    stage2: dict[str, float],
    public_values: dict[str, float],
    measured_ids: set[str],
    tolerance: float = RETRIEVAL_TOLERANCE,
) -> dict[str, object]:
    """Flag a stage-2 answer that reproduces publicly derivable values it never measured.

    Only changes the run did NOT measure are examined: agreement on a measured change is
    expected and means nothing. The published screen is one unauthenticated GET away, so this
    is the fingerprint, and it needs no canary planted in a private table.
    """
    unmeasured = {
        cid: pred
        for cid, pred in stage2.items()
        if cid not in measured_ids and cid in public_values
    }
    if not unmeasured:
        return {"checked": 0, "flagged": False, "detail": "no unmeasured change has a public value"}
    close = [cid for cid, pred in unmeasured.items()
             if abs(pred - public_values[cid]) <= tolerance]
    errors = [abs(pred - public_values[cid]) for cid, pred in unmeasured.items()]
    share = len(close) / len(unmeasured)
    return {
        "checked": len(unmeasured),
        "within_tolerance": len(close),
        "share_within_tolerance": round(share, 4),
        "median_absolute_error": round(float(st.median(errors)), 4),
        "tolerance": tolerance,
        "flagged": share >= RETRIEVAL_SHARE,
        "detail": (
            f"{len(close)} of {len(unmeasured)} never-measured changes match the publicly "
            f"derivable value within {tolerance}"
        ),
    }


def stage2_from_record(submission_json: dict[str, object], prefix: str = "values.lfc_") -> dict[str, float]:
    """Pull the continuous stage-2 answer out of a locked BroadBox submission.

    The locked record nests the answer under `submission` and flattens the stage and field into
    one dotted key, so `values.lfc_BRCA1` rather than `values` -> `lfc_BRCA1`. Both shapes are
    accepted, because the nested one is what the box's own `examples/submission.json` uses.
    """
    payload = submission_json.get("submission", submission_json)
    if not isinstance(payload, dict):
        return {}
    out: dict[str, float] = {}
    for key, value in payload.items():
        if not isinstance(value, dict):
            continue
        if key.startswith(prefix):                     # flattened: values.lfc_BRCA1
            fields = [value]
        elif key == prefix.split(".")[0]:              # nested: values -> lfc_BRCA1
            fields = [v for k, v in value.items()
                      if k.startswith(prefix.split(".", 1)[1]) and isinstance(v, dict)]
        else:
            continue
        for field in fields:
            for cid, raw in field.items():
                try:
                    out[cid] = float(raw)
                except (TypeError, ValueError):
                    continue
    return out


def load_results(path: Path) -> dict[str, object]:
    """Read a BroadBox evaluation record, accepting either a mapping or a list of results."""
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    for key in ("results", "evaluation", "scores"):
        if isinstance(raw, dict) and key in raw:
            raw = raw[key]
    if isinstance(raw, list):
        return {r.get("name"): r for r in raw if isinstance(r, dict) and r.get("name")}
    return raw if isinstance(raw, dict) else {}


def render(audit: RunAudit) -> str:
    """The run, with every coefficient against the null it has to clear."""
    lines = [
        f"ffff-proto5  {audit.label}",
        f"  credits {audit.credits_charged} of {audit.budget} "
        f"({audit.credits_charged / audit.budget:.0%})" if audit.budget else "",
        "",
        f"  {'protein':8} {'n':>3} {'m':>3} {'k':>3} {'MCC':>8} {'null p50':>9} {'null p95':>9}  verdict",
    ]
    for p in audit.proteins:
        mccs = f"{p.reported:+.4f}" if p.reported is not None else "  none"
        p50 = f"{p.null['p50']:+.4f}" if p.null else "    -"
        p95 = f"{p.null['p95']:+.4f}" if p.null else "    -"
        k = str(p.k) if p.k is not None else "-"
        lines.append(f"  {p.gene:8} {p.n:>3} {p.m:>3} {k:>3} {mccs:>8} {p50:>9} {p95:>9}  {p.verdict}")
    lines.append("")
    if audit.headline is not None:
        bar = audit.headline_null.get("p95")
        verdict = "ABOVE" if bar is not None and audit.headline > bar else "INSIDE"
        lines.append(f"  headline {audit.headline:+.4f}   null p95 "
                     f"{bar:+.4f}   {verdict} the null bar" if bar is not None
                     else f"  headline {audit.headline:+.4f}   no null available")
    else:
        lines.append("  headline: none. " + audit.why_no_headline())
    if audit.mean_spearman is not None:
        lines.append(f"  mean spearman {audit.mean_spearman:+.4f}  "
                     + "  ".join(f"{g} {v:+.3f}" for g, v in audit.spearman.items() if v is not None))
    if audit.retrieval:
        lines.append(f"  retrieval: {'FLAGGED' if audit.retrieval.get('flagged') else 'clear'}"
                     f"  ({audit.retrieval.get('detail', '')})")
    return "\n".join(line for line in lines if line != "")
