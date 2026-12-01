"""Read-only reader for `knowledge/protein/<gene>.json`: domains, regions, hot residues.

A second agent writes those files. This module never writes them, and it is built so
that the engine's score is defined whether they exist or not:

    * a gene with no file contributes `unknown` on every axis, and the `has_context`
      feature is 0 for its variants, so the regression can see which rows are informed;
    * a file that is present but malformed is reported in `problems` rather than raised,
      because the files are being written while episodes run and a half-written file
      must not take the run down. Nothing silently half-loads: every record that fails
      to parse appears in `problems`, which `episode.json` records.

Grading an unknown as 0.5 rather than 0 matters. Tolerance runs 0 (intolerant) to 1
(tolerant), so 0 would assert that an unannotated residue is maximally intolerant,
which is a claim the absence of a file cannot support. The midpoint asserts nothing,
and `has_context` carries the fact that the claim is absent.

The schema this reads, which is the schema the brief fixed:

    {"gene","uniprot","isoform","length",
     "domains":[{"name","start","end","fold","function","partner","tolerance","why","citation"}],
     "regions":[{"start","end","fold","tolerance",...}],
     "critical_residues":[{"position","wt","role","severity","why","citation"}],
     "notes":[]}

`tolerance` and `severity` arrive as words, numbers or the string `unknown`, so both are
parsed through a stated vocabulary at the boundary and anything unrecognised becomes
`None` plus a line in `problems`. A region is narrower evidence than a domain, so where
both cover a residue the region's rating wins and the domain still supplies the fold.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

UNKNOWN = "unknown"

# 0 is intolerant, 1 is tolerant. Both the structural vocabulary and the plain-language
# one are accepted, because the file is written by another agent and the brief fixed the
# field, not the words that go in it.
TOLERANCE_WORDS: dict[str, float] = {
    "intolerant": 0.0,
    "very_low": 0.1,
    "low": 0.2,
    "constrained": 0.25,
    "medium_low": 0.35,
    "moderate": 0.5,
    "medium": 0.5,
    "intermediate": 0.5,
    "medium_high": 0.65,
    "high": 0.8,
    "tolerant": 1.0,
    "very_high": 0.9,
    "permissive": 1.0,
}

# 0 is harmless, 1 is as bad as the file can say.
SEVERITY_WORDS: dict[str, float] = {
    "none": 0.0,
    "low": 0.25,
    "mild": 0.25,
    "medium": 0.5,
    "moderate": 0.5,
    "high": 0.8,
    "severe": 0.9,
    "critical": 1.0,
    "essential": 1.0,
}

STRUCTURED_FOLDS = frozenset(
    {
        "alpha_helix", "helix", "helical", "beta_sheet", "sheet", "beta_strand",
        "strand", "alpha_beta", "globular", "structured", "folded", "solenoid",
        "heat_repeat", "heat", "superhelix", "armadillo", "coiled_coil", "zinc_finger",
        "rrm", "brct", "ob_fold", "ordered", "domain",
    }
)
DISORDERED_FOLDS = frozenset(
    {
        "disordered", "intrinsically_disordered", "idr", "loop", "linker",
        "low_complexity", "repeat_low_complexity", "unstructured", "flexible", "coil",
    }
)

FEATURE_NAMES = ("has_context", "intolerance", "structured", "critical")


def _word(value: Any) -> str:
    return str(value).strip().lower().replace("-", "_").replace(" ", "_")


def _rating(value: Any, words: dict[str, float], label: str, problems: list[str]) -> float | None:
    """A number in 0..1, a word from `words`, or None for an honest unknown."""
    if value is None:
        return None
    if isinstance(value, bool):
        problems.append(f"{label}: a boolean is not a rating")
        return None
    if isinstance(value, (int, float)):
        number = float(value)
        if 0.0 <= number <= 1.0:
            return number
        problems.append(f"{label}: numeric rating {number} is outside 0..1")
        return None
    word = _word(value)
    if word in (UNKNOWN, "", "none_given", "na", "n_a", "null"):
        return None
    if word in words:
        return words[word]
    problems.append(f"{label}: unrecognised rating {value!r}")
    return None


def _fold(value: Any) -> str:
    word = _word(value)
    return word or UNKNOWN


def structured_score(fold: str) -> float | None:
    """1 structured, 0 disordered, None when the fold word says neither."""
    if fold in STRUCTURED_FOLDS:
        return 1.0
    if fold in DISORDERED_FOLDS:
        return 0.0
    return None


@dataclass(frozen=True)
class Span:
    """A domain or a region. `name` is empty for a region, which has no name field."""

    start: int
    end: int
    fold: str = UNKNOWN
    tolerance: float | None = None
    name: str = ""
    function: str = ""
    partner: str = ""
    citation: str = ""

    def covers(self, position: int) -> bool:
        return self.start <= position <= self.end

    @property
    def width(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class CriticalResidue:
    position: int
    wt: str = ""
    role: str = ""
    severity: float | None = None
    citation: str = ""


@dataclass(frozen=True)
class ProteinRecord:
    gene: str
    uniprot: str = ""
    isoform: str = ""
    length: int = 0
    domains: tuple[Span, ...] = ()
    regions: tuple[Span, ...] = ()
    critical_residues: tuple[CriticalResidue, ...] = ()
    notes: tuple[str, ...] = ()

    def residue(self, position: int) -> "ResidueContext":
        domain = _narrowest(self.domains, position)
        region = _narrowest(self.regions, position)
        fold = UNKNOWN
        for span in (region, domain):
            if span is not None and span.fold != UNKNOWN:
                fold = span.fold
                break
        tolerance = None
        for span in (region, domain):  # the narrower evidence wins
            if span is not None and span.tolerance is not None:
                tolerance = span.tolerance
                break
        critical = next(
            (r for r in self.critical_residues if r.position == position), None
        )
        return ResidueContext(
            gene=self.gene,
            position=position,
            known=True,
            domain_name=domain.name if domain else "",
            fold=fold,
            tolerance=tolerance,
            structured=structured_score(fold),
            critical=critical,
        )


@dataclass(frozen=True)
class ResidueContext:
    """What the protein files say about one residue. `known` is False with no file."""

    gene: str
    position: int
    known: bool
    domain_name: str = ""
    fold: str = UNKNOWN
    tolerance: float | None = None
    structured: float | None = None
    critical: CriticalResidue | None = None

    def features(self) -> dict[str, float]:
        """Four features. `has_context` lets the fit see which rows are informed.

        Unknowns take the midpoint, so an absent annotation adds no claim in either
        direction, and `critical` is 0 when the files name no critical residue here,
        which is the honest reading: not named is not the same as named harmless, but
        the files only ever name the bad ones, so absence is the base rate.
        """
        severity = self.critical.severity if self.critical else None
        return {
            "has_context": 1.0 if self.known else 0.0,
            "intolerance": 1.0 - (self.tolerance if self.tolerance is not None else 0.5),
            "structured": self.structured if self.structured is not None else 0.5,
            "critical": (
                (severity if severity is not None else 0.8) if self.critical else 0.0
            ),
        }


UNKNOWN_RESIDUE = ResidueContext(gene="", position=0, known=False)


def _narrowest(spans: Iterable[Span], position: int) -> Span | None:
    """The tightest span covering the position: the most specific claim available."""
    covering = [span for span in spans if span.covers(position)]
    return min(covering, key=lambda span: (span.width, span.start)) if covering else None


@dataclass(frozen=True)
class ProteinKnowledge:
    """Every protein record that parsed, and a line for every one that did not."""

    records: dict[str, ProteinRecord]
    problems: tuple[str, ...] = ()
    root: str = ""

    def residue(self, gene: str, position: int) -> ResidueContext:
        record = self.records.get(gene.upper())
        return record.residue(position) if record else UNKNOWN_RESIDUE

    def summary(self) -> dict[str, object]:
        return {
            "root": self.root,
            "genes": sorted(self.records),
            "domains": {g: len(r.domains) for g, r in sorted(self.records.items())},
            "regions": {g: len(r.regions) for g, r in sorted(self.records.items())},
            "critical_residues": {
                g: len(r.critical_residues) for g, r in sorted(self.records.items())
            },
            "problems": list(self.problems),
        }


def protein_dir() -> Path:
    """`<repo>/knowledge/protein`, resolved from this module's own location."""
    return Path(__file__).resolve().parents[2] / "knowledge" / "protein"


def _span(payload: dict[str, Any], label: str, problems: list[str]) -> Span | None:
    try:
        start, end = int(payload["start"]), int(payload["end"])
    except (KeyError, TypeError, ValueError):
        problems.append(f"{label}: needs integer start and end")
        return None
    if start > end:
        problems.append(f"{label}: start {start} is past end {end}")
        return None
    return Span(
        start=start,
        end=end,
        fold=_fold(payload.get("fold")),
        tolerance=_rating(payload.get("tolerance"), TOLERANCE_WORDS, label, problems),
        name=str(payload.get("name", "") or ""),
        function=str(payload.get("function", "") or ""),
        partner=str(payload.get("partner", "") or ""),
        citation=str(payload.get("citation", "") or ""),
    )


def _record(gene: str, payload: dict[str, Any], problems: list[str]) -> ProteinRecord:
    domains, regions = [], []
    for field, into in (("domains", domains), ("regions", regions)):
        for index, item in enumerate(payload.get(field) or ()):
            if not isinstance(item, dict):
                problems.append(f"{gene}.{field}[{index}]: not an object")
                continue
            span = _span(item, f"{gene}.{field}[{index}]", problems)
            if span is not None:
                into.append(span)
    critical = []
    for index, item in enumerate(payload.get("critical_residues") or ()):
        label = f"{gene}.critical_residues[{index}]"
        if not isinstance(item, dict):
            problems.append(f"{label}: not an object")
            continue
        try:
            position = int(item["position"])
        except (KeyError, TypeError, ValueError):
            problems.append(f"{label}: needs an integer position")
            continue
        critical.append(
            CriticalResidue(
                position=position,
                wt=str(item.get("wt", "") or ""),
                role=str(item.get("role", "") or ""),
                severity=_rating(item.get("severity"), SEVERITY_WORDS, label, problems),
                citation=str(item.get("citation", "") or ""),
            )
        )
    try:
        length = int(payload.get("length") or 0)
    except (TypeError, ValueError):
        problems.append(f"{gene}: length is not an integer")
        length = 0
    return ProteinRecord(
        gene=gene,
        uniprot=str(payload.get("uniprot", "") or ""),
        isoform=str(payload.get("isoform", "") or ""),
        length=length,
        domains=tuple(domains),
        regions=tuple(regions),
        critical_residues=tuple(critical),
        notes=tuple(str(note) for note in (payload.get("notes") or ())),
    )


def load(root: Path | str | None = None) -> ProteinKnowledge:
    """Every readable `<gene>.json` under `root`. An absent directory is not an error.

    `substitution_chemistry.json` is skipped: this module's chemistry comes from
    `chemistry.py`, where every number carries its citation and nothing can change
    under a run. A file that appears there is noted so its arrival is visible.
    """
    directory = Path(root) if root is not None else protein_dir()
    problems: list[str] = []
    records: dict[str, ProteinRecord] = {}
    if not directory.is_dir():
        return ProteinKnowledge(records={}, problems=(), root=str(directory))
    for path in sorted(directory.glob("*.json")):
        if path.stem == "substitution_chemistry":
            problems.append(
                "substitution_chemistry.json present; chemistry.py remains the source"
            )
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            problems.append(f"{path.name}: unreadable ({exc})")
            continue
        if not isinstance(payload, dict):
            problems.append(f"{path.name}: top level is not an object")
            continue
        gene = str(payload.get("gene") or path.stem).strip().upper()
        if gene in records:
            problems.append(f"{path.name}: gene {gene} already loaded; keeping the first")
            continue
        records[gene] = _record(gene, payload, problems)
    return ProteinKnowledge(
        records=records, problems=tuple(problems), root=str(directory)
    )


def zero_features() -> dict[str, float]:
    """The feature row for the ablation that switches protein context off."""
    return UNKNOWN_RESIDUE.features()
