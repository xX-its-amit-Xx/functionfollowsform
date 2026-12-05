"""Tests for the prediction engine's new parts. Run: uv run python tests/test_engine.py

Assert-and-print, no test framework, matching the two suites beside it. Exits non-zero
on the first failure.

What is checked: that the reference tables are the published ones, that the substitution
defect the brief named is actually fixed, that the protein reader degrades per gene and
reports every file it could not read, that a gene with no file cannot change any
ranking, that the weight vector is the documented one, and that `judge_variant` is the
only path a prediction can take.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mechanismbox import chemistry  # noqa: E402
from mechanismbox import dataset as ds  # noqa: E402
from mechanismbox import protein  # noqa: E402
from mechanismbox import splits  # noqa: E402
from mechanismbox.dataset import ARMS  # noqa: E402
from mechanismbox.engine import (  # noqa: E402
    ALL_CHANNELS,
    CHANNEL_WEIGHTS,
    Engine,
    EngineConfig,
    default_config,
    judge_variant,
)
from mechanismbox.run import build_view  # noqa: E402

TSV = Path(os.environ.get("MECHANISMBOX_TSV") or ROOT / "all_genes_mutation_hits.tsv")
# ADDED 2026-12-05 (D-283). This module reads TSV at IMPORT time, so when the file is absent
# pytest fails during COLLECTION and the whole suite reports an error rather than a skip. The
# file has never been in this repository - it is the Broad screen table that the project's own
# early STATE.md recorded as "Data access needed... (path, not in repo)". So these tests have
# been erroring since they were written, and running `pytest tests/test_route_bank.py` alone
# hid that for many ticks. Skipping with a stated reason is the honest state: the data is not
# mine to supply, and a skip says so where a collection error says only that something broke.
# Set MECHANISMBOX_TSV to the table's path to run these.
if not TSV.exists():  # noqa: E402
    import pytest  # noqa: E402
    pytest.skip(
        "needs the Broad screen table %s (set MECHANISMBOX_TSV); never present in this repo"
        % TSV.name, allow_module_level=True)

CHECKS = 0
TEMP = Path(tempfile.mkdtemp(prefix="engine-"))


def ok(label: str, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    print(f"  ok  {label}{(' - ' + detail) if detail else ''}")


def raises(label: str, fn, exception, *, contains: str = "") -> None:
    try:
        fn()
    except exception as exc:
        assert contains in str(exc), f"{label}: message {str(exc)!r} lacks {contains!r}"
        ok(label, f"raised: {str(exc)[:70]}")
        return
    raise AssertionError(f"{label}: expected {exception.__name__}, nothing raised")


# ------------------------------------------------------- reference chemistry

print("the reference tables are the published ones")
assert len(chemistry.BLOSUM62) == 400
for left in chemistry.RESIDUES:
    for right in chemistry.RESIDUES:
        assert chemistry.BLOSUM62[(left, right)] == chemistry.BLOSUM62[(right, left)]
ok("BLOSUM62 is a symmetric 20x20", "checked at import too, so a typo cannot load")

# Spot values from Henikoff & Henikoff 1992, chosen to cover the diagonal, the floor and
# the conservative off-diagonals. A transcription slip in 210 hand-entered integers is
# invisible without these.
for (left, right), expected in {
    ("W", "W"): 11, ("C", "C"): 9, ("H", "H"): 8, ("P", "P"): 7, ("A", "A"): 4,
    ("L", "P"): -3, ("L", "I"): 2, ("R", "K"): 2, ("D", "N"): 1, ("F", "Y"): 3,
    ("G", "S"): 0, ("C", "Y"): -2, ("W", "D"): -4, ("I", "V"): 3, ("A", "V"): 0,
}.items():
    found = chemistry.BLOSUM62[(left, right)]
    assert found == expected, f"BLOSUM62[{left}][{right}] is {found}, expected {expected}"
ok("fifteen published BLOSUM62 values", "diagonal, floor and conservative pairs")

assert chemistry.HYDROPATHY["I"] == 4.5 and chemistry.HYDROPATHY["R"] == -4.5
assert chemistry.VOLUME["G"] == 60.1 and chemistry.VOLUME["W"] == 227.8
assert chemistry.CHARGE["D"] == -1.0 and chemistry.CHARGE["K"] == 1.0
ok("Kyte-Doolittle, Zamyatnin and the pH 7 charges", "scale endpoints as published")

print("\nthe substitution defect the brief named is fixed")
to_proline = chemistry.substitution("L", "P")
to_isoleucine = chemistry.substitution("L", "I")
assert to_proline.proline_introduced and not to_isoleucine.proline_introduced
differences = [
    name
    for name in chemistry.FEATURE_NAMES
    if to_proline.features()[name] != to_isoleucine.features()[name]
]
assert len(differences) >= 4, differences
ok(
    "leucine to proline and leucine to isoleucine now differ",
    f"on {len(differences)} of {len(chemistry.FEATURE_NAMES)} features: {differences}",
)

assert chemistry.substitution("G", "S").glycine_lost
assert not chemistry.substitution("S", "G").glycine_lost
assert not chemistry.substitution("P", "P").proline_introduced
ok("glycine loss and proline introduction are directional", "G->S loses it, S->G does not")

raises(
    "a residue outside the standard twenty is refused",
    lambda: chemistry.substitution("L", "X"),
    KeyError,
    contains="standard residues",
)
assert set(chemistry.zero_features()) == set(chemistry.FEATURE_NAMES)
assert not any(chemistry.zero_features().values())
ok("the ablation's zero row covers every chemistry feature")

# -------------------------------------------------------- the protein reader

print("\nthe protein reader degrades per gene and reports what it could not read")
empty = protein.load(TEMP / "nothing-here")
assert empty.records == {} and empty.problems == ()
assert not empty.residue("BRCA1", 100).known
ok("an absent directory is not an error", "every residue comes back unknown")

one_gene = TEMP / "one-gene"
one_gene.mkdir()
(one_gene / "brca2.json").write_text(
    json.dumps(
        {
            "gene": "BRCA2",
            "length": 3418,
            "domains": [
                {"name": "wide", "start": 1, "end": 500, "fold": "structured", "tolerance": "medium"},
                {"name": "narrow", "start": 100, "end": 120, "fold": "disordered", "tolerance": "high"},
            ],
            "critical_residues": [{"position": 105, "wt": "C", "severity": "high"}],
        }
    )
)
(one_gene / "broken.json").write_text("{not json")
(one_gene / "listy.json").write_text("[1, 2, 3]")
knowledge = protein.load(one_gene)
assert sorted(knowledge.records) == ["BROKEN", "BRCA2"] or sorted(knowledge.records) == ["BRCA2"]
assert len(knowledge.problems) == 2, knowledge.problems
assert any("broken.json" in p for p in knowledge.problems)
assert any("listy.json" in p for p in knowledge.problems)
ok("a malformed file is reported, not raised", f"{len(knowledge.problems)} problems recorded")

assert knowledge.residue("BRCA2", 50).known
assert not knowledge.residue("BRCA1", 50).known
ok("one gene present, the other absent", "coverage is per gene, not per directory")

inner = knowledge.residue("BRCA2", 110)
assert inner.domain_name == "narrow", inner.domain_name
assert inner.tolerance == protein.TOLERANCE_WORDS["high"], inner.tolerance
outer = knowledge.residue("BRCA2", 300)
assert outer.domain_name == "wide" and outer.tolerance == protein.TOLERANCE_WORDS["medium"]
ok("the narrowest span covering a residue wins", "a region overrides the domain it sits in")

hot = knowledge.residue("BRCA2", 105)
assert hot.critical is not None and hot.critical.severity == protein.SEVERITY_WORDS["high"]
assert knowledge.residue("BRCA2", 106).critical is None
ok("a critical residue is found at its own position only")

bad = TEMP / "bad-ratings"
bad.mkdir()
(bad / "gene9.json").write_text(
    json.dumps(
        {
            "gene": "GENE9",
            "regions": [{"start": 1, "end": 9, "tolerance": "mildly_ok"}, {"start": 20, "end": 5}],
            "critical_residues": [{"position": 3, "severity": 7.5}, {"wt": "C"}],
        }
    )
)
ratings = protein.load(bad)
assert len(ratings.problems) == 4, ratings.problems
assert ratings.residue("GENE9", 3).tolerance is None
ok("an unrecognised rating becomes an honest unknown", f"{len(ratings.problems)} problems named")

unknown = protein.UNKNOWN_RESIDUE.features()
assert unknown["has_context"] == 0.0
assert unknown["intolerance"] == 0.5 and unknown["structured"] == 0.5
ok(
    "an unknown residue takes the midpoint, not zero",
    "zero would assert maximal intolerance, which no absent file can support",
)

# -------------------------------------------------------------- the engine

print("\nthe engine's weight vector is the documented one")
assert set(CHANNEL_WEIGHTS) == ALL_CHANNELS
expected = {
    "class": 0.45, "neighbourhood": 0.55, "glycine_out": 0.4, "blosum": 0.3,
    "intolerance": 0.3, "critical": 0.3,
}
assert default_config().weights == expected, default_config().weights
ok("the live weights are exactly the six the README lists", str(sorted(expected)))

zeroed = {
    name: weight
    for channel in CHANNEL_WEIGHTS.values()
    for name, weight in channel.items()
    if weight == 0.0
}
assert set(zeroed) == {"volume", "hydropathy", "charge", "proline_in", "structured", "has_context"}
ok("six features are listed at weight zero", "a measured null stays visible, " + str(sorted(zeroed)))

raises(
    "an unknown channel is refused",
    lambda: EngineConfig(channels=frozenset({"vibes"})),
    ValueError,
    contains="unknown channel",
)
raises(
    "an override naming no live feature is refused",
    lambda: EngineConfig(channels=frozenset({"class"}), overrides={"blosum": 1.0}),
    ValueError,
    contains="name no live feature",
)

DATA = ds.load(TSV)
SPLIT = splits.partition(DATA, seed=1)
VIEW = build_view(DATA, SPLIT)
FULL = Engine(VIEW, default_config())

print("\nproline is unreachable on this slice, so its weight could not have been earned")
assert all(v.alt != "P" for v in DATA.variants.values())
ok("no variant on this slice substitutes to proline", "a cytosine base editor cannot build one")

print("\nchannels that are off contribute zeros, so an ablation level is exact")
positional = Engine(VIEW, default_config(channels=frozenset({"neighbourhood"})))
row = positional._features(DATA.variants[SPLIT.sealed[0][0]])
assert row["neighbourhood"] != 0.0
assert all(row[name] == 0.0 for name in chemistry.FEATURE_NAMES)
assert "class" not in row
ok("the neighbourhood-only level carries one live feature", f"{len(row)} keys, one non-zero")

print("\na gene with no protein file cannot change any ranking")
no_files = Engine(VIEW, EngineConfig(channels=ALL_CHANNELS))
rows = [no_files._features(DATA.variants[v]) for v, _ in SPLIT.sealed]
for name in protein.FEATURE_NAMES:
    assert len({r[name] for r in rows}) == 1, name
ok(
    "with no protein knowledge every protein feature is constant",
    "a constant shifts the score and orders nothing, so the metric is untouched",
)

covered = {
    variant_id
    for variant_id, _ in SPLIT.sealed
    if FULL.residue_context(DATA.variants[variant_id]).known
}
sealed_variants = {variant_id for variant_id, _ in SPLIT.sealed}
ok(
    "protein coverage of the sealed set is reported, not assumed",
    f"{len(covered)} of {len(sealed_variants)} sealed variants have a file",
)

print("\njudge_variant is the only path a prediction can take")
variant_id, assay_id = SPLIT.sealed[0]
context = FULL.context(variant_id, assay_id)
prediction = judge_variant(context)
assert prediction.predicted_score == FULL.predict(variant_id, assay_id)
assert 0.0 <= prediction.disruption_probability <= 1.0
ok("Engine.predict is judge_variant of Engine.context", "one expression of the prediction")

assert context.weights == FULL.weights
assert set(context.features) >= set(chemistry.FEATURE_NAMES) | set(protein.FEATURE_NAMES)
assert context.substitution.ref == context.ref and context.substitution.alt == context.alt
ok(
    "the context carries every feature, including the zero-weighted ones",
    f"{len(context.features)} features, so an LLM judge is not limited to the dot product",
)

print("\nthe primary metric depends only on the per-variant ranking")
sample = sorted(sealed_variants)[:40]
order = sorted(sample, key=FULL.standardised)
for arm in ARMS:
    scores = [FULL.predict(v, arm) for v in order]
    assert scores == sorted(scores), arm
ok(
    "within every arm the prediction is monotone in the standardised estimate",
    "so the weight vector's overall scale is free, as the module claims",
)

print("\nthe held-out calibration is reported and uses only public anchors")
assert FULL.calibration.anchor_variants > 0
assert FULL.calibration.held_out_correlation is not None
assert set(FULL.calibration.weights) == set(FULL.weights)
ok(
    "the calibration reports its own held-out correlation",
    f"{FULL.calibration.anchor_variants} anchor variants, "
    f"rho {FULL.calibration.held_out_correlation:+.4f}, "
    f"residual sd {FULL.calibration.residual_sd:.3f}",
)

shutil.rmtree(TEMP, ignore_errors=True)
print(f"\n{CHECKS} checks passed.")
