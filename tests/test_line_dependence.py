"""Locks the line-dependence measurement of D-452 to D-457 against silent change.

WHY THESE TESTS EXIST. Amit's stated end deliverable (D-451) asks for ground truths with provenance and
then "figures checked". A figure is not checked once; it is checked every time the data or the code
moves. Six published numbers came out of this measurement in one week, four of them as corrections to
earlier ones, so the failure mode is demonstrated rather than hypothetical.

WHAT IS ASSERTED, AND WHAT DELIBERATELY IS NOT. Exact counts are asserted where they are facts about
the data as it stands (739 opportunities, 234 disagreements). The CLAIMS are asserted as inequalities
and directions, because that is the form they were published in and the form that survives a legitimate
rebuild: EEF2 above PIK3CA at every threshold, the ordering spread below the replicate gap, the box's
noise constant below its own measured median. A test that pinned every float would fail on any honest
data update and would teach a reader nothing about which part was load-bearing.

The box's private files are not in this repository - `starter` is a submodule and `private/` holds the
held-out answers, which must never be committed to a remote shared with the people being evaluated
(D-229). So these skip when the files are absent, following tests/test_episode.py's pattern and D-283's
reason: a module that reads data at import time turns a missing file into a COLLECTION ERROR for the
whole suite rather than a skip, which hides the real state.
"""
import collections
import csv
import os
import statistics as stt
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PRIV = ROOT / "starter" / "sandboxes" / "ffff-val" / "private"
BY_LINE = PRIV / "lfc_by_line.csv"
BY_GUIDE = PRIV / "lfc_by_guide.csv"

if not (BY_LINE.exists() and BY_GUIDE.exists()):
    import pytest  # noqa: E402
    pytest.skip(
        "needs the validation box's private tables (%s); `private/` is never committed because the "
        "remote is shared with collaborators being evaluated" % PRIV.name,
        allow_module_level=True)

# The box's own published constants.
CUT = -0.8547
REPL = 0.2032
LINES = ("A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8")


def _load():
    by_line = collections.defaultdict(dict)
    with open(BY_LINE, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by_line[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"])][r["cell_line"]] = \
                float(r["lfc"])
    by_guide = collections.defaultdict(list)
    with open(BY_GUIDE, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by_guide[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"])].append(float(r["lfc"]))
    return by_line, by_guide


BY, GUIDES = _load()


def _opp(cut=CUT, gene=None):
    return {k: d for k, d in BY.items()
            if (gene is None or k[0] == gene) and any(v < cut for v in d.values())}


def _disagrees(d, cut=CUT, noise=REPL):
    return (min(d.values()) < cut - noise and max(d.values()) > cut + noise
            and len({v < cut for v in d.values()}) > 1)


def test_guide_coverage_is_even_across_lines():
    """Control 1 (D-452). Uneven coverage would make a change disagree for reasons of EVIDENCE
    rather than biology, and would invalidate every figure below."""
    counts = collections.defaultdict(set)
    with open(BY_LINE, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            counts[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"])].add(int(r["n_guides"]))
    uneven = [k for k, v in counts.items() if len(v) > 1]
    assert not uneven, f"{len(uneven)} changes have uneven guide coverage across lines"


def test_the_denominator_is_opportunities_not_all_changes():
    """D-454, the error that understated the headline fivefold. A change lethal in NO line cannot
    have a line-dependent call, so it does not belong in the denominator."""
    opp = _opp()
    disc = {k: d for k, d in opp.items() if _disagrees(d)}
    assert len(opp) == 739, f"opportunities moved: {len(opp)}"
    assert len(disc) == 234, f"disagreements moved: {len(disc)}"
    # the published pair: ~31.7% of opportunities, and ~6.7% if you wrongly use all changes
    assert 30.0 < 100 * len(disc) / len(opp) < 33.0
    assert 6.0 < 100 * len(disc) / len(BY) < 7.5
    assert len(opp) < len(BY), "every change is an opportunity - the control is meaningless"


def test_global_line_sensitivity_cannot_explain_the_result():
    """Control 2 (D-453). If one line were uniformly more sensitive it would produce line-dependent
    calls with no context effect. Two things must hold: the spread of per-line medians stays BELOW
    the replicate gap, and a large share of disagreements actively violate the ordering."""
    med = {l: stt.median([d[l] for d in BY.values()]) for l in LINES}
    order = sorted(LINES, key=lambda l: med[l])
    assert med[order[-1]] - med[order[0]] < REPL, \
        "the global line ordering is now larger than replicate noise; it could explain the result"
    rank = {l: i for i, l in enumerate(order)}
    disc = [d for d in _opp().values() if _disagrees(d)]
    viol = sum(1 for d in disc
               if any(rank[f] > rank[a]
                      for f in (l for l in LINES if d[l] < CUT - REPL)
                      for a in (l for l in LINES if d[l] > CUT + REPL)))
    assert viol == 105, f"ordering violators moved: {viol}"
    assert viol / len(disc) > 0.25, "too few violations survive a global-sensitivity explanation"


def test_eef2_is_more_line_dependent_than_pik3ca_at_every_threshold():
    """D-456, the control that took the headline back. The 9.8x ratio is a LOCAL MAXIMUM at the box's
    own cut, so the durable claim is the DIRECTION plus a 1.6-3.6x band elsewhere - not a figure."""
    ratios = {}
    for cut in (-0.5, -0.65, CUT, -1.0, -1.25, -1.5):
        rp = [d for d in _opp(cut, "PIK3CA").values() if _disagrees(d, cut=cut)]
        op = _opp(cut, "PIK3CA")
        re_ = [d for d in _opp(cut, "EEF2").values() if _disagrees(d, cut=cut)]
        oe = _opp(cut, "EEF2")
        pik = len(rp) / len(op)
        eef = len(re_) / len(oe)
        assert eef > pik, f"direction reversed at cut {cut}: EEF2 {eef:.3f} vs PIK3CA {pik:.3f}"
        ratios[cut] = eef / pik if pik else float("inf")
    # the box's own cut is where the contrast looks biggest; that is the point of the control
    assert ratios[CUT] == max(ratios.values()), \
        "the box's cut is no longer the maximum - re-read D-456 before trusting any ratio"
    others = [r for c, r in ratios.items() if c != CUT]
    assert max(others) < 5.0, f"the off-cut ratios are no longer in the published band: {others}"


def test_per_gene_noise_does_not_explain_the_contrast():
    """Control 5 (D-457), the one that nearly killed it. EEF2's measurements really ARE much noisier
    than PIK3CA's. Scoring each change against its OWN guide spread must leave EEF2 clearly ahead."""
    def spread(gene):
        s = [max(x) - min(x) for k, x in GUIDES.items() if k[0] == gene and len(x) >= 2]
        return stt.median(s)
    assert spread("EEF2") > 2 * spread("PIK3CA"), \
        "EEF2 is no longer much noisier than PIK3CA; the confound this test guards has changed"

    def rate_own(gene):
        o = _opp(gene=gene)
        hit = 0
        for k, d in o.items():
            g = GUIDES.get(k, [])
            noise = (max(g) - min(g)) / 2 if len(g) >= 2 else REPL
            if _disagrees(d, noise=noise):
                hit += 1
        return hit / len(o)
    pik, eef = rate_own("PIK3CA"), rate_own("EEF2")
    assert eef > 3 * pik, (
        f"under each change's own noise the contrast fell below 3x (EEF2 {eef:.3f}, "
        f"PIK3CA {pik:.3f}); the published claim was ~4x")


def test_the_box_understates_its_own_replicate_noise():
    """D-457, a defect of the box WE authored - in BACKLOG.md as Amit's call. The box publishes
    0.2032, measured from one line edited twice. Its own guide data say typical noise is larger, so
    every 'beyond replicate noise' test in the box uses too permissive a bar.

    This test asserts the DEFECT, deliberately. If someone corrects the constant it will fail, and
    the failure is the notification - with this docstring as the explanation."""
    s = sorted(max(x) - min(x) for x in GUIDES.values() if len(x) >= 2)
    assert len(s) == 671, f"changes with 2+ guides moved: {len(s)}"
    assert stt.median(s) > REPL, "the box's constant now matches its data - update BACKLOG.md"
    assert s[int(0.9 * len(s))] > 3 * REPL, "the noise tail is no longer far above the constant"
