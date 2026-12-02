"""Tests for the knowledge layer. Run: uv run python -I tests/test_knowledge.py

Assert-and-print, no test framework. Exits non-zero on the first failure.
"""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mechanismbox import knowledge as kn  # noqa: E402

CHECKS = 0


def ok(label: str, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    print(f"  ok  {label}{(' - ' + detail) if detail else ''}")


def raises(label: str, fn, *, contains: str = "") -> None:
    """Assert `fn` raises KnowledgeError, loudly, with a message that says why."""
    try:
        fn()
    except kn.KnowledgeError as exc:
        assert contains in str(exc), f"{label}: message {str(exc)!r} lacks {contains!r}"
        ok(label, f"raised: {str(exc)[:90]}")
        return
    raise AssertionError(f"{label}: expected KnowledgeError, nothing raised")


# ------------------------------------------------------------------ the prior set

print("prior files validate")
PRIORS = kn.load_priors()
assert PRIORS, "no priors loaded"
groups: dict[str, int] = {}
for p in PRIORS:
    groups[p.group] = groups.get(p.group, 0) + 1
ok("load_priors", f"{len(PRIORS)} priors in {len(groups)} groups: {groups}")

files = sorted(kn.priors_dir().glob("*.json"))
assert len(files) == len(groups), f"{len(files)} files but {len(groups)} groups"
ok("one file per group", ", ".join(f.name for f in files))

print("every prior carries an action and evidence")
for p in PRIORS:
    assert p.action.strip(), f"{p.id} has no action"
    assert p.evidence, f"{p.id} has no evidence"
    assert p.citation.strip(), f"{p.id} has no citation"
    assert p.scope.tags, f"{p.id} has no scope tags"
    assert p.scope.decisions, f"{p.id} names no decision"
    assert p.transferable.why.strip(), f"{p.id} does not say whether it transfers"
    for e in p.evidence:
        if e.kind is not kn.EvidenceKind.REASONED:
            assert e.value, f"{p.id}: cited evidence with no number"
        assert e.provenance.strip(), f"{p.id}: evidence with no provenance"
ok("action, evidence, citation, scope, transferability", f"all {len(PRIORS)} priors")

cited = sum(
    1 for p in PRIORS if any(e.kind is not kn.EvidenceKind.REASONED for e in p.evidence)
)
measured = sum(
    1
    for p in PRIORS
    if any(e.kind is kn.EvidenceKind.MEASURED_BY_US for e in p.evidence)
)
ok("provenance mix", f"{cited}/{len(PRIORS)} carry a cited number, {measured} carry one of ours")

print("ids are unique")
ids = [p.id for p in PRIORS]
assert len(set(ids)) == len(ids), f"duplicate ids: {sorted({i for i in ids if ids.count(i) > 1})}"
ok("ids unique", f"{len(ids)} ids")

print("every prior is reachable through select")
unreachable = []
for p in PRIORS:
    ctx = {"decision": p.scope.decisions[0].value, "tags": list(p.scope.tags)}
    if p not in kn.select(ctx):
        unreachable.append(p.id)
assert not unreachable, f"priors no context can retrieve: {unreachable}"
ok("no dead priors", f"all {len(PRIORS)} retrievable within the default cap of {kn.DEFAULT_LIMIT}")


def harness_contexts() -> list[kn.Context]:
    """Every context the two builders can produce from the sandbox's own signals.

    A prior that never reaches the cap for any of these is dead weight: the harness
    cannot describe a situation it applies to. The cut pass used this as its
    criterion, so it lives here as a lint rather than in a one-off script.
    """
    arms = [
        f"{editor}_{line}_{cond}"
        for editor in ("BE3", "wtCas9")
        for line in ("HT29", "MELJUSO")
        for cond in ("Dropout", "Cisplatin", "Hygromycin")
    ]
    consequences = [
        None, "missense_variant", "stop_gained", "splice_acceptor_variant", "synonymous_variant",
    ]
    out = []
    for arm in arms:
        for consequence in consequences:
            for significance in (None, "pathogenic"):
                for support in (0, 3, 14):
                    for credits in (9, 2):
                        out.append(kn.context_for_purchase(
                            assay_id=arm, consequence=consequence,
                            clinical_significance=significance,
                            cell_support=support, credits_remaining=credits,
                        ))
            for fate in ("died", "unchanged", "grew_better"):
                for z in (None, 1.5, 5.0):
                    out.append(kn.context_for_observation(
                        assay_id=arm, fate=fate, z=z, consequence=consequence
                    ))
    return out


HARNESS = harness_contexts()
reached = {p.id for ctx in HARNESS for p in kn.select(ctx)}
starved = sorted({p.id for p in PRIORS} - reached)
assert not starved, (
    f"priors the harness can never surface within the cap: {starved}. "
    "Either widen a context builder so the sandbox can describe the situation, or cut the prior."
)
ok("every prior reaches a real decision", f"{len(PRIORS)} priors over {len(HARNESS)} harness contexts")


# --------------------------------------------------------------------- select cap

print("select respects its cap")
wide = {
    "decision": "choose_experiment",
    "tags": sorted(kn.known_tags(PRIORS)),  # every tag at once: maximal candidate pool
}
assert len(kn.select(wide)) == kn.DEFAULT_LIMIT, "default cap not applied"
ok("default cap", f"{len(kn.select(wide))} == DEFAULT_LIMIT {kn.DEFAULT_LIMIT}")

for limit in (1, 3, kn.HARD_CAP):
    got = kn.select(wide, limit)
    assert len(got) == limit, f"limit {limit} returned {len(got)}"
ok("explicit limits honoured", f"1, 3 and HARD_CAP {kn.HARD_CAP}")

raises("limit above HARD_CAP refused", lambda: kn.select(wide, kn.HARD_CAP + 1), contains="limit must be")
raises("limit of zero refused", lambda: kn.select(wide, 0), contains="limit must be")

narrow = kn.select({"tags": ["expression"]})  # one rare tag, no decision to broaden it
assert 0 < len(narrow) < kn.DEFAULT_LIMIT, f"a narrow context returned {len(narrow)}"
assert any(p.id == "BP-target-expression" for p in narrow), "the matching prior was not returned"
ok("cap is an upper bound, not a quota", f"one rare tag returned {len(narrow)}: {[p.id for p in narrow]}")

print("select is deterministic and ranked")
assert kn.select(wide) == kn.select(wide), "select is not deterministic"
ok("deterministic", "same context, same list")

print("select returns different sets for different contexts")
a = kn.select({"decision": "choose_experiment", "tags": ["budget_spend", "saturation"]})
b = kn.select({"decision": "interpret_observation", "tags": ["null_result", "depletion"]})
c = kn.select({"decision": "report_conclusion", "tags": ["structure", "drug_resistance"]})
assert [p.id for p in a] != [p.id for p in b], "purchase and interpretation contexts agree"
assert [p.id for p in a] != [p.id for p in c], "purchase and reporting contexts agree"
assert [p.id for p in b] != [p.id for p in c], "interpretation and reporting contexts agree"
ok("context changes the set", f"spend={[p.id for p in a][:2]} read={[p.id for p in b][:2]} report={[p.id for p in c][:2]}")

overlap = {p.id for p in a} & {p.id for p in b}
ok("some priors hold across contexts", f"{len(overlap)} shared, including the `always` ones: {sorted(overlap)[:2]}")

empty = kn.select({})
assert empty, "an empty context should still return the unconditional priors"
assert all(p.always for p in empty), "an empty context returned a scoped prior"
ok("empty context", f"{len(empty)} unconditional prior(s): {[p.id for p in empty]}")

raises(
    "unknown context tag refused",
    lambda: kn.select({"tags": ["pathogenic_is_good"]}),
    contains="unknown context tag",
)


# ------------------------------------------------------------------------- render

print("render stays inside its stated budget")
text = kn.render(kn.select(wide))
assert len(text) <= kn.RENDER_CHAR_BUDGET, f"{len(text)} chars > budget {kn.RENDER_CHAR_BUDGET}"
assert kn.token_estimate(text) <= kn.RENDER_TOKEN_BUDGET, "token estimate over budget"
ok(
    "default selection",
    f"{len(text)} chars, ~{kn.token_estimate(text)} tokens (budget {kn.RENDER_CHAR_BUDGET} / ~{kn.RENDER_TOKEN_BUDGET})",
)

flood = kn.render(PRIORS)  # hand it everything, bypassing the cap
assert len(flood) <= kn.RENDER_CHAR_BUDGET, f"render did not enforce its own budget: {len(flood)} chars"
assert "omitted to stay inside the context budget" in flood, "render dropped priors silently"
ok("budget enforced on an oversized list", f"{len(PRIORS)} priors in -> {len(flood)} chars out, with a note")

for prior in kn.select(wide):
    assert prior.claim in text and prior.action in text, f"{prior.id} rendered without claim or action"
    assert prior.id in text, f"{prior.id} rendered without its id"
ok("every rendered claim carries its action", f"{kn.DEFAULT_LIMIT} priors")

assert kn.render([]) == "PRIORS: none in scope.", "empty render is not explicit"
ok("empty render is explicit", kn.render([]))


# ------------------------------------------------------- the one-line policy calls

print("the entry points a policy would call")
spend = kn.context_for_purchase(
    assay_id="BE3_HT29_Cisplatin", consequence="missense_variant",
    clinical_significance="pathogenic", cell_support=14, credits_remaining=2,
)
assert "base_editor_arm" in spend.tags and "drug_arm" in spend.tags
assert "missense" in spend.tags and "clinvar_label" in spend.tags
assert "saturation" in spend.tags and "low_budget" in spend.tags
ok("context_for_purchase", f"tags {sorted(spend.tags)}")

read = kn.context_for_observation(assay_id="wtCas9_HT29_Dropout", fate="unchanged", z=0.4)
assert "knockout_arm" in read.tags and "untreated_arm" in read.tags
assert "null_result" in read.tags and "intermediate_effect" in read.tags
ok("context_for_observation", f"tags {sorted(read.tags)}")

for label, ctx in (("purchase", spend), ("observation", read)):
    out = kn.brief(ctx)
    assert out.startswith("PRIORS"), f"{label} brief is not prompt text"
    assert len(out) <= kn.RENDER_CHAR_BUDGET
    ok(f"brief({label})", f"{len(out)} chars, ~{kn.token_estimate(out)} tokens")

assert kn.brief(spend) != kn.brief(read), "spend and read briefs are identical"
ok("the two briefs differ", "a purchase and a reveal get different priors")

costs = sorted(len(kn.brief(ctx)) for ctx in HARNESS)
assert costs[-1] <= kn.RENDER_CHAR_BUDGET, f"worst harness context cost {costs[-1]} chars"
ok(
    "cost over every harness context",
    f"{costs[0]}-{costs[-1]} chars (median {costs[len(costs) // 2]}), "
    f"~{kn.token_estimate('x' * costs[0])}-{kn.token_estimate('x' * costs[-1])} tokens, n={len(costs)}",
)


# ------------------------------------------------------- malformed files fail loudly

print("a malformed prior file fails loudly")
good = json.loads((kn.priors_dir() / "biological_priors.json").read_text())


def with_dir(name: str, payload, *, filename: str | None = None):
    """Write one prior file into a fresh directory and return a loader thunk."""
    tmp = Path(tempfile.mkdtemp(prefix=f"priors-{name}-"))
    target = tmp / (filename or "biological_priors.json")
    target.write_text(payload if isinstance(payload, str) else json.dumps(payload))
    return tmp, (lambda: kn.load_priors(tmp))


_, load = with_dir("badjson", "{not json at all")
raises("unparseable JSON", load, contains="unreadable prior file")

broken = json.loads(json.dumps(good))
broken["priors"][0].pop("action")
_, load = with_dir("noaction", broken)
raises("prior with no action", load, contains="invalid prior file")

broken = json.loads(json.dumps(good))
broken["priors"][0]["evidence"] = []
_, load = with_dir("noevidence", broken)
raises("prior with no evidence", load, contains="invalid prior file")

broken = json.loads(json.dumps(good))
broken["priors"][1] = json.loads(json.dumps(broken["priors"][0]))
_, load = with_dir("dupid", broken)
raises("duplicate id inside one file", load, contains="duplicate prior id")

broken = json.loads(json.dumps(good))
for e in broken["priors"][0]["evidence"]:
    e["kind"] = "reasoned"
    e["value"] = None
broken["priors"][0]["confidence"] = "high"
_, load = with_dir("dressedup", broken)
raises("all-reasoned evidence claiming high confidence", load, contains="high confidence")

broken = json.loads(json.dumps(good))
broken["priors"][0]["evidence"][0]["value"] = ""
_, load = with_dir("uncited", broken)
raises("cited evidence with no number", load, contains="must carry its number")

broken = json.loads(json.dumps(good))
broken["schema_version"] = "99"
_, load = with_dir("schema", broken)
raises("unknown schema version", load, contains="invalid prior file")

_, load = with_dir("misnamed", good, filename="not_the_group.json")
raises("file not named after its group", load, contains="name the file after the group")

broken = json.loads(json.dumps(good))
broken["priors"][0]["claim"] = "no terminal period and\na newline"
_, load = with_dir("prose", broken)
raises("claim that is not one sentence", load, contains="invalid prior file")

broken = json.loads(json.dumps(good))
broken["priors"] = []
_, load = with_dir("emptygroup", broken)
raises("group with no priors", load, contains="invalid prior file")

empty_dir = Path(tempfile.mkdtemp(prefix="priors-empty-"))
raises("directory with no prior files", lambda: kn.load_priors(empty_dir), contains="no *.json")
raises(
    "missing directory",
    lambda: kn.load_priors(empty_dir / "nope"),
    contains="no prior directory",
)
shutil.rmtree(empty_dir, ignore_errors=True)

# ------------------------------------------- the three defects this round repaired

print("\narm ids parse in both shapes, so no call site has to translate one")
# `<editor>_<cell_line>_<condition>`, which the parser always read, and
# `<cell_line>_<editor>`, which is the Hanna screens' own form and used to yield no
# tags at all. A drug arm names its drug, so an id with no condition token is untreated.
assert kn._arm_tags("BE3_HT29_Cisplatin") == ["base_editor_arm", "drug_arm"]
assert kn._arm_tags("A375_BE3") == ["base_editor_arm", "untreated_arm"]
assert kn._arm_tags("be3_a375_untreated") == kn._arm_tags("A375_BE3")
ok(
    "both arm-id shapes give the same tags",
    "A375_BE3 now reads the same as the translated be3_a375_untreated",
)

assert kn._arm_tags("wtCas9_HT29_Dropout") == ["knockout_arm", "untreated_arm"]
assert kn._arm_tags("HAP1_wtCas9") == ["knockout_arm", "untreated_arm"]
assert kn._arm_tags("A375_BE4") == ["base_editor_arm", "untreated_arm"]
ok("a nuclease arm is a knockout arm in either shape", "wtCas9 and dCas9 both match")

# The length bound on the editor pattern is what keeps an ordinary word that happens to
# begin with "be" from being read as a base editor.
assert kn._arm_tags("MELJUSO_Bexarotene") == []
assert kn._arm_tags("HT29_Belinostat") == []
ok("a drug or cell line beginning with be is not an editor", "no tags rather than wrong tags")

print("\nSATURATED_SUPPORT is reachable through the call the module documents")
assert kn.SATURATED_SUPPORT <= 6, kn.SATURATED_SUPPORT
# `cell_support` counts observations of one variant, and a variant is measured in at
# most one arm per screen, so six on this panel. The threshold was 10.
saturated = kn.context_for_purchase(assay_id="A375_BE3", cell_support=6)
assert "saturation" in saturated.tags, saturated.tags
assert "saturation" not in kn.context_for_purchase(assay_id="A375_BE3", cell_support=5).tags
ok(
    f"a fully observed variant reaches saturation at {kn.SATURATED_SUPPORT}",
    "six arms is the ceiling, so the old threshold of 10 could never fire",
)
starved = kn.context_for_purchase(assay_id="A375_BE3", cell_support=0)
assert "controls" in starved.tags and "threshold" in starved.tags
ok("and zero support still reads as controls and threshold")

print("\ncross_arm is emitted, so the cross-arm priors can be selected")
arm_choice = kn.context_for_purchase(
    assay_id="A375_BE3", consequence="missense_variant", cell_support=0,
    credits_remaining=9, arms_available=6,
)
assert "cross_arm" in arm_choice.tags, arm_choice.tags
assert "cross_arm" not in kn.context_for_purchase(
    assay_id="A375_BE3", arms_available=1
).tags
ok("more than one arm on the menu makes the purchase a cross-arm choice")

selected = {prior.id for prior in kn.select(arm_choice)}
assert "MA-arm-reliability" in selected, sorted(selected)
ok(
    "MA-arm-reliability is selectable from a purchase context",
    "its tags are replicate_noise, drug_arm, cross_arm and budget_spend, and this "
    "slice has no drug arm, so cross_arm was the only reachable one",
)

# This slice's own contexts, as policies.py builds them. Which priors reach the agent is
# a fact worth pinning: a prior that silently stops being reachable is the failure this
# file exists to catch.
SLICE = [
    kn.context_for_purchase(
        assay_id=arm, consequence="missense_variant", cell_support=support,
        credits_remaining=credits, arms_available=6,
    )
    for arm in ("A375_BE3", "HA1E_BE3", "HAP1_BE3", "MELJUSO_BE3", "OVCAR8_BE3", "A375_BE4")
    for support in (0, 3, 6, 50)
    for credits in (10, 9, 2)
] + [
    kn.context_for_observation(assay_id=arm, fate=fate, z=z, consequence="missense_variant")
    for arm in ("A375_BE3", "A375_BE4")
    for fate in ("died", "unchanged", "grew_better")
    for z in (None, -0.4, -2.5, -5.0)
]

# Every prior is relevant to at least one of this slice's decisions, because `_relevant`
# matches on the decision as well as on the tags and every scope lists a decision this
# slice makes. So after the two fixes above there is no prior this slice *cannot* reach:
# the ones that do not arrive lose the ranking contest, which is what `select` is for.
relevant = {
    prior.id for prior in PRIORS for ctx in SLICE if kn._relevant(prior, ctx)
}
assert relevant == {prior.id for prior in PRIORS}, sorted(
    {prior.id for prior in PRIORS} - relevant
)
ok(
    "no prior is out of scope for this slice",
    f"all {len(PRIORS)} pass the drop filter on at least one context",
)

reached = {prior.id for ctx in SLICE for prior in kn.select(ctx)}
widened = {prior.id for ctx in SLICE for prior in kn.select(ctx, kn.HARD_CAP)}

# These lose the top-DEFAULT_LIMIT contest because none of the tags they are scoped by
# is something this slice can emit: it is six untreated base-editor dropout arms of
# missense variants, with no drug arm, no nuclease counterscreen, no replicate guides,
# no ClinVar label and no structural annotation in the context. Each therefore matches
# on the decision alone, worth DECISION_WEIGHT, and loses to priors matching two to four
# tags at TAG_WEIGHT each. That is the cap working, not a bug.
CAPPED_OUT = {
    "BP-background-genotype",  # background_genotype, cross_cell_line, drug_arm, pathway
    "BP-interface-sign-unpredictable",  # structure, domain_annotation, drug_resistance
    "BP-pathway-membership",  # pathway, drug_arm, domain_annotation
    "BP-resistance-sits-in-the-pocket",  # drug_resistance, gain_of_function
    "ES-knockout-counterscreen",  # knockout_arm, gain_of_function, splice
    "ES-second-guide-is-redundant",  # replicate_noise, attribution
    "MA-zero-can-mean-unannotated",  # clinvar_label, attribution
}
assert {prior.id for prior in PRIORS} - reached == CAPPED_OUT, sorted(
    ({prior.id for prior in PRIORS} - reached) ^ CAPPED_OUT
)
ok(
    f"{len(reached)} of {len(PRIORS)} priors reach the agent at the cap of {kn.DEFAULT_LIMIT}",
    f"the other {len(CAPPED_OUT)} are in scope but out-ranked, not unreachable",
)

assert len(widened - reached) == 5, sorted(widened - reached)
ok(
    "five of the seven arrive if the cap is raised to HARD_CAP",
    f"{sorted(widened - reached)}",
)

# A located gap this round did not close, recorded so it is not rediscovered: the panel
# spans five cell lines, so a purchase choosing between arms is also choosing between
# cell lines, yet no context emits `cross_cell_line`. Emitting it would re-rank rather
# than add, because the cap is the binding constraint, so it is left alone deliberately.
emitted = {tag for ctx in SLICE for tag in ctx.tags}
assert "cross_arm" in emitted and "cross_cell_line" not in emitted
ok(
    "cross_cell_line is still not emitted, and that is a known gap",
    "the five cell lines are a cross-cell-line choice; the cap, not the tag, binds",
)

print(f"\n{CHECKS} checks passed.")
