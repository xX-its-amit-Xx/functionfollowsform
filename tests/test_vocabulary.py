"""The published glossary must stay identical to the box's own vocabulary.

WHY (D-483). `dashboard/data/vocabulary.json` is the glossary substrate the dashboard spec requires and
the anchor set the deep-clickable spec needs. Its term NAMES are not ours - they come from the box's
`public.json`, and the tier-one list is drawn from the Monarch Initiative's DisMech table under CC-BY
4.0. So the file has two obligations a test can actually enforce: it must not invent a term the box does
not have, and it must not miss one the box does.

The failure this prevents is specific and has happened here before in another guise: the box gains or
renames a class, the glossary keeps the old list, and a reader is handed a vocabulary that no longer
matches the thing it describes. That is D-324's `tolerated`-rule divergence - two files, one truth, no
check - and D-474's renamed label key, where an audit searched for `fatal` after the box had moved to
`outcome` and found nothing while reporting clean.

These tests assert EQUALITY AND ORDER, not containment. Order matters because the box presents these as
menus an agent chooses from, and a glossary that silently reorders them misrepresents the source.

The explanations are ours and are deliberately NOT tested for content - a test cannot judge whether a
sentence teaches. What is tested is that every term HAS one, because an anchor with no explanation is
the "bluff" the deep-clickable spec forbids: it must render as "not yet explained", never as nothing.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VOCAB = ROOT / "dashboard" / "data" / "vocabulary.json"
BOX = ROOT / "starter" / "sandboxes" / "ffff-val" / "public.json"

if not (VOCAB.exists() and BOX.exists()):
    import pytest  # noqa: E402
    pytest.skip(
        "needs dashboard/data/vocabulary.json and the validation box's public.json; the box's generated "
        "files are not committed to the parent repo (starter/ is a submodule)",
        allow_module_level=True)

V = json.loads(VOCAB.read_text(encoding="utf-8"))
B = json.loads(BOX.read_text(encoding="utf-8"))


def test_tier_one_matches_the_box_exactly_and_in_order():
    assert list(V["tier1_consequence"]) == list(B["consequence_classes"]), (
        "the glossary's consequence classes differ from the box's. The box is the source of truth: "
        "update vocabulary.json, not this test.")


def test_tier_two_matches_the_box_exactly_and_in_order():
    assert list(V["tier2_mechanism"]) == list(B["mechanism_classes"]), (
        "the glossary's mechanism classes differ from the box's. The box is the source of truth.")


def test_every_term_has_a_plain_words_explanation():
    """An anchor with no explanation is the bluff deep-clickable.md forbids.

    UPDATED tick 498: this checked a `plain` field, which the restructure to kid/tldr/body replaced.
    It then failed for all fourteen terms - correctly, because I had changed the data's shape and left
    the assertion behind. Kept rather than deleted, and pointed at `kid`, because `kid` is the shallowest
    depth and therefore the level at which "never bluff" actually binds: it is what a newcomer meets
    first, and an empty one is a dead anchor however full the body is."""
    missing = [k for tier in ("tier1_consequence", "tier2_mechanism")
               for k, v in V[tier].items() if not (v.get("kid") or "").strip()]
    assert not missing, f"terms with no shallowest-depth explanation: {missing}"


def test_the_licence_and_its_attribution_are_recorded():
    """The tier-one names are CC-BY 4.0 from Monarch's DisMech. Attribution has to travel with any
    published page, so it has to be in the data rather than remembered by whoever renders it."""
    lic = V.get("_licence", "")
    assert "CC-BY 4.0" in lic, "the licence is not recorded in the data"
    assert "Monarch" in lic, "the attribution is not recorded in the data"


def test_the_file_says_it_is_not_an_answer_key():
    """The box states this explicitly and the distinction is load-bearing: a vocabulary of mechanism
    names is safe to publish; an answer key is not. D-475 is open precisely on that boundary."""
    assert "not an answer key" in json.dumps(V).lower()


def test_the_vocabulary_carries_no_held_out_values():
    """A glossary must not become a leak. No log fold change, no case id, no gene-and-position pair
    from the held-out set should appear in an explanation - and the explanations DO cite our findings,
    which is exactly why this needs checking rather than assuming."""
    blob = json.dumps(V)
    cases = json.loads((ROOT / "starter" / "sandboxes" / "ffff-val" / "private"
                        / "case_meta.json").read_text(encoding="utf-8"))["cases"] \
        if (ROOT / "starter" / "sandboxes" / "ffff-val" / "private" / "case_meta.json").exists() else {}
    leaked = [cid for cid in cases if cid in blob]
    assert not leaked, f"held-out case ids appear in the glossary: {leaked[:5]}"
    # held-out lfc values at the box's stored precision
    vals = {f"{c['lfc']:.4f}" for c in cases.values() if isinstance(c.get("lfc"), (int, float))}
    hits = sorted(v for v in vals if v in blob)
    assert not hits, f"held-out lfc values appear in the glossary: {hits[:5]}"


# --------------------------------------------------------------------- the three depths (D-486)
# ADDED tick 498, after reading router/specs/dashboard-spec.md's "Three depths, always" section in FULL
# rather than by heading. The spec sets hard limits, and a limit nothing measures is a suggestion:
#   kid   one sentence, <= 20 words, NO JARGON AT ALL
#   tldr  <= 60 words
#   body  blocks of <= 80 words each
# The glossary as first written (tick 494) had `plain` and `ours` and met none of this. That is the
# session's recurring failure in a new place: I grepped a spec's headings and built to what I assumed
# was under them.

KID_MAX, TLDR_MAX, BODY_MAX = 20, 60, 80

# "No jargon at all" needs a concrete list or it cannot be tested. This is the project's own technical
# vocabulary - the terms a newcomer would not have, including the five this page was caught using
# unexpanded at tick 496. A `kid` line containing any of these has failed its own audience.
JARGON = [
    "AAA-ATPase", "ATPase", "ATP", "codon", "allele", "paralogue", "isoform", "peroxisome",
    "proteasome", "ubiquitin", "ligase", "kinase", "missense", "haploid", "haploinsufficient",
    "dominant negative", "dominant_negative", "neomorphic", "hypomorphic", "degron", "substrate",
    "MCC", "AUROC", "IQR", "LFC", "VEP", "SIFT", "PolyPhen", "Spearman", "guide RNA", "base editor",
    "splice", "splicing", "exon", "transcript", "aggregate", "interactome", "compartment",
]

ALL_TERMS = {**V["tier1_consequence"], **V["tier2_mechanism"]}


def test_every_term_carries_all_three_depths():
    """The spec says EVERY node carries all three. A term with only a body is not shallow-readable."""
    missing = {k: [d for d in ("kid", "tldr", "body") if not v.get(d)]
               for k, v in ALL_TERMS.items() if any(not v.get(d) for d in ("kid", "tldr", "body"))}
    assert not missing, f"terms missing a depth: {missing}"


def test_kid_is_one_short_sentence():
    over = {k: len(v["kid"].split()) for k, v in ALL_TERMS.items()
            if len(v["kid"].split()) > KID_MAX}
    assert not over, f"kid lines over {KID_MAX} words: {over}"
    multi = {k: v["kid"] for k, v in ALL_TERMS.items() if v["kid"].count(".") > 1}
    assert not multi, f"kid must be ONE sentence: {list(multi)}"


def test_kid_contains_no_jargon_at_all():
    """The hardest requirement and the one most worth testing: the kid line is for someone who has
    never heard of this. A term of art in it defeats the entire depth."""
    hits = {}
    for k, v in ALL_TERMS.items():
        low = v["kid"].lower()
        found = [j for j in JARGON if j.lower() in low]
        if found:
            hits[k] = found
    assert not hits, f"jargon in a kid line, which is written for someone who has never heard of it: {hits}"


def test_tldr_and_body_respect_the_word_limits():
    over_t = {k: len(v["tldr"].split()) for k, v in ALL_TERMS.items()
              if len(v["tldr"].split()) > TLDR_MAX}
    assert not over_t, f"tldr over {TLDR_MAX} words: {over_t}"
    over_b = {k: max(len(b.split()) for b in v["body"]) for k, v in ALL_TERMS.items()
              if any(len(b.split()) > BODY_MAX for b in v["body"])}
    assert not over_b, f"body blocks over {BODY_MAX} words: {over_b}"


def test_every_term_has_connotation_and_context():
    """The spec's card is definition PLUS connotation (what it signals, and who uses it) PLUS context
    (why it matters here). Two of those are about the reader's situation, not the dictionary, and they
    are what stops a glossary being a word list."""
    missing = {k: [f for f in ("connotation", "context") if not (v.get(f) or "").strip()]
               for k, v in ALL_TERMS.items()
               if any(not (v.get(f) or "").strip() for f in ("connotation", "context"))}
    assert not missing, f"terms missing connotation or context: {missing}"
