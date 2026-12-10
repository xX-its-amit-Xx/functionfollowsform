"""A prose string must never be turned into a list of its own characters.

WHY (D-565, D-566). One line of an adapter - `list(bg.WHAT_IT_CANNOT_SAY)` - shipped the skill's own
limits to an agent as 4,909 single-character entries for months, because that constant is a string and
`list()` of a string is a list of its characters. The output still looked populated, and the self-test
that should have caught it used `"fragment" in <list>`, which tests element equality and could never
pass. These tests hold both halves: the static sweep, and the real response.

The planted cases matter more than the clean run. The first version of the guard **caught the local form
and missed the cross-module one** - which is the form that actually shipped - because it resolved
`module.NAME` by matching the owner name against file basenames and the adapter imports the skill as
`bg`. A guard is only as good as the shape of the defect you plant in it, so both shapes are planted.
"""
import ast
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "harness"))
sys.path.insert(0, os.path.join(ROOT, "aiscientist", "skills"))
import check_shredded_strings as G

LOCAL = '''
CAVEAT = (
 "1. A long prose caveat with spaces, which is what makes it prose. "
 "2. A second numbered caveat."
)
shredded = list(CAVEAT)
'''
CROSS = '''
import backbone_geometry as bg
shredded = list(bg.WHAT_IT_CANNOT_SAY)
'''
ALPHABET = '''
AA = "ACDEFGHIKLMNPQRSTVWY"
twenty = set(AA)
acidic = frozenset("DE")
'''


def test_the_repository_has_no_shredded_prose():
    r = subprocess.run([sys.executable, "-P", os.path.join("harness", "check_shredded_strings.py")],
                       cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-2000:]


def test_a_local_prose_constant_is_caught():
    consts = G.string_constants(ast.parse(LOCAL))
    assert "CAVEAT" in consts and G.is_prose(consts["CAVEAT"])


def test_the_cross_module_form_resolves_through_its_import_alias():
    """The form that actually shipped. `bg` must resolve to `backbone_geometry`."""
    tree = ast.parse(CROSS)
    assert G.aliases(tree).get("bg") == "backbone_geometry"


def test_an_amino_acid_alphabet_is_not_flagged():
    """The guard cried wolf 48 times out of 49 before this distinction existed.

    Splitting an alphabet into characters is how this project writes "the twenty amino acids". A guard
    that flags 48 correct lines to find one wrong one trains its reader to ignore it.
    """
    consts = G.string_constants(ast.parse(ALPHABET))
    assert not G.is_prose(consts["AA"]), "an alphabet has no whitespace and must pass"
    assert G.is_prose("1. a caveat with spaces"), "prose has whitespace and must fail"


def test_the_adapter_ships_caveats_as_sentences_not_characters():
    """The dynamic half: what the static sweep cannot see is what reaches the agent."""
    import importlib.util
    path = os.path.join(ROOT, "aiscientist", "skills", "adapters", "backbone_geometry_adapter.py")
    spec = importlib.util.spec_from_file_location("bg_adapter", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    import backbone_geometry as bg

    caveats = mod._numbered(bg.WHAT_IT_CANNOT_SAY)
    assert len(caveats) < 100, f"{len(caveats)} entries is a shredded string, not a caveat list"
    assert all(len(c) > 20 for c in caveats), "a caveat shorter than 20 characters is a fragment"
    joined = " ".join(caveats)
    assert "PREDICTED" in joined and "0 of 19,578" in joined, "the caveat text itself went missing"
