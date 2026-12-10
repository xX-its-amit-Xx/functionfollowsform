"""Find every place a STRING constant is turned into a list of its own characters.

    python -P harness/check_shredded_strings.py          # exit 1 if any is found
    python -P harness/check_shredded_strings.py --all    # also list the safe cases it checked

WHY (D-566). At D-565 one line of an adapter - `list(bg.WHAT_IT_CANNOT_SAY)` - was found to have been
shipping the skill's own limits to an agent as **4,909 single-character entries**, because
`WHAT_IT_CANNOT_SAY` is a parenthesised run of implicitly concatenated string literals, not a tuple of
them, and `list()` of a string is a list of its characters. It survived for months for two reasons worth
stating: the output still LOOKED populated (a long list reads as thorough), and the self-test that should
have caught it used `"fragment" in <list>`, which tests element equality and was therefore unsatisfiable.

A defect that can hide for months behind plausible-looking output is a defect to look for everywhere, not
to fix once. **This is that sweep, and it is a guard rather than a one-off count**, so the next instance
fails a build instead of waiting to be noticed.

HOW IT WORKS, and what it deliberately does not do. It parses each tracked Python file with `ast` - no
imports, no execution, so a file that cannot run is still checked - collects every module-level name
assigned a string (including the implicit-concatenation form that caused this, and f-strings), then
reports any `list(NAME)`, `tuple(NAME)`, `set(NAME)`, `sorted(NAME)` or `[*NAME]` applied to one of them,
plus the same call applied to a string literal written inline. It also resolves `module.NAME` against the
other tracked files, which is what the real defect looked like: the string was defined in the skill and
shredded in its adapter, so a single-file check would have missed it.

**It cannot see a string that arrives at run time** - a function's return value, a dict lookup, a value
read from a file. Those are the cases this check cannot represent, and the companion test
`tests/test_caveat_fields.py` covers the one that matters most by exercising the real response: every
field whose name says it carries caveats must hold either a long string or a list of real sentences,
never characters.
"""
import ast
import collections
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHREDDERS = {"list", "tuple", "set", "sorted", "frozenset"}

# THE FIRST VERSION OF THIS GUARD CRIED WOLF 48 TIMES OUT OF 49, AND THAT IS PART OF THE RECORD.
# Splitting a string into characters is usually CORRECT and deliberate: `set("ACDEFGHIKLMNPQRSTVWY")`
# is how this project writes "the twenty amino acids", and `frozenset("DE")` is how it writes "the
# acidic ones". A guard that flags 48 right answers to find one wrong one trains its author to ignore
# it - which is D-328's lesson, and I committed it in the same tick as building the guard against the
# defect it was meant to catch.
#
# The distinction that separates the two is in the string's own content, not in its length: **an
# alphabet has no whitespace, and prose does.** A caveat, a sentence, a paragraph, a numbered list -
# anything meant to be READ - contains spaces, and shredding it is always a defect. So only strings
# containing whitespace are flagged, and the amino-acid alphabets pass silently, as they should.
# What this narrowing gives up, stated so it is not discovered later: a single long run-together
# token that is really prose would be missed, and so would a deliberate split of a spaced string.
def is_prose(text):
    return text is None or any(c.isspace() for c in str(text))


def tracked_py():
    out = subprocess.run(["git", "ls-files", "*.py"], cwd=ROOT, capture_output=True, text=True,
                         check=True)
    return [p for p in out.stdout.splitlines() if p.strip()]


def string_constants(tree):
    """Module-level names bound to a string, by any of the forms this project actually writes."""
    out = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        if not isinstance(target, ast.Name):
            continue
        v = node.value
        if isinstance(v, ast.Constant) and isinstance(v.value, str):
            out[target.id] = v.value
        elif isinstance(v, ast.JoinedStr):                       # an f-string
            out[target.id] = None
        elif isinstance(v, ast.BinOp) and isinstance(v.op, ast.Mod):
            if isinstance(v.left, ast.Constant) and isinstance(v.left.value, str):
                out[target.id] = None
    return out


def aliases(tree):
    """`import backbone_geometry as bg` -> {"bg": "backbone_geometry"}, and plain imports to themselves.

    WITHOUT THIS THE GUARD MISSED THE VERY DEFECT IT WAS WRITTEN FOR, and the mutation test is what
    showed it (D-566). The real line was `list(bg.WHAT_IT_CANNOT_SAY)` in an adapter that imports the
    skill as `bg`; the first version of this script resolved `module.NAME` by matching the OWNER NAME
    against file basenames, so `bg` matched no file and the hit was silently not reported. It caught
    the planted local form and missed the planted cross-module form - a guard that passes its own
    headline case and fails the historical one. **A guard is only as good as the shape of the defect
    you plant in it**, which is why both forms are now planted in `tests/test_shredded_strings.py`.
    """
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                base = a.name.split(".")[-1]
                out[a.asname or base] = base
        elif isinstance(node, ast.ImportFrom) and node.module:
            out.setdefault(node.module.split(".")[-1], node.module.split(".")[-1])
    return out


def main():
    files = tracked_py()
    per_file, trees = {}, {}
    for rel in files:
        p = os.path.join(ROOT, rel)
        try:
            tree = ast.parse(open(p, encoding="utf-8", errors="replace").read(), filename=rel)
        except SyntaxError:
            continue
        trees[rel] = tree
        per_file[rel] = string_constants(tree)

    # module basename -> its string constants, so `bg.WHAT_IT_CANNOT_SAY` resolves across files
    by_module = collections.defaultdict(dict)
    for rel, names in per_file.items():
        by_module[os.path.splitext(os.path.basename(rel))[0]].update(names)

    hits, checked = [], 0
    for rel, tree in trees.items():
        local = per_file.get(rel, {})
        alias = aliases(tree)        # D-566: so `bg.NAME` resolves to backbone_geometry.NAME
        for node in ast.walk(tree):
            # [*NAME] and (*NAME,) unpacking of a string shreds it just as thoroughly
            if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
                for elt in node.elts:
                    if isinstance(elt, ast.Starred) and isinstance(elt.value, ast.Name) \
                            and elt.value.id in local:
                        hits.append((rel, node.lineno, f"[*{elt.value.id}]", local[elt.value.id]))
                continue
            if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Name):
                continue
            if node.func.id not in SHREDDERS or len(node.args) != 1:
                continue
            arg = node.args[0]
            checked += 1
            if isinstance(arg, ast.Name) and arg.id in local and is_prose(local[arg.id]):
                hits.append((rel, node.lineno, f"{node.func.id}({arg.id})", local[arg.id]))
            elif isinstance(arg, ast.Attribute) and isinstance(arg.value, ast.Name):
                owner, attr = arg.value.id, arg.attr
                mod = alias.get(owner, owner)
                if attr in by_module.get(mod, {}) and is_prose(by_module[mod][attr]):
                    hits.append((rel, node.lineno, f"{node.func.id}({owner}.{attr})",
                                 by_module[mod][attr]))
            elif isinstance(arg, ast.Constant) and isinstance(arg.value, str) and is_prose(arg.value):
                hits.append((rel, node.lineno, f"{node.func.id}(<string literal>)", arg.value))

    print(f"  {len(trees)} tracked Python files parsed, {checked} sequence calls examined")
    print(f"  string constants found at module level: "
          f"{sum(len(v) for v in per_file.values())}")
    if "--all" in sys.argv:
        for rel, names in sorted(per_file.items()):
            if names:
                print(f"    {rel}: {', '.join(sorted(names))}")
    if not hits:
        print("\n  NO PROSE STRING IS SHREDDED INTO CHARACTERS by a list/tuple/set/sorted call or a star")
        print("  unpack, by this measure. What the measure cannot see: a string that arrives at run")
        print("  time, from a function, a dict or a file. tests/test_caveat_fields.py exercises the")
        print("  real adapter response for exactly that case.")
        return 0
    print()
    for rel, line, what, text in hits:
        n = "unknown length" if text is None else f"{len(text):,} characters"
        print(f"  SHREDDED STRING  {rel}:{line}  {what}  -> {n} become that many entries")
    print(f"\n  {len(hits)} found. A string turned into a list reads as a long, thorough list and is")
    print("  a pile of single characters. Wrap it in brackets, or split it on its own structure.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
