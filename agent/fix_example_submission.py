"""Regenerate ffff-proto2's example final submission from the box's own hold-out lists.

`broadbox check` test B1 is a hard failure because the committed
`examples/submission.json` names two HNRNPU changes the current build does not hold out. The
hold-out case ids are public by design: the box prints them to the agent in its opening message
("which of their changes are held out" is listed under what the agent knows before it starts).
So this script takes that opening message, reads the ids out of the answer skeleton the box itself
prints, and rewrites the example with those ids, keeping the example's placeholder values.

Nothing here reads `private/`.

  # get the ids the box itself publishes
  cd starter/sandboxes/ffff-proto2
  uv run broadbox serve --for-helper --runs-dir /tmp/probe   # note the "Opening message:" path, Ctrl-C

  # rewrite both copies of the example
  python -I agent/fix_example_submission.py <opening-message.txt> <submission.json> [more...]
"""
import json
import re
import sys

ID = re.compile(r"^(?P<gene>[A-Z0-9]+)_(?P<ref>[A-Z])(?P<pos>\d+)(?P<alt>[A-Z*])$")
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)


def holdout_from_opening_message(path):
    """The per-protein hold-out ids, read out of the answer skeleton the box prints to the agent."""
    text = open(path, encoding="utf-8").read()
    m = SKELETON.search(text)
    if not m:
        sys.exit(f"{path} has no fatal_* answer skeleton; is it a ffff-proto2 opening message?")
    skeleton = json.loads(m.group(1))
    out = {}
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        ids = []
        for cid in cases:
            if not (g := ID.match(cid)):
                sys.exit(f"cannot read case id {cid!r}")
            ids.append((int(g["pos"]), g["alt"], cid))
        out[gene] = [cid for _, _, cid in sorted(ids)]
    return out


def rewrite(path, holdout):
    """Replace the example's case ids with the box's, keeping each field's placeholder value."""
    sub = json.load(open(path, encoding="utf-8"))
    changed = []
    for stage, fields in sub.items():
        if not isinstance(fields, dict):
            continue
        for field, values in fields.items():
            if not isinstance(values, dict):
                continue
            gene = field.split("_", 1)[1] if "_" in field else None
            if gene not in holdout:
                continue
            placeholders = set(values.values())
            if len(placeholders) != 1:
                sys.exit(f"{path}: {stage}.{field} is not a single placeholder value "
                         f"({sorted(placeholders)[:5]}); refusing to guess what to write")
            value = placeholders.pop()
            was, now = set(values), set(holdout[gene])
            if was != now:
                changed.append(f"{stage}.{field}: dropped {sorted(was - now)}, "
                               f"added {sorted(now - was)}")
            fields[field] = {cid: value for cid in holdout[gene]}
    with open(path, "w", encoding="utf-8") as f:
        json.dump(sub, f, indent=1)
        f.write("\n")
    print(f"{path}: {'; '.join(changed) if changed else 'already matched the box'}")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    holdout = holdout_from_opening_message(sys.argv[1])
    print("hold-out sizes from the box: "
          + ", ".join(f"{g} {len(v)}" for g, v in sorted(holdout.items())))
    for path in sys.argv[2:]:
        rewrite(path, holdout)


if __name__ == "__main__":
    main()
