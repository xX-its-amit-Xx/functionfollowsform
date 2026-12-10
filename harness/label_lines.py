"""The label cell lines, read from the box instead of trusted from memory.

WHY (D-553, closing D-319). The validation box DECLARES which cell lines its label is defined on:
`public.json` carries `label_cell_lines = [HAP1, MELJUSO, OVCAR8]`, and `cell_lines` adds the two
that are outside the label (A375, HA1E). D-319 asked whether our scorers restrict to the label lines
**by construction or by accident**, and the answer was: by accident. The three names are literals in
`measure_line_dependence.py` and `single_edit_control.py`, `score_skills_on_val.py` holds a
`DEFAULT_CELL_LINE` literal, and `label_cell_lines` was read by exactly one file in the repository -
`research/u34_build5.py`, where it is WRITTEN, not consumed. **No scorer read the box's own
declaration**, so if the box ever changed it, every scorer would carry on with the old three and
nothing would say so.

This module is the single place that reads it. `tests/test_label_lines.py` asserts that every literal
in the harness equals what the box declares, that the default single line is one of them, and that
neither non-label line appears in any scorer's label tuple - so the literals can no longer diverge
silently. Behaviour is unchanged on purpose: the point is to make a correct thing checked rather than
to change what runs.
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_BOX = os.path.join("starter", "sandboxes", "ffff-val")


def declared(box=DEFAULT_BOX):
    """(label_lines, all_lines) exactly as the box's public.json states them."""
    p = os.path.join(ROOT, box, "public.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    label = d.get("label_cell_lines")
    alll = d.get("cell_lines")
    if not label or not alll:
        raise KeyError(f"{box}/public.json does not declare label_cell_lines and cell_lines - "
                       f"nothing here may be assumed about which lines the label uses")
    return tuple(label), tuple(alll)


def non_label(box=DEFAULT_BOX):
    label, alll = declared(box)
    return tuple(x for x in alll if x not in label)


if __name__ == "__main__":
    lab, alll = declared()
    print(f"  label lines     {lab}")
    print(f"  all lines       {alll}")
    print(f"  outside label   {non_label()}")
