"""Say WHERE each structural annotation came from, and WHICH WAY its confidence number points.

    python -P harness/annotate_structure_source.py            # writes features/structure_source.csv
    python -P harness/annotate_structure_source.py --report   # counts only, writes nothing

WHY (D-564). Two of the three things the open experimental-coordinates item says must exist before that
path can be built are a **source discriminator** and a **direction-aware confidence field**. The third,
`structure_is_predicted`, exists in `features/residue_annotation.csv` and **carries no information**:
measured at D-563 it is the string `True` on all 3,145 usable rows of the three scored genes and blank
on all 1,248 unusable ones, so it distinguishes usable from unusable and nothing else. A field that is
constant wherever it is set cannot be "actually read".

THE DEFECT THIS PREVENTS, which is not hypothetical. A predicted model and an experimental structure
both put a number in the same column of the same file format, and **the two numbers point in opposite
directions**:

  * In an AlphaFold model the B-factor column holds **pLDDT**, where HIGHER IS BETTER. Read FULL from
    the model file itself on 2026-12-10 (`alphafold.ebi.ac.uk/files/AF-P21359-4-F1-model_v6.cif`, HTTP
    200, 1,530,765 bytes): its `_ma_qa_metric` loop declares two metrics, both named and typed `pLDDT`,
    one `global` and one `local`, with `_ma_qa_metric_global.metric_value 78.03` - so the scale is
    0-100, and this particular model scores 78.03 overall. Measured in the same file: the B-factor
    column over its 12,623 atoms runs 23.31 to 97.12, mean 83.71, which is pLDDT-shaped and not
    temperature-factor-shaped.
  * In an experimental structure the same column holds a **temperature factor**, in square angstroms,
    where LOWER IS BETTER - a measure of how much a modelled atom's position smears out.

So a naive `confidence >= 70` gate, which is the usual pLDDT rule of thumb, **silently rejects every
well-resolved experimental residue**, because a good crystallographic B-factor is around 10 to 30. The
item records exactly that: 0 of 18 experimental positions pass such a gate. A single column with no
scale attached is a trap, and the fix is to never store the number without its scale and its direction.

WHAT THIS WRITES. One row per annotated residue, with: `structure_source` (`predicted`, `experimental`,
or `none`), `confidence_kind` (`pLDDT`, `b_factor`, or empty), `confidence_value`, `confidence_better`
(`higher` or `lower`), and `usable_for_angles`. **Today every source resolves to `predicted` or `none`,
because no experimental coordinates are on disk** - and that is the honest state: this makes the
discriminator real and tested so the experimental path has somewhere to plug in, and it claims nothing
about data we do not have.

A NOTE ON THE CHANNEL, since the project's rules require it. `alphafold.ebi.ac.uk/robots.txt` reads
`Disallow: /api/` with `Allow: /`. The standing rule in the global instructions names AlphaFold
specifically as a case where a documented public interface is the channel the provider built for
programmatic access, so a handful of cached calls is not crawling; the model file read here is under
`/files/`, which robots does not disallow at all. Every response is cached under `research/` so nothing
is fetched twice, and the client name is generic.
"""
import collections
import csv
import io
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANN = os.path.join(ROOT, "features", "residue_annotation.csv")
OUT = os.path.join(ROOT, "features", "structure_source.csv")

# The two scales, kept in one place so a caller cannot pick up a number without its direction.
SCALES = {
    "pLDDT": {"better": "higher", "unit": "0-100 confidence", "good_from": 70.0},
    "b_factor": {"better": "lower", "unit": "square angstroms", "good_below": 30.0},
}
FIELDS = ["gene", "position", "ref_aa", "structure_source", "structure_entry", "confidence_kind",
          "confidence_value", "confidence_better", "usable_for_angles"]


def classify(row):
    """Derive the three fields from what the annotation row actually holds. No guessing.

    `structure_is_predicted` is deliberately NOT trusted as the discriminator - D-563 measured it as
    constant wherever set. The entry identifier is the evidence: an `AF-` accession is a prediction.
    """
    entry = (row.get("alphafold_entry") or "").strip()
    plddt = (row.get("plddt") or "").strip()
    has_angles = bool((row.get("phi_deg") or "").strip())

    if entry.startswith("AF-") and plddt:
        kind, value, src = "pLDDT", plddt, "predicted"
    elif entry and not entry.startswith("AF-") and (row.get("b_factor") or "").strip():
        # Reserved for the day experimental coordinates arrive: a non-AlphaFold entry with a
        # temperature factor. Nothing on disk reaches this branch today, and the counts say so.
        kind, value, src = "b_factor", (row.get("b_factor") or "").strip(), "experimental"
    else:
        kind, value, src = "", "", "none"

    return {
        "gene": row["gene"], "position": row["position"], "ref_aa": row.get("ref_aa", ""),
        "structure_source": src, "structure_entry": entry,
        "confidence_kind": kind, "confidence_value": value,
        "confidence_better": SCALES[kind]["better"] if kind else "",
        "usable_for_angles": "True" if has_angles else "False",
    }


def build():
    rows = list(csv.DictReader(io.open(ANN, encoding="utf-8", newline="")))
    return [classify(r) for r in rows]


def main():
    out = build()
    src = collections.Counter(r["structure_source"] for r in out)
    kind = collections.Counter(r["confidence_kind"] or "(none)" for r in out)
    ang = collections.Counter(r["usable_for_angles"] for r in out)
    print(f"  {len(out)} annotated residues")
    print(f"  source:          {dict(src)}")
    print(f"  confidence kind: {dict(kind)}")
    print(f"  backbone angles present: {dict(ang)}")
    print("  the direction of each scale, so no caller can compare across them:")
    for k, v in SCALES.items():
        print(f"    {k:9s} {v['unit']:20s} better = {v['better']}")
    if src["experimental"] == 0:
        print("  NO EXPERIMENTAL COORDINATES ARE ON DISK, so every row is `predicted` or `none`. That")
        print("  is the state, not a defect: the discriminator exists and is tested so the experimental")
        print("  path has somewhere to plug in, and it asserts nothing about data we do not hold.")
    if "--report" in sys.argv:
        return 0
    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"  wrote {os.path.relpath(OUT, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
