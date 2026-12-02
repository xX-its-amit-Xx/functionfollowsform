"""Derive the screen-to-canonical numbering map for a gene, the way D-085 did for the first three.

    python -P harness/derive_offset.py NF1 PELP1

WHY THIS MATTERS MORE FOR NF1 THAN FOR THE OTHERS. `score_vep_oracle.py` excludes four genes outright -
BRCA1, HNRNPU, NF1 and PELP1 - because their screen numbering follows a non-canonical isoform, and
asking VEP about canonical position 51 when our 51 is a different residue returns a confident wrong
answer. BRCA1 and HNRNPU were mapped in D-085 and released in tick 52, which took VEP from 509 scored
changes to 647. **NF1 is still excluded, and NF1 is one of the three genes the VALIDATION box is built
from.** So the external comparator is weakest exactly where skills are supposed to be validated.

THE METHOD, unchanged from D-085 because it is the one that worked. Fetch the canonical protein
sequence from Ensembl. For every measurable change of the gene, check whether the screen's own
reference amino acid matches the canonical residue at that position, and at that position shifted by
each candidate offset. The right map is the one that agrees on nearly every change; a wrong one agrees
at about the background rate of amino-acid coincidence, roughly one in twenty.

AND THE PIECEWISE PART, which is what made D-085 correct where a single global offset was not. BRCA1
needed `ours` below 1448 and `ours - 21` at or above it; HNRNPU needed `ours` below 208 and `ours + 19`
above. A single offset fitted to the whole protein scored worse than either piece, and reporting it
would have been a confident wrong answer of exactly the kind the exclusion exists to prevent. So this
searches for a junction as well as an offset, and reports the agreement of both the best global and the
best piecewise map, so the reader can see whether the extra parameter earned itself.

NOTHING IS WRITTEN unless agreement is high. A map that agrees on 70 per cent of changes is not a map,
it is a coincidence with a decimal point, and writing it would quietly corrupt every downstream join.
"""
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "research", "proto5_canonical_offsets.json")
SERVER = "https://rest.ensembl.org"
MIN_AGREE = 0.95


def get(path):
    req = urllib.request.Request(SERVER + path,
                                 headers={"Content-Type": "application/json",
                                          "User-Agent": "numbering-map/1.0"})
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())


def canonical(gene):
    g = get(f"/lookup/symbol/homo_sapiens/{gene}?expand=1")
    trs = [t for t in g.get("Transcript", []) if t.get("is_canonical")] or g.get("Transcript", [])[:1]
    if not trs:
        return None, None
    pid = (trs[0].get("Translation") or {}).get("id")
    if not pid:
        return None, None
    seq = get(f"/sequence/id/{pid}?type=protein").get("seq")
    return pid, seq


def main():
    genes = sys.argv[1:] or ["NF1"]
    import importlib.util
    spec = importlib.util.spec_from_file_location("ct", os.path.join(ROOT, "harness",
                                                                     "continuous_target.py"))
    ct = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ct)
    u = ct.universe()
    maps = json.load(open(OUT, encoding="utf-8")) if os.path.isfile(OUT) else {}

    for gene in genes:
        changes = [(c["position"], c["ref_aa"]) for c in u.values()
                   if c["gene"] == gene and c.get("ref_aa")]
        changes = sorted(set(changes))
        if not changes:
            print(f"{gene}: no measurable changes with a reference residue")
            continue
        pid, seq = canonical(gene)
        if not seq:
            print(f"{gene}: no canonical protein found")
            continue
        n = len(seq)
        print(f"\n{gene}: canonical {pid}, {n} aa, {len(changes)} distinct measured positions")

        def agree(off, junction=None, late=0):
            ok = 0
            for p, ref in changes:
                q = p + (late if (junction is not None and p >= junction) else off)
                if 1 <= q <= n and seq[q - 1] == ref:
                    ok += 1
            return ok

        best_global = max(((o, agree(o)) for o in range(-60, 61)), key=lambda kv: kv[1])
        go, ga = best_global
        print(f"  best single offset: {go:+d} agreeing on {ga}/{len(changes)} "
              f"({100 * ga / len(changes):.1f}%)")

        best = (ga, go, None, 0)
        positions = sorted({p for p, _ in changes})
        for j in positions:
            for late in range(-60, 61):
                if late == 0:
                    continue
                a = agree(0, j, late)
                if a > best[0]:
                    best = (a, 0, j, late)
        a, off, j, late = best
        if j is not None:
            print(f"  best piecewise:     ours below {j}, ours{late:+d} at or above, "
                  f"agreeing on {a}/{len(changes)} ({100 * a / len(changes):.1f}%)")
        share = a / len(changes)
        if share < MIN_AGREE:
            print(f"  NOT WRITTEN: {100 * share:.1f}% agreement is below the {100 * MIN_AGREE:.0f}% bar. "
                  f"A map this weak is a coincidence, not a mapping.")
            continue
        maps[gene] = {"protein": pid, "canonical_length": n,
                      "rule": (f"canonical = ours + 0 for positions < {j}, ours + {late} at or above {j}"
                               if j is not None else f"canonical = ours + {off}"),
                      "junction": j, "late_offset": late if j is not None else off,
                      "agreement": round(share, 4), "agrees": a, "tested": len(changes),
                      "derived": "2026-12-02 by harness/derive_offset.py, same method as D-085"}
        print(f"  WRITTEN: {maps[gene]['rule']}")
    json.dump(maps, open(OUT, "w", encoding="utf-8"), indent=1)
    print(f"\n{OUT} now covers: {', '.join(sorted(maps))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
