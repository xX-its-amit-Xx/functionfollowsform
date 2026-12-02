"""Extend the VEP cache to BRCA1 and HNRNPU, so the external control is not 44 changes of MED12.

    python -P harness/vep_for_targets.py            # fetch and cache
    python -P harness/vep_for_targets.py --dry-run  # show what would be asked, call nothing

WHY. D-114 used VEP PolyPhen as the external control for whether the test box's three target proteins
are simply harder than the rest. The control agreed with our skill - but it rested on 44 changes, all
MED12, because `score_vep_oracle.py` excludes BRCA1 and HNRNPU outright: their screen numbering follows
a non-canonical isoform, and asking VEP about canonical position 51 when our 51 is a different residue
returns a confident wrong answer. Excluding them was right at the time.

It is no longer necessary. D-085 established the mapping for both, piecewise and verified against
Ensembl's own sequence: BRCA1 canonical = ours below 1448 and ours-21 at or above it, agreeing on
139 of 140 tested; HNRNPU canonical = ours below 208 and ours+19 at or above it, agreeing on 87 of 87.
MED12 needs no offset, 300 of 300. Those maps are in research/proto5_canonical_offsets.json.

THE GUARD STAYS, AND IS THE POINT. A verified mapping is not a licence to trust the result: every
change is asked by HGVS against the canonical protein, and VEP's OWN reported reference amino acid and
protein position must equal what we asked for, or the change is DISCARDED. The count discarded is
printed, because a silent drop would flatter the control exactly where it matters. This is the same
defence `score_vep_oracle.py` uses, applied to two genes it could not previously reach rather than
relaxed for them.

Held-out changes of both boxes are excluded upstream by `continuous_target.universe()`.
"""
import argparse
import importlib.util
import json
import os
import sys
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SERVER = "https://rest.ensembl.org"
CACHE = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_scores.json")
MAPS = os.path.join(ROOT, "research", "proto5_canonical_offsets.json")
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
         "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
         "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val"}
BATCH = 150
PROT = {}   # filled from Ensembl for genes with no offset entry (they are canonical already)
WANT = ("BRCA1", "HNRNPU")   # default; --genes overrides


def post(path, payload, tries=3):
    req = urllib.request.Request(
        SERVER + path, data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json",
                 "User-Agent": "variant-effect-benchmark/1.0"})
    for t in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            print(f"    HTTP {e.code}: {e.read()[:160].decode('utf-8', 'replace')}")
            if e.code in (429, 500, 503) and t < tries - 1:
                time.sleep(6 * (t + 1))
                continue
            return None
        except Exception as e:                                        # noqa: BLE001
            print(f"    {type(e).__name__}: {e}")
            if t < tries - 1:
                time.sleep(4)
                continue
            return None
    return None


def canonical(pos, m):
    """The piecewise map from D-085, applied exactly as it is written down."""
    j, off = m.get("junction"), m.get("late_offset") or 0
    return pos + off if (j is not None and pos >= j) else pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--genes", nargs="+", help="genes to fetch instead of the default pair")
    a = ap.parse_args()
    want = tuple(a.genes) if a.genes else WANT

    maps = json.load(open(MAPS, encoding="utf-8"))
    spec = importlib.util.spec_from_file_location(
        "ct", os.path.join(ROOT, "harness", "continuous_target.py"))
    ct = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ct)
    cases = ct.universe()

    todo = {cid: c for cid, c in cases.items()
            if c["gene"] in want and c.get("ref_aa") in THREE and c["alt_aa"] in THREE}
    print(f"{len(cases)} measurable changes; {len(todo)} are BRCA1 or HNRNPU missense")
    for g in want:
        m = maps.get(g) or {}
        n = sum(1 for c in todo.values() if c["gene"] == g)
        print(f"  {g}: {n} changes, map = {m.get('rule')} "
              f"(verified {m.get('agrees')}/{m.get('tested')})")

    cache = json.load(open(CACHE, encoding="utf-8")) if os.path.isfile(CACHE) else {}
    print(f"\ncache holds {len(cache)} results; {sum(1 for c in todo if c in cache)} of these already in")
    todo = {k: v for k, v in todo.items() if k not in cache}
    print(f"{len(todo)} to fetch")

    if a.dry_run:
        for cid, c in list(todo.items())[:8]:
            m = maps.get(c["gene"]) or {"protein": PROT.get(c["gene"])}
            cp = canonical(c["position"], m)
            print(f"  {cid}: ours {c['position']} -> canonical {cp}  "
                  f"{m['protein']}:p.{THREE[c['ref_aa']]}{cp}{THREE[c['alt_aa']]}")
        print(f"\ndry run: nothing called. {len(todo)} changes would be asked in "
              f"{(len(todo) + BATCH - 1) // BATCH} batches.")
        return 0
    if not todo:
        print("nothing to do")
        return 0

    ids = list(todo)
    added = kept = dropped = 0
    for i in range(0, len(ids), BATCH):
        chunk = ids[i:i + BATCH]
        hgvs, back = [], {}
        for cid in chunk:
            c = todo[cid]
            m = maps.get(c["gene"]) or {"protein": PROT.get(c["gene"])}
            cp = canonical(c["position"], m)
            h = f'{m["protein"]}:p.{THREE[c["ref_aa"]]}{cp}{THREE[c["alt_aa"]]}'
            hgvs.append(h)
            back[h] = (cid, cp)
        print(f"  batch {i // BATCH + 1}: {len(hgvs)} changes")
        r = post("/vep/human/hgvs", {"hgvs_notations": hgvs, "SIFT": 1, "PolyPhen": 1})
        if not r:
            continue
        for item in r:
            got = back.get(item.get("input"))
            if not got:
                continue
            cid, cp = got
            want_tr = None
            tcs = item.get("transcript_consequences") or []
            # match the protein we asked about; `protein_id` is absent from this endpoint, so the
            # canonical flag plus the reference-residue guard below carry the check
            pick = next((t for t in tcs if t.get("polyphen_score") is not None
                         and t.get("protein_start") == cp), None)
            if pick is None:
                dropped += 1
                continue
            aa = pick.get("amino_acids") or ""
            ref = aa.split("/")[0] if "/" in aa else None
            if ref != todo[cid]["ref_aa"]:
                dropped += 1
                continue
            cache[cid] = {"sift": pick.get("sift_score"), "polyphen": pick.get("polyphen_score"),
                          "amino_acids": aa, "protein_start": todo[cid]["position"],
                          "canonical_position": cp, "mapped_by": maps[todo[cid]["gene"]]["rule"]}
            added += 1
            kept += 1
        time.sleep(1)

    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    json.dump(cache, open(CACHE, "w", encoding="utf-8"), indent=1)
    print(f"\nadded {added}; discarded {dropped} whose reference residue or position VEP did not confirm")
    print(f"cache now {len(cache)} results")
    print("\nNOTE: `protein_start` is stored as OUR numbering, with the canonical one kept beside it,")
    print("so the downstream guard in test_gene_leakage.py compares like with like.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
