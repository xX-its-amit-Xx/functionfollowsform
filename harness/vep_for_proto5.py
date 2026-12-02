"""Fetch VEP SIFT/PolyPhen for ffff-proto5's held-out changes, with the numbering mapped piecewise.

    python -P harness/vep_for_proto5.py

WHY A MAPPING IS NEEDED AT ALL. proto5's three target proteins are not all numbered canonically, and
two of them are not a simple SHIFT away from canonical either - they are piecewise. Verified against
the Ensembl canonical protein sequences by checking our screen's own reference amino acid at every
residue we measure:

    MED12    canonical = ours                                     300/300 agree
    HNRNPU   canonical = ours below 208, ours + 19 at or above      87/87 agree
    BRCA1    canonical = ours below 1448, ours - 21 at or above    139/140 agree

THIS CORRECTS DECISIONS.md D-085, which recorded "canonical = ours - 21" for BRCA1 as a global rule.
That was derived from 20 positions, every one of them in the BRCT window (1646-1863), and it is right
only ABOVE the junction. Below 1448 the correct offset is zero, so the global rule would have shifted
every early BRCA1 residue by 21 and attached the wrong residue's annotation - the exact silent-wrong
-answer failure the rule was written to prevent. The single remaining disagreement is our position
1885, which maps past canonical's 1863 because our isoform runs longer; it has no canonical counterpart
and is dropped rather than forced.

Every change is checked again after the fetch: VEP's own reported reference amino acid and protein
position must match what we asked for, or the change is discarded and counted.
"""
import collections
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto5")
OUT = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_proto5.json")
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
         "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
         "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val"}
# gene -> (junction, offset at or above it). Below the junction the offset is 0.
MAP = {"BRCA1": (1448, -21), "HNRNPU": (208, 19), "MED12": (None, 0)}
CASE = re.compile(r"^([A-Za-z0-9]+)_([A-Z])(\d+)([A-Z*])$")


def canonical(gene, pos):
    j, off = MAP[gene]
    if j is None:
        return pos
    return pos + (off if pos >= j else 0)


def post(path, payload, tries=3):
    req = urllib.request.Request(
        "https://rest.ensembl.org" + path, data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json",
                 "User-Agent": "variant-effect-benchmark/1.0"})
    for t in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            print(f"    HTTP {e.code}: {e.read()[:150].decode('utf-8','replace')}")
            if e.code in (429, 500, 503) and t < tries - 1:
                time.sleep(6 * (t + 1))
                continue
            return None
        except Exception as e:
            print(f"    {type(e).__name__}")
            if t < tries - 1:
                time.sleep(4)
                continue
    return None


def main():
    d = json.load(open(os.path.join(BOX, "sandbox.json"), encoding="utf-8"))
    cases = []
    for key, spec in (d.get("held_out") or {}).items():
        gene = key[len("held_out_"):]
        ref = str(spec.get("cases") or "")
        p = os.path.join(BOX, "private", ref.split(":", 1)[1]) if ref.startswith("private:") else None
        if not p or not os.path.isfile(p):
            continue
        for c in json.load(open(p, encoding="utf-8")):
            m = CASE.match(str(c.get("id")))
            got = c.get("input") or {}
            if not m or (got.get("alt_aa") or m.group(4)) == "*":
                continue
            cases.append({"id": c["id"], "gene": got.get("gene", gene),
                          "ref_aa": m.group(2), "position": int(got.get("position") or m.group(3)),
                          "alt_aa": got.get("alt_aa") or m.group(4)})
    print(f"{len(cases)} held-out MISSENSE changes over "
          f"{len({c['gene'] for c in cases})} proteins")
    look = post("/lookup/symbol/homo_sapiens?expand=1", {"symbols": sorted(MAP)})
    tr = {}
    for g in MAP:
        trs = [t for t in (look.get(g) or {}).get("Transcript", []) if t.get("is_canonical")] \
              or (look.get(g) or {}).get("Transcript", [])[:1]
        if trs:
            tr[g] = (trs[0]["Translation"]["id"], trs[0]["id"])
    print(f"canonical proteins: { {g: v[0] for g, v in tr.items()} }")

    scores, dropped = {}, collections.Counter()
    hgvs, back = [], {}
    for c in cases:
        if c["gene"] not in tr:
            dropped["no transcript"] += 1
            continue
        q = canonical(c["gene"], c["position"])
        if q < 1:
            dropped["maps before the start"] += 1
            continue
        h = f'{tr[c["gene"]][0]}:p.{THREE[c["ref_aa"]]}{q}{THREE[c["alt_aa"]]}'
        hgvs.append(h)
        back[h] = (c, q)
    print(f"asking VEP about {len(hgvs)} changes")
    for i in range(0, len(hgvs), 150):
        chunk = hgvs[i:i + 150]
        r = post("/vep/human/hgvs", {"hgvs_notations": chunk, "SIFT": 1, "PolyPhen": 1})
        if not r:
            continue
        for item in r:
            got = back.get(item.get("input"))
            if not got:
                continue
            c, q = got
            want_tr = tr[c["gene"]][1]
            tcs = [t for t in (item.get("transcript_consequences") or [])
                   if t.get("transcript_id") == want_tr]
            pick = next((t for t in tcs if t.get("sift_score") is not None
                         or t.get("polyphen_score") is not None), None)
            if pick is None:
                dropped["no scored consequence on the canonical transcript"] += 1
                continue
            aa = pick.get("amino_acids") or ""
            if aa.split("/")[0] != c["ref_aa"] or pick.get("protein_start") != q:
                dropped["VEP disagreed on residue or position"] += 1
                continue
            scores[c["id"]] = pick.get("polyphen_score")
        time.sleep(1)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(scores, open(OUT, "w", encoding="utf-8"), indent=1)
    have = sum(1 for v in scores.values() if v is not None)
    print(f"\nPolyPhen for {have} of {len(cases)} held-out missense changes")
    print(f"dropped: {dict(dropped)}")
    by = collections.Counter(c["gene"] for c in cases if scores.get(c["id"]) is not None)
    print(f"by protein: {dict(by)}")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
