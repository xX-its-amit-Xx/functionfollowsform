"""Score a public, off-the-shelf variant-effect predictor on our labelled changes.

    python -P harness/score_vep_oracle.py

WHY. Amit asked for an exhaustive look at the oracles we could pull in - Evo 2, Marin, Perturb-seq
models, CellGemma, AlphaGenome2, and "Ensembl has its own variant effect predictor". The decision that
matters is not a catalogue of what exists; it is whether any of them beats the one home-built skill
that is above chance (physics_verdict, AUROC +0.572 pooled, +0.632 within-gene, D-068/D-070). This
measures the one oracle that needs NO local model: Ensembl's VEP, over its public REST interface,
which returns SIFT and PolyPhen for a protein-level change.

Why not ESM-2 today: it needs torch, transformers and model weights - a model load, which this
machine's standing resource rule holds until the guard reads OK rather than WARN, and D: is at about
3 GB free. `agent/esm_features.py` (a collaborator's) is ready to run when the guard clears.

NUMBERING IS THE WHOLE RISK, so it is checked per change rather than trusted. Our positions are the
SCREEN's numbering, which for several genes follows a non-canonical isoform (BRCA1 P38398-7, HNRNPU
Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396). Asking VEP about canonical position 51 when our 51 is
a different residue returns a confident wrong answer, which is the failure mode D-300 was written for.
Two defences: those genes are excluded outright, and for every remaining change VEP's own reported
reference amino acid must equal ours or the change is DISCARDED rather than scored. The count
discarded is reported, because a silent drop would flatter the result.

DIRECTION IS FIXED BEFORE MEASURING. SIFT is a tolerance probability, so LOWER means more damaging and
severity is the negated score. PolyPhen is a damagingness probability, so HIGHER means more damaging
and severity is the score itself. Written here so that nobody later picks the sign that scores better.

Labels are the measurable ones an agent can buy. Both boxes' held-out changes are excluded in code.
"""
import collections
import importlib.util
import json
import math
import os
import random
import sys
import time
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SERVER = "https://rest.ensembl.org"
CACHE = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_scores.json")
# Genes whose screen numbering is NOT the canonical protein's. Excluded rather than guessed at.
NON_CANONICAL = ("BRCA1", "HNRNPU", "NF1", "PELP1")
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
         "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
         "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter"}
BATCH = 180

spec = importlib.util.spec_from_file_location("pt", os.path.join(ROOT, "harness",
                                                                 "power_test_skills.py"))
pt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pt)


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
            msg = e.read()[:200].decode("utf-8", "replace")
            print(f"    HTTP {e.code}: {msg}")
            if e.code in (429, 500, 503) and t < tries - 1:
                time.sleep(6 * (t + 1))
                continue
            return None
        except Exception as e:
            print(f"    {type(e).__name__}: {e}")
            if t < tries - 1:
                time.sleep(4)
                continue
            return None
    return None


def auroc(pairs):
    pos = [s for s, y in pairs if y]
    neg = [s for s, y in pairs if not y]
    if not pos or not neg:
        return float("nan")
    w = t = 0
    for a in pos:
        for b in neg:
            if a > b:
                w += 1
            elif a == b:
                t += 1
    return (w + 0.5 * t) / (len(pos) * len(neg))


def boot(pairs, n=400, seed=13):
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        a = auroc(s)
        if a == a:
            out.append(a)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def canonical_proteins(symbols):
    out = {}
    for i in range(0, len(symbols), 40):
        chunk = symbols[i:i + 40]
        r = post("/lookup/symbol/homo_sapiens?expand=1", {"symbols": chunk})
        if not r:
            continue
        for sym in chunk:
            g = r.get(sym) or {}
            trs = [t for t in g.get("Transcript", []) if t.get("is_canonical")] or \
                  g.get("Transcript", [])[:1]
            if trs and trs[0].get("id") and trs[0].get("Translation", {}).get("id"):
                # both: the protein id builds the HGVS, the transcript id selects the answer
                out[sym] = (trs[0]["Translation"]["id"], trs[0]["id"])
    return out


def main():
    cases = pt.measurable_truth(all_genes=True)
    genes = sorted({c["gene"] for c in cases.values()})
    usable = {cid: c for cid, c in cases.items()
              if c["gene"] not in NON_CANONICAL and c.get("ref_aa") and c["alt_aa"] != "*"}
    print(f"{len(cases)} measurable labelled missense changes over {len(genes)} genes")
    print(f"excluding {', '.join(NON_CANONICAL)} for non-canonical screen numbering: "
          f"{len(usable)} remain\n")

    scores = {}
    if os.path.isfile(CACHE):
        scores = json.load(open(CACHE, encoding="utf-8"))
        print(f"reusing {len(scores)} cached VEP results from {CACHE}")
    todo = [cid for cid in usable if cid not in scores]
    if todo:
        prot = canonical_proteins(sorted({usable[c]["gene"] for c in todo}))
        print(f"resolved canonical proteins for {len(prot)} genes")
        todo = [cid for cid in todo if usable[cid]["gene"] in prot]
        for i in range(0, len(todo), BATCH):
            chunk = todo[i:i + BATCH]
            hgvs, back = [], {}
            for cid in chunk:
                c = usable[cid]
                h = (f'{prot[c["gene"]][0]}:p.{THREE[c["ref_aa"]]}{c["position"]}'
                     f'{THREE[c["alt_aa"]]}')
                hgvs.append(h)
                back[h] = cid
            print(f"  VEP batch {i // BATCH + 1}: {len(hgvs)} changes")
            r = post("/vep/human/hgvs", {"hgvs_notations": hgvs, "SIFT": 1, "PolyPhen": 1})
            if not r:
                continue
            for item in r:
                cid = back.get(item.get("input"))
                if cid is None:
                    continue
                # Take the consequence for the protein we ASKED about, and no other. A VEP response
                # carries one entry per overlapping transcript, and an earlier version took the first
                # entry that happened to have a SIFT or PolyPhen score. That silently read some OTHER
                # transcript's protein coordinates and scores: it produced apparent position offsets of
                # +40 on MED12, +83 on NF2, +50 on POLR1C and so on, which looked exactly like a
                # screen-versus-canonical numbering discovery about a held-out target gene. It was not.
                # Ensembl and UniProt canonical lengths are identical for all seven genes involved, so
                # there was no isoform shift to find - only my own transcript selection.
                # Match on TRANSCRIPT id. `protein_id` is absent from this endpoint's response - it
                # comes back None on every entry - so filtering on it matched nothing at all. A single
                # CUL3 change returns 33 transcript consequences with protein_start 51, 27, 27, 17, 72
                # and PolyPhen 0.599, 0.599, 0.599, 0.014, 0.007: taking the first scored entry gives
                # an arbitrary answer from an arbitrary transcript.
                want_tr = prot[usable[cid]["gene"]][1]
                tcs = [t for t in (item.get("transcript_consequences") or [])
                       if t.get("transcript_id") == want_tr]
                pick = next((t for t in tcs if t.get("sift_score") is not None
                             or t.get("polyphen_score") is not None), None)
                if pick is None:
                    continue
                scores[cid] = {"sift": pick.get("sift_score"),
                               "polyphen": pick.get("polyphen_score"),
                               "amino_acids": pick.get("amino_acids"),
                               "protein_start": pick.get("protein_start")}
            time.sleep(1)
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        json.dump(scores, open(CACHE, "w", encoding="utf-8"), indent=1)
        print(f"  cached {len(scores)} results")

    # the numbering check: VEP's own reference residue must equal ours
    kept, dropped = {}, collections.Counter()
    for cid, s in scores.items():
        c = usable.get(cid)
        if not c:
            continue
        aa = (s.get("amino_acids") or "")
        ref = aa.split("/")[0] if "/" in aa else None
        if ref != c["ref_aa"] or s.get("protein_start") != c["position"]:
            dropped[c["gene"]] += 1
            continue
        kept[cid] = s
    print(f"\nnumbering check: {len(kept)} changes agree with VEP on the reference residue and "
          f"position; {sum(dropped.values())} discarded")
    if dropped:
        print(f"  discarded by gene: {dict(dropped.most_common(8))}")
    if len(kept) < 40:
        raise SystemExit("too few verified changes to measure")

    print(f"\n{'oracle':<22} {'n':>5} {'AUROC':>7}  {'95% interval':>18}  within-gene median")
    print("-" * 86)
    gl = sorted({usable[c]["gene"] for c in kept})
    for name, sign, key in (("VEP SIFT", -1.0, "sift"), ("VEP PolyPhen", +1.0, "polyphen")):
        pairs, per = [], collections.defaultdict(list)
        for cid, s in kept.items():
            v = s.get(key)
            if v is None:
                continue
            sev = sign * float(v)
            y = usable[cid]["outcome"] == 1
            pairs.append((sev, y))
            per[usable[cid]["gene"]].append((sev, y))
        if len(pairs) < 40:
            print(f"{name:<22} {len(pairs):>5}   too few")
            continue
        a = auroc(pairs)
        lo, hi = boot(pairs)
        gs = sorted(x for x in (auroc(v) for g, v in per.items() if len(v) >= 20) if x == x)
        med = (f"{gs[len(gs) // 2]:+.3f} over {len(gs)} genes [{gs[0]:+.3f}, {gs[-1]:+.3f}]"
               if gs else "-")
        print(f"{name:<22} {len(pairs):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]  {med}")
    print("-" * 86)
    print("For comparison, measured the same way on the same kind of labels: physics_verdict reaches")
    print("+0.572 pooled [+0.536, +0.615] with a within-gene median of +0.632 (D-068), and survives")
    print("removing every bystander edit at +0.581 (D-070). 0.500 is chance.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
