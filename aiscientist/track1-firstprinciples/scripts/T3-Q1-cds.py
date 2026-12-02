"""T3-Q1 step 2: fetch the coding DNA sequence (CDS) for every gene in the panel and pick the
transcript whose TRANSLATION equals the protein sequence the screen's residue numbers count along.

Why this is the right join and not a shortcut: features/reference_sequences.json already holds, for
each of the 47 genes, the protein sequence verified against every (position, reference amino acid)
pair in the screen table (3,545 of 3,545 exact, D-300). So instead of guessing an isoform, we fetch
every protein-coding transcript of the gene from Ensembl, translate its CDS with the standard
genetic code, and keep the transcript whose translation matches that verified protein. The four
non-canonical genes (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396) are then
handled by the same rule as the other 43, and we RECORD which transcript won for each.

Run:  python -P t3q1_cds.py <reference_sequences.json> <outdir>
"""
import json, sys, time, urllib.request, urllib.error

REF, OUT = sys.argv[1], sys.argv[2]
SERVER = "https://rest.ensembl.org"
UA = "cds-isoform-matcher/1.0"

CODON = {}
_b = "TCAG"
_aa = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a + b + c] = _aa[_i]
            _i += 1


def translate(cds):
    aa = []
    for i in range(0, len(cds) - 2, 3):
        aa.append(CODON.get(cds[i:i + 3].upper(), "X"))
    if aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa)


def get(path, tries=4):
    for t in range(tries):
        try:
            rq = urllib.request.Request(SERVER + path,
                                        headers={"Content-Type": "application/json", "User-Agent": UA})
            with urllib.request.urlopen(rq, timeout=90) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and t < tries - 1:
                time.sleep(3 * (t + 1)); continue
            return {"_error": f"HTTP {e.code}"}
        except Exception as e:
            if t < tries - 1:
                time.sleep(3 * (t + 1)); continue
            return {"_error": str(e)}


def post(path, ids, tries=4):
    body = json.dumps({"ids": ids}).encode()
    for t in range(tries):
        try:
            rq = urllib.request.Request(SERVER + path, data=body,
                                        headers={"Content-Type": "application/json",
                                                 "Accept": "application/json", "User-Agent": UA})
            with urllib.request.urlopen(rq, timeout=180) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and t < tries - 1:
                time.sleep(4 * (t + 1)); continue
            return {"_error": f"HTTP {e.code}"}
        except Exception as e:
            if t < tries - 1:
                time.sleep(4 * (t + 1)); continue
            return {"_error": str(e)}


genes = json.load(open(REF, encoding="utf-8"))["genes"]
result = {"_meta": {"source": "Ensembl REST " + SERVER,
                    "read_method": "FULL (every record returned was parsed by script)",
                    "rule": "keep the protein-coding transcript whose CDS translation == the "
                            "screen-verified protein sequence; else the one with the longest exact "
                            "prefix match; record which",
                    "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())},
          "genes": {}}

for n, (sym, rec) in enumerate(sorted(genes.items()), 1):
    target = rec["sequence"]
    look = get(f"/lookup/symbol/homo_sapiens/{sym}?expand=1")
    if "_error" in look or "Transcript" not in look:
        result["genes"][sym] = {"status": "lookup_failed", "detail": look.get("_error", "no transcripts")}
        print(f"[{n}/47] {sym}: LOOKUP FAILED {look.get('_error')}", flush=True)
        continue
    tids = [t["id"] for t in look["Transcript"] if t.get("biotype") == "protein_coding"]
    seqs = post("/sequence/id?type=cds", tids) if tids else []
    if isinstance(seqs, dict) and "_error" in seqs:
        result["genes"][sym] = {"status": "cds_fetch_failed", "detail": seqs["_error"],
                                "n_transcripts": len(tids)}
        print(f"[{n}/47] {sym}: CDS FETCH FAILED {seqs['_error']}", flush=True)
        continue
    best = None
    for s in seqs:
        cds = s.get("seq", "")
        prot = translate(cds)
        if prot == target:
            best = {"transcript_id": s.get("id"), "match": "exact_full", "cds": cds,
                    "cds_len": len(cds), "prot_len": len(prot)}
            break
        # longest common prefix, as a fallback quality score
        k = 0
        for x, y in zip(prot, target):
            if x != y:
                break
            k += 1
        cand = {"transcript_id": s.get("id"), "match": "partial", "cds": cds,
                "cds_len": len(cds), "prot_len": len(prot), "prefix_match": k,
                "len_delta": len(prot) - len(target)}
        if best is None or cand["prefix_match"] > best.get("prefix_match", -1):
            best = cand
    if best is None:
        result["genes"][sym] = {"status": "no_protein_coding_transcript", "n_transcripts": len(tids)}
        print(f"[{n}/47] {sym}: none", flush=True)
        continue
    best["n_transcripts_considered"] = len(tids)
    best["target_prot_len"] = len(target)
    best["screen_sequence_id"] = rec["sequence_id"]
    best["status"] = "ok"
    result["genes"][sym] = best
    print(f"[{n}/47] {sym}: {best['match']} {best['transcript_id']} "
          f"cds={best['cds_len']} prot={best['prot_len']} target={len(target)}", flush=True)

with open(OUT + "/T3-Q1-cds.json", "w", encoding="utf-8") as f:
    json.dump(result, f, indent=1)
ok = sum(1 for v in result["genes"].values() if v.get("match") == "exact_full")
print(f"\nEXACT FULL TRANSLATION MATCH: {ok} of {len(result['genes'])} genes")
for sym, v in sorted(result["genes"].items()):
    if v.get("match") != "exact_full":
        print("  NOT EXACT:", sym, v.get("status"), v.get("match"), v.get("prefix_match"),
              v.get("prot_len"), v.get("target_prot_len"))
