"""T3-Q1 step 3: for each chosen transcript, work out where the CODING-exon boundaries fall in CDS
coordinates.

WHY THIS STEP EXISTS, and it is not pedantry. The CDS is exons spliced together. So the base that sits
immediately before base i in the CDS string is the genomic 5' neighbour ONLY IF base i is not the first
base of an exon. If it is, the real genomic 5' neighbour is an INTRON base, which the CDS does not
contain, and the deaminase sees the genomic neighbour, not the spliced one. Any 5'-motif call at such a
base would be wrong. We therefore mark those positions and refuse to call a motif there, rather than
quietly reporting the spliced neighbour.

Run:  python -P t3q1_exons.py <T3-Q1-cds.json> <outdir>
"""
import json, sys, time, urllib.request, urllib.error

CDSJ, OUT = sys.argv[1], sys.argv[2]
SERVER = "https://rest.ensembl.org"
UA = "cds-exon-boundary-mapper/1.0"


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


cds = json.load(open(CDSJ, encoding="utf-8"))
out = {"_meta": {"source": "Ensembl REST /lookup/id/<transcript>?expand=1",
                 "read_method": "FULL (record parsed by script)",
                 "definition": "cds_exon_starts = 0-based CDS index of the first base of each coding "
                               "exon; cds_exon_ends = 0-based CDS index of the last base of each "
                               "coding exon. A 5' neighbour is UNKNOWN at a cds_exon_start; a 3' "
                               "neighbour is UNKNOWN at a cds_exon_end.",
                 "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())},
       "genes": {}}

for n, (sym, rec) in enumerate(sorted(cds["genes"].items()), 1):
    tid = rec.get("transcript_id")
    if not tid:
        out["genes"][sym] = {"status": "no_transcript"}
        continue
    tr = get(f"/lookup/id/{tid}?expand=1")
    if "_error" in tr or "Exon" not in tr or "Translation" not in tr:
        out["genes"][sym] = {"status": "lookup_failed", "detail": tr.get("_error", "missing fields"),
                             "transcript_id": tid}
        print(f"[{n}/47] {sym}: FAILED {tr.get('_error')}", flush=True)
        continue
    strand = tr["strand"]
    cs, ce = tr["Translation"]["start"], tr["Translation"]["end"]   # genomic, CDS extent
    exons = sorted(tr["Exon"], key=lambda e: e["start"], reverse=(strand == -1))
    starts, ends, lens = [], [], []
    off = 0
    for e in exons:
        a, b = max(e["start"], cs), min(e["end"], ce)
        if a > b:
            continue                       # wholly non-coding exon
        L = b - a + 1
        starts.append(off)
        ends.append(off + L - 1)
        lens.append(L)
        off += L
    out["genes"][sym] = {"status": "ok", "transcript_id": tid, "strand": strand,
                         "n_coding_exons": len(lens), "coding_len_from_exons": off,
                         "cds_len_from_sequence": rec.get("cds_len"),
                         "lengths_agree": off == rec.get("cds_len"),
                         "cds_exon_starts": starts, "cds_exon_ends": ends}
    print(f"[{n}/47] {sym}: {len(lens)} coding exons, sum={off}, cds={rec.get('cds_len')}, "
          f"agree={off == rec.get('cds_len')}", flush=True)

with open(OUT + "/T3-Q1-exons.json", "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1)
bad = [s for s, v in out["genes"].items() if not v.get("lengths_agree")]
print(f"\nlength disagreement in {len(bad)} genes: {bad}")
