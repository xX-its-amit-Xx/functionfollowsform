"""Fetch the RefSeq protein translation for each transcript ClinVar uses, for the genes whose numbering
disagrees with the screen's reference sequence.
Usage: python -P disease/fetch_refseq_proteins.py <clinvar_dir> <out.json> <gene:NM_xxxxxx> [more...]
Source: NCBI E-utilities efetch on nuccore, GenBank flat file, reading the CDS /translation qualifier.
Why: the offset between ClinVar's numbering and ours must be established by ALIGNING the two sequences,
not by guessing an offset from the variant records we then intend to map with it (that would be circular).
"""
import json, re, sys, time, urllib.request

UA = {"User-Agent": "research-script/1.0"}
URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
       "?db=nuccore&rettype=gb&retmode=text&id=")

out = {}
for spec in sys.argv[3:]:
    gene, acc = spec.split(":")
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL + acc, headers=UA), timeout=90) as r:
                gb = r.read().decode("utf-8", "replace")
            break
        except Exception as e:
            err = e
            time.sleep(2 + 3 * attempt)
    else:
        raise RuntimeError(f"{acc}: {err}")
    m = re.search(r'/translation="([^"]+)"', gb, re.S)
    if not m:
        print(f"  {gene} {acc}: no /translation found", file=sys.stderr)
        continue
    seq = re.sub(r"\s+", "", m.group(1))
    pid = re.search(r"/protein_id=\"([^\"]+)\"", gb)
    ver = re.search(r"^VERSION\s+(\S+)", gb, re.M)
    out.setdefault(gene, {})[acc] = {
        "transcript": ver.group(1) if ver else acc,
        "protein_id": pid.group(1) if pid else "",
        "length": len(seq), "sequence": seq,
    }
    print(f"  {gene} {acc} -> {pid.group(1) if pid else '?'} len {len(seq)}")
    time.sleep(0.4)
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1)
print("wrote", sys.argv[2])
