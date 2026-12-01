"""Fetch ClinVar missense + nonsense records and the UniProt canonical sequence for each of the 47 genes.
Usage: python -P disease/fetch_clinvar.py <genes47.csv> <out_dir>
Source: NCBI E-utilities (esearch + esummary, db=clinvar) and UniProt REST. Public APIs, no key, <= 3 requests/s.
Resumable: one file per gene, skipped if present. Output is untrusted data: keep <out_dir> separate from scripts.
"""
import csv, json, os, sys, time, urllib.parse, urllib.request

EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "research-script/1.0"}


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read().decode("utf-8")
        except Exception as e:  # noqa
            err = e
            time.sleep(2 + 3 * i)
    raise RuntimeError(f"failed {url}: {err}")


def clinvar(gene):
    term = f'{gene}[gene] AND ("missense variant"[molecular consequence] OR "nonsense"[molecular consequence])'
    s = json.loads(get(EUT + "esearch.fcgi?db=clinvar&retmode=json&usehistory=y&retmax=0&term=" + urllib.parse.quote(term)))["esearchresult"]
    n = int(s["count"])
    recs = []
    for start in range(0, n, 400):
        time.sleep(0.4)
        d = json.loads(get(f"{EUT}esummary.fcgi?db=clinvar&retmode=json&retmax=400&retstart={start}"
                           f"&query_key={s['querykey']}&WebEnv={s['webenv']}"))["result"]
        for uid in d.get("uids", []):
            r = d[uid]
            vs = (r.get("variation_set") or [{}])[0]
            g = r.get("germline_classification") or {}
            recs.append({
                "uid": uid, "accession": r.get("accession"), "title": r.get("title"),
                "protein_change": r.get("protein_change"), "obj_type": r.get("obj_type"),
                "genes": [x.get("symbol") for x in r.get("genes", [])],
                "consequences": r.get("molecular_consequence_list"),
                "germline": g.get("description"), "review_status": g.get("review_status"),
                "last_evaluated": g.get("last_evaluated"),
                "traits": [t.get("trait_name") for t in g.get("trait_set", [])][:5],
                "oncogenicity": (r.get("oncogenicity_classification") or {}).get("description"),
                "somatic_impact": (r.get("clinical_impact_classification") or {}).get("description"),
                "spdi": vs.get("canonical_spdi"),
            })
    return {"gene": gene, "query": term, "count_reported": n, "fetched": len(recs),
            "fetched_on": time.strftime("%Y-%m-%d"), "records": recs}


def uniprot(gene):
    q = urllib.parse.quote(f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true")
    d = json.loads(get(f"https://rest.uniprot.org/uniprotkb/search?query={q}&fields=accession,gene_primary,sequence,length&format=json&size=5"))
    return [{"accession": x["primaryAccession"],
             "gene": (x.get("genes") or [{}])[0].get("geneName", {}).get("value"),
             "length": x["sequence"]["length"], "sequence": x["sequence"]["value"]} for x in d["results"]]


def main():
    genes = [r["gene"] for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"))]
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    for g in genes:
        p = os.path.join(out, f"{g}.clinvar.json")
        if not os.path.exists(p):
            d = clinvar(g)
            json.dump(d, open(p + ".tmp", "w", encoding="utf-8"))
            os.replace(p + ".tmp", p)
            print(g, "clinvar", d["count_reported"], d["fetched"], flush=True)
        p = os.path.join(out, f"{g}.uniprot.json")
        if not os.path.exists(p):
            json.dump(uniprot(g), open(p, "w", encoding="utf-8"))
            time.sleep(0.3)
    print("done")


main()
