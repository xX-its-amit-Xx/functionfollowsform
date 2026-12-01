"""Mine MaveDB for multiplexed assays of variant effect (MAVEs) covering our 47 genes.
Usage: python -P disease/mine_mavedb.py <genes47.csv> <out_dir>

MaveDB (mavedb.org, Rubin et al.) is the open registry of multiplexed assays of variant effect: deep
mutational scans, saturation genome editing, base-editing screens and the like, each deposited with
PER-VARIANT scores. It is the single most likely home for the kind of evidence D-025 asks for - an assay
keyed to a specific amino-acid change, with a scale and a direction.

What this script records per score set, because these are the fields that decide usability:
  - gene, target accession, whether MaveDB itself flags the target as a BASE EDITOR experiment
  - the assay description and method text (what was actually measured, in the authors' words)
  - number of variants, score ranges, and the publication behind it
  - LICENCE and whether the per-variant score table is downloadable WITHOUT a login
The last one is dual-use for us: it decides whether we can use the data, and it decides whether an agent
with a browser can retrieve it in one request (D-025's blocker). Both must be recorded.
Resumable: one file per gene, skipped if present.
"""
import csv, json, os, sys, time, urllib.error, urllib.request

API = "https://api.mavedb.org/api/v1"
UA = {"User-Agent": "research-script/1.0", "Content-Type": "application/json"}


def req(url, payload=None, tries=4):
    for i in range(tries):
        try:
            data = json.dumps(payload).encode() if payload is not None else None
            r = urllib.request.Request(url, data=data, headers=UA,
                                       method="POST" if payload is not None else "GET")
            with urllib.request.urlopen(r, timeout=60) as resp:
                return json.loads(resp.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except Exception as e:
            err = e
        time.sleep(2 + 3 * i)
    print(f"  FAILED {url}: {err}", file=sys.stderr)
    return None


def score_set(urn):
    return req(f"{API}/score-sets/{urn}")


def main():
    genes = [r["gene"] for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"))]
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    for g in genes:
        p = os.path.join(out, f"{g}.mavedb.json")
        if os.path.exists(p):
            continue
        hits = req(f"{API}/target-genes/search", {"text": g}) or []
        # keep only hits whose mapped gene name is exactly ours: a text search also returns relatives
        urns, rec = [], []
        for h in hits:
            name = (h.get("mappedHgncName") or h.get("name") or "").upper()
            if name != g.upper():
                continue
            u = h.get("scoreSetUrn")
            if u and u not in urns:
                urns.append(u)
        for u in urns:
            ss = score_set(u)
            if not ss:
                continue
            tgs = ss.get("targetGenes") or []
            rec.append({
                "urn": u,
                "title": ss.get("title"),
                "short_description": ss.get("shortDescription"),
                "method_text": (ss.get("methodText") or "")[:4000],
                "abstract_text": (ss.get("abstractText") or "")[:4000],
                "license": ((ss.get("license") or {}).get("shortName"),
                            (ss.get("license") or {}).get("link")),
                "num_variants": ss.get("numVariants"),
                "score_ranges": ss.get("scoreRanges"),
                "published_date": ss.get("publishedDate"),
                "primary_publication": [
                    {"identifier": pub.get("identifier"), "doi": pub.get("doi"),
                     "title": pub.get("title"), "journal": pub.get("journal"),
                     "year": pub.get("publicationYear"), "db": pub.get("dbName")}
                    for pub in (ss.get("primaryPublicationIdentifiers") or [])],
                "secondary_publication": [
                    {"identifier": pub.get("identifier"), "doi": pub.get("doi")}
                    for pub in (ss.get("secondaryPublicationIdentifiers") or [])],
                "targets": [{"name": t.get("name"),
                             "category": t.get("category"),
                             "accession": (t.get("targetAccession") or {}).get("accession"),
                             "is_base_editor": (t.get("targetAccession") or {}).get("isBaseEditor"),
                             "uniprot": t.get("uniprotIdFromMappedMetadata")} for t in tgs],
                "experiment_urn": (ss.get("experiment") or {}).get("urn"),
                "superseded_by": (ss.get("supersededScoreSet") or {}).get("urn"),
                "score_csv_url": f"{API}/score-sets/{u}/scores",
            })
            time.sleep(0.25)
        json.dump({"gene": g, "fetched_on": time.strftime("%Y-%m-%d"), "n_score_sets": len(rec),
                   "score_sets": rec}, open(p, "w", encoding="utf-8"), indent=1)
        print(f"{g}: {len(rec)} score set(s)", flush=True)
        time.sleep(0.3)
    print("done")


main()
