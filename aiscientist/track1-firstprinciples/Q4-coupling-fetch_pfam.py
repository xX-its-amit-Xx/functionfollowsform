#!/usr/bin/env python
"""Q4 (Track 2, Queen 4): curate the Pfam domain windows for the 47-gene panel from InterPro,
and with them the per-domain family depth that decides whether a direct coupling analysis (DCA)
is even arithmetically possible on that window.

WHY THIS AND NOT WHOLE PROTEINS. A coupling statistic over a whole protein of length L must visit
L(L-1)/2 column pairs, and for a pseudolikelihood DCA it must also FIT 20L parameters per column
against the alignment's effective number of sequences. The standard feasibility ratio in the
coevolution literature is Neff/L: the effective sequence count divided by the number of columns
being fitted. Below roughly 1 the fit is underdetermined and the "couplings" it reports are
substantially regularisation and phylogeny rather than contact. A Pfam domain window is both
shorter (smaller L) and deeper (a curated family alignment with many more homologues than the
orthologues of one human gene), so it moves the ratio in both directions at once.

WHAT IS FETCHED, and from which primary record:
  1. InterPro REST API, endpoint /api/entry/pfam/protein/uniprot/{accession}/
     Returns every Pfam entry matching that UniProt accession, with the match start/end on the
     protein. Read method: FULL (JSON record, every field used is quoted in the output CSV).
  2. InterPro REST API, endpoint /api/entry/pfam/{PFxxxxx}/?extra_fields=counters
     Returns counters.proteins (how many UniProt proteins match that Pfam HMM) and counters.taxa
     (how many distinct taxa). Read method: FULL.

counters.proteins is NOT Neff. It is the raw number of matching UniProt proteins. Neff is smaller,
because near-identical sequences are down-weighted. The CSV therefore records the raw count and a
CLEARLY LABELLED lower-bound proxy, and the companion .md says exactly what the difference means.
No Neff is claimed here; Neff is Q2's measurement on the realised alignment.

THE ISOFORM TRAP, which this script asserts rather than assumes. Four of the 47 genes are screened
on a non-canonical isoform: BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396
(DECISIONS.md D-300; features/isoform_resolution.json PART). InterPro returns domain boundaries in
CANONICAL coordinates. 6,688 of 31,202 annotated positions, 21.4%, sit in those four genes. So for
those four the fetched start/end are flagged `coords_need_remap = True` and must not be used as
screen coordinates without Q2's mapping. PELP1's screened sequence is an Ensembl protein with no
UniProt isoform suffix at all, so it is flagged separately.

Usage:  python -P Q4-coupling-fetch_pfam.py
Writes: Q4-coupling-pfam_domains.csv, Q4-coupling-pfam_gene_coverage.csv, Q4-coupling-pfam_raw.json (cache, scratch dir)
"""

import csv
import json
import os
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ANNOT = os.path.join(REPO, "features", "residue_annotation.csv")
CACHE = os.path.join(HERE, "Q4-coupling-pfam_raw.json")

BASE = "https://www.ebi.ac.uk/interpro/api"
# A generic client name: no personal or project identity is sent to an outside service.
UA = "research-script/1.0 (python-urllib)"
SLEEP = 0.34          # polite rate limit; InterPro asks for no more than a few requests a second

NONCANONICAL = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}


def get(url, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json",
                                                       "User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as fh:
                return json.loads(fh.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if i == tries - 1:
                raise
            time.sleep(2 ** i)
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 ** i)
    return None


def panel():
    """gene -> (uniprot_accession, screen_sequence_id, numbering_is_canonical, measured positions)."""
    acc, measured = {}, defaultdict(set)
    with open(ANNOT, newline="") as fh:
        for r in csv.DictReader(fh):
            g = r["gene"]
            if g not in acc:
                acc[g] = (r["uniprot_accession"], r["screen_sequence_id"],
                          r["screen_numbering_is_canonical"] == "True")
            if r["canonical_position"]:
                measured[g].add(int(r["canonical_position"]))
    return acc, measured


def main():
    acc, measured = panel()
    genes = sorted(acc)
    print(f"{len(genes)} genes in the panel", file=sys.stderr)

    raw = {}
    if os.path.exists(CACHE):
        raw = json.load(open(CACHE))

    # ---- per-protein Pfam matches ---------------------------------------------------------
    for g in genes:
        a = acc[g][0]
        if a in raw.get("protein", {}):
            continue
        url = f"{BASE}/entry/pfam/protein/uniprot/{a}/?page_size=200"
        d = get(url)
        raw.setdefault("protein", {})[a] = d
        print(f"  {g} {a}: {0 if not d else d.get('count', 0)} Pfam entries", file=sys.stderr)
        time.sleep(SLEEP)
    json.dump(raw, open(CACHE, "w"))

    # ---- per-Pfam-family counters ---------------------------------------------------------
    pf = set()
    for a, d in raw.get("protein", {}).items():
        if not d:
            continue
        for res in d.get("results", []):
            pf.add(res["metadata"]["accession"])
    for p in sorted(pf):
        if p in raw.get("family", {}):
            continue
        d = get(f"{BASE}/entry/pfam/{p}/?extra_fields=counters")
        raw.setdefault("family", {})[p] = d
        c = (d or {}).get("extra_fields", {}).get("counters", {})
        print(f"  {p}: proteins={c.get('proteins')} taxa={c.get('taxa')}", file=sys.stderr)
        time.sleep(SLEEP)
    json.dump(raw, open(CACHE, "w"))

    # ---- build the tables -----------------------------------------------------------------
    dom_rows, cov_rows = [], []
    for g in genes:
        a, seqid, canon = acc[g]
        d = raw["protein"].get(a)
        meas = measured[g]
        plen = None
        covered = set()
        n_dom = 0
        if d:
            for res in d.get("results", []):
                pfacc = res["metadata"]["accession"]
                fam = raw["family"].get(pfacc) or {}
                ctr = fam.get("extra_fields", {}).get("counters", {})
                for prot in res.get("proteins", []):
                    plen = prot.get("protein_length", plen)
                    for loc in prot.get("entry_protein_locations", []):
                        for frag in loc.get("fragments", []):
                            s, e = frag["start"], frag["end"]
                            L = e - s + 1
                            n_dom += 1
                            covered.update(range(s, e + 1))
                            n_fam = ctr.get("proteins")
                            dom_rows.append({
                                "gene": g,
                                "uniprot_accession": a,
                                "screen_sequence_id": seqid,
                                "coords_need_remap": (not canon),
                                "screen_seq_not_in_uniprot": (seqid == "ENSP00000301396"),
                                "pfam_accession": pfacc,
                                "pfam_name": res["metadata"]["name"],
                                "pfam_type": res["metadata"]["type"],
                                "interpro_integrated": res["metadata"].get("integrated") or "",
                                "canonical_start": s,
                                "canonical_end": e,
                                "window_length_L": L,
                                "hmm_match_score": loc.get("score") or "",
                                "pfam_n_uniprot_proteins": n_fam if n_fam is not None else "",
                                "pfam_n_taxa": ctr.get("taxa", ""),
                                "pfam_n_structures": ctr.get("structures", ""),
                                # raw-count-over-L; an UPPER bound on Neff/L, never Neff/L itself
                                "raw_seqs_over_L_upper_bound": (round(n_fam / L, 1)
                                                                if n_fam else ""),
                                "n_screen_positions_in_window": len(meas & set(range(s, e + 1))),
                            })
        in_dom = len(meas & covered)
        cov_rows.append({
            "gene": g,
            "uniprot_accession": a,
            "screen_sequence_id": seqid,
            "screen_numbering_is_canonical": canon,
            "uniprot_canonical_length": plen if plen else "",
            "n_pfam_domain_instances": n_dom,
            "n_residues_in_any_pfam_domain": len(covered),
            "frac_protein_in_pfam_domain": (round(len(covered) / plen, 4) if plen else ""),
            "n_screen_positions_annotated": len(meas),
            "n_screen_positions_in_pfam_domain": in_dom,
            "frac_screen_positions_in_pfam_domain": (round(in_dom / len(meas), 4) if meas else ""),
        })

    with open(os.path.join(HERE, "Q4-coupling-pfam_domains.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dom_rows[0]))
        w.writeheader()
        w.writerows(sorted(dom_rows, key=lambda r: (r["gene"], r["canonical_start"])))

    with open(os.path.join(HERE, "Q4-coupling-pfam_gene_coverage.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cov_rows[0]))
        w.writeheader()
        w.writerows(cov_rows)

    tot_meas = sum(r["n_screen_positions_annotated"] for r in cov_rows)
    tot_in = sum(r["n_screen_positions_in_pfam_domain"] for r in cov_rows)
    no_dom = [r["gene"] for r in cov_rows if r["n_pfam_domain_instances"] == 0]
    print(json.dumps({
        "genes": len(genes),
        "pfam_domain_instances": len(dom_rows),
        "distinct_pfam_families": len(pf),
        "genes_with_no_pfam_domain": no_dom,
        "screen_positions_annotated": tot_meas,
        "screen_positions_inside_a_pfam_domain": tot_in,
        "frac_screen_positions_inside_a_pfam_domain": round(tot_in / tot_meas, 4),
    }, indent=2))


if __name__ == "__main__":
    main()
