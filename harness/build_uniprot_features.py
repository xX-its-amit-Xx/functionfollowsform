"""Build the private table behind a UniProt structural-feature purchase.

    python -P harness/build_uniprot_features.py            # fetch and write the table
    python -P harness/build_uniprot_features.py --dry-run  # resolve accessions only, write nothing

WHY A PRECOMPUTED TABLE AND NOT A LIVE LOOKUP. The box runs with no network by default as of 2026-12-02
(D-121), and a purchase that silently needed the internet would be the exact kind of undeclared
dependency this project keeps finding. Everything the oracle can answer must already be on disk.

WHAT IS INCLUDED, AND THE ONE THING DELIBERATELY EXCLUDED. Domain, Region, Binding site, Active site
and Modified residue - structural and functional facts about the protein. **Natural variant is
excluded**, and that exclusion is the whole safety argument: UniProt's natural-variant entries carry
disease associations drawn from the same curation the Hanna 2021 ClinVar-gene panel came from, so
selling them would be selling a close proxy for the answer (D-122, D-123). Measured on the three graded
proteins, Natural variant would have covered 61 to 95 per cent of our measurable positions - the
highest-coverage annotation is the forbidden one, which is the shape of trap this box has been caught
in once already.

AND THE GATE THAT LET THIS SHIP. `Region` is included only because every Region entry on the three
graded genes was checked against disease, pathogenicity and variant language and none matched (D-124):
they are `Disordered`, `Interaction with PALB2`, `ATPase domain`, `Actin-binding`, `RNA-binding
RGG-box`, `Interaction with CTNNB1 and GLI3`. This script re-applies that filter to EVERY gene it
fetches rather than trusting the three that were checked by hand, and refuses to write any entry whose
description matches, printing what it dropped.

NUMBERING. Features come back in UniProt canonical coordinates. Four genes in this panel are screened
on a non-canonical isoform, so their positions are mapped with the verified piecewise maps from D-085
(BRCA1 139/140, HNRNPU 87/87, MED12 300/300) - the same maps VEP independently confirmed at 138 of 138
in tick 52. The stored ranges are in OUR numbering, so the oracle never has to convert at answer time.
"""
import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6")
OUT = os.path.join(BOX, "private", "uniprot_features.json")
MAPS = os.path.join(ROOT, "research", "proto5_canonical_offsets.json")
KEEP = ("Domain", "Region", "Binding site", "Active site", "Modified residue")
LEAKY = re.compile(r"disease|pathogen|cancer|carcinoma|syndrome|tumou?r|susceptib|risk|"
                   r"variant|mutation|clinical|patient|germline|somatic|oncogen", re.I)
UA = "functionfollowsform-annotation-build/1.0"


def get(url, tries=3):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": UA})
    for t in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 503) and t < tries - 1:
                time.sleep(5 * (t + 1))
                continue
            return None
        except Exception:                                             # noqa: BLE001
            if t < tries - 1:
                time.sleep(3)
                continue
            return None
    return None


def accession(gene):
    q = urllib.parse.quote(f'gene_exact:{gene} AND organism_id:9606 AND reviewed:true')
    d = get(f"https://rest.uniprot.org/uniprotkb/search?query={q}&fields=accession&size=1")
    r = (d or {}).get("results") or []
    return r[0].get("primaryAccession") if r else None


def to_ours(gene, pos, maps):
    """Canonical -> our screen numbering, inverting the D-085 piecewise map."""
    m = maps.get(gene)
    if not m:
        return pos
    j, off = m.get("junction"), m.get("late_offset") or 0
    if j is None or off == 0:
        return pos
    ours = pos - off
    return ours if ours >= j else pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    import csv
    genes = sorted({r["gene"] for r in csv.DictReader(
        open(os.path.join(BOX, "private", "lfc.csv"), encoding="utf-8"))})
    maps = json.load(open(MAPS, encoding="utf-8"))
    print(f"{len(genes)} genes with change-level data in this box")

    table, dropped, missing = {}, [], []
    for i, g in enumerate(genes, 1):
        acc = accession(g)
        if not acc:
            missing.append(g)
            print(f"  {i:>2}/{len(genes)} {g:<10} no reviewed human accession")
            continue
        if a.dry_run:
            print(f"  {i:>2}/{len(genes)} {g:<10} {acc}")
            continue
        d = get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"
                f"?fields=ft_domain,ft_region,ft_binding,ft_act_site,ft_mod_res")
        if not d:
            missing.append(g)
            print(f"  {i:>2}/{len(genes)} {g:<10} {acc}  fetch failed")
            continue
        feats = []
        for f in (d.get("features") or []):
            t = f.get("type")
            if t not in KEEP:
                continue
            desc = (f.get("description") or "").strip()
            if LEAKY.search(desc):
                dropped.append((g, t, desc))
                continue
            loc = f.get("location") or {}
            s = (loc.get("start") or {}).get("value")
            e = (loc.get("end") or {}).get("value")
            if not s:
                continue
            e = e or s
            feats.append({"type": t, "description": desc or None,
                          "start": to_ours(g, int(s), maps), "end": to_ours(g, int(e), maps)})
        if feats:
            table[g] = {"accession": acc, "n_features": len(feats), "features": feats}
        print(f"  {i:>2}/{len(genes)} {g:<10} {acc}  {len(feats)} features kept")
        time.sleep(0.3)

    if a.dry_run:
        print(f"\ndry run: {len(genes) - len(missing)} accessions resolved, nothing written")
        return 0

    payload = {
        "source": "UniProtKB REST, reviewed human entries, fetched 2026-12-02",
        "included_types": list(KEEP),
        "excluded_types": ["Natural variant"],
        "why_excluded": ("UniProt's natural-variant entries carry disease associations drawn from the "
                         "same curation this panel came from (Hanna 2021, ClinVar genes), so selling "
                         "them would sell a close proxy for the answer. Measured on the three graded "
                         "proteins they would have covered 61-95% of measurable positions: the "
                         "highest-coverage annotation is the forbidden one (D-122, D-123)."),
        "description_filter": ("Any feature whose description mentions disease, pathogenicity, cancer, "
                               "a syndrome, a patient, or a variant is dropped even from the included "
                               "types. Dropped count below; the three graded genes had zero (D-124)."),
        "numbering": ("Ranges are in THIS SCREEN'S numbering. Four genes are screened on a "
                      "non-canonical isoform and are mapped with the verified piecewise maps of D-085."),
        "dropped_by_description_filter": len(dropped),
        "genes_without_a_usable_entry": missing,
        "genes": table,
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(payload, open(OUT, "w", encoding="utf-8"), indent=1)
    print(f"\nwrote {OUT}")
    print(f"  {len(table)} genes with features, {len(missing)} without")
    print(f"  {len(dropped)} features dropped by the description filter")
    for g, t, d_ in dropped[:8]:
        print(f"    {g} [{t}] {d_[:70]!r}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
