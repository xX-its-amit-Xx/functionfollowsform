#!/usr/bin/env python
"""Per-residue structural and functional annotation for the screen genes.

WHAT EACH COLUMN PHYSICALLY MEANS, because a feature table whose columns are not
understood is a table nobody can argue with:

- **SASA, solvent-accessible surface area.** Roll a ball the size of a water
  molecule (radius 1.4 angstrom) over the protein's surface; the area its centre
  can reach, for a given residue, is that residue's SASA, in square angstrom.
  Computed here by the Shrake-Rupley algorithm, which approximates each atom's
  sphere by a mesh of test points and counts how many are not buried inside a
  neighbouring atom.
- **RSA, relative solvent accessibility.** SASA divided by the largest SASA that
  residue type could have if it were fully exposed. It is a fraction, so a large
  tryptophan and a small glycine become comparable. RSA near 0 = buried in the
  core; RSA near 1 = sticking out into water. This is the single most useful
  structural number for our purpose, because it decides which chemistry matters
  (D-014): extra side-chain bulk is destructive in a packed core and usually
  tolerated on the surface, while a charge flip matters most where the charge had
  a partner.
- **pLDDT.** AlphaFold's own confidence in each residue's local position, 0-100,
  stored in the B-factor column of its model. Below about 70 the local geometry is
  not trustworthy, and below 50 the residue is usually in a disordered region with
  no fixed position at all. An RSA computed from a pLDDT-30 residue is a number
  about a guess, so pLDDT is carried beside every structural value, never dropped.
- **Secondary structure.** Approximated from the backbone dihedral angles phi and
  psi (the two rotations that define the backbone's local shape), because no DSSP
  binary is available on this machine. Labelled `approx_` throughout. It is weaker
  than DSSP, which uses backbone hydrogen bonds; treat it as a hint, not evidence.
- **UniProt sequence features.** Curated annotations attached to residue ranges:
  active site, binding site, metal binding, modified residue, domain, region,
  motif. These are the only columns here that reflect measurement by people rather
  than computation.

A predicted structure is labelled predicted, every time: the AlphaFold version and
the per-residue pLDDT are recorded for every row.

Positions are translated through `features/position_map.json` before any
canonical-numbered annotation is read, so the four non-canonical genes (BRCA1,
HNRNPU, NF1, PELP1) are annotated correctly rather than skipped. Where a screen
position has no canonical counterpart at all, the structural and functional
columns are left empty and `annotation_usable` is false: the honest answer, not a
shifted guess. Every row records both coordinates, so a reader can always check.

Usage:  python features/annotate.py [GENE ...]      (default: the priority genes)
Reads:  features/reference_sequences.json, features/position_map.json
Writes: features/residue_annotation.csv, features/annotate_log.json
"""
import csv
import json
import os
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
UA = "python-urllib/residue-annotation"
PRIORITY = ["TFRC", "STEAP3", "FAS", "BRCA1"]

# Maximum solvent-accessible surface area per residue type, square angstrom.
# Theoretical set of Tien et al. 2013, "Maximum allowed solvent accessibilities of
# residues in proteins", PLoS ONE 8(11):e80635.
# PROVENANCE WARNING, recorded deliberately: these values are entered from the
# published table as known to the author of this script and have NOT been checked
# against the paper itself in this session. They are therefore marked UNVERIFIED in
# features/SOURCES.md. RSA is a ratio, so an error here scales a whole residue
# type's RSA and would bias any burial threshold. Verify before any published claim.
MAX_ASA_TIEN2013_THEORETICAL = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E",
    "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def get(url, accept="application/json", binary=False):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
    with urllib.request.urlopen(req, timeout=180) as r:
        data = r.read()
    return data if binary else data.decode("utf-8")


def uniprot_features(acc):
    """Curated residue-range annotations for an accession."""
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    j = json.loads(get(url))
    feats = []
    for f in j.get("features", []):
        loc = f.get("location", {})
        s = (loc.get("start") or {}).get("value")
        e = (loc.get("end") or {}).get("value")
        if s is None:
            continue
        feats.append({"type": f.get("type"), "start": s, "end": e if e is not None else s,
                      "description": (f.get("description") or "")[:200]})
    return feats, j.get("entryType", ""), (j.get("sequence") or {}).get("value", "")


def alphafold_model(acc, canonical_sequence=None):
    """Fetch the AlphaFold predicted structure for an accession.
    Returns (pdb_text, meta) or (None, meta) if there is no model."""
    url = f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"
    try:
        j = json.loads(get(url))
    except Exception as exc:  # noqa: BLE001
        return None, {"error": f"api: {exc!r}"}
    if not j:
        return None, {"error": "no AlphaFold entry"}
    # PREFER THE MODEL OF THE CANONICAL SEQUENCE; fall back to the longest only if there is none.
    # (D-196, correcting D-193.) `j[0]` was wrong - for P21359 it is a 593-residue isoform model, and
    # annotating NF1 from it covered 591 of 2,818 residues. But "take the longest" is ALSO wrong, and
    # measurably so: it would have switched 11 of 47 genes off their CANONICAL model onto a longer
    # ISOFORM model, BRCA1 (AF-P38398-F1 -> AF-P38398-7-F1) and MED12 among them - both graded by the
    # test box. An isoform that spans more residues is a DIFFERENT SEQUENCE, not a better model, and
    # the screen's positions are mapped to canonical numbering. Length is a tiebreak, never the test.
    # NF1 is the case the fallback exists for: canonical is 2,839 residues, above the single-fragment
    # limit, so no canonical model exists and the longest isoform (1,598) is genuinely the best there
    # is - which is why its remaining C-terminal mismatch must still be caught per residue downstream.
    canon = [x for x in j if canonical_sequence and x.get("uniprotSequence") == canonical_sequence]
    pool = canon or j
    e = max(pool, key=lambda x: (x.get("uniprotEnd") or 0))
    if len(j) > 1:
        print(f"  {acc}: {len(j)} AlphaFold entries; took {e.get('entryId')} "
              f"spanning 1-{e.get('uniprotEnd')} "
              f"({'matches canonical' if canon else 'NO canonical model - longest isoform'}; "
              f"others: {', '.join(str(x.get('uniprotEnd')) for x in j if x is not e)})",
              file=sys.stderr)
    meta = {"alphafold_entry": e.get("entryId"),
            "alphafold_version": e.get("latestVersion") or e.get("modelCreatedDate"),
            "model_created": e.get("modelCreatedDate"),
            "uniprot_start": e.get("uniprotStart"), "uniprot_end": e.get("uniprotEnd"),
            "pdb_url": e.get("pdbUrl")}
    if not meta["pdb_url"]:
        return None, {**meta, "error": "no pdbUrl"}
    try:
        return get(meta["pdb_url"], accept="chemical/x-pdb"), meta
    except Exception as exc:  # noqa: BLE001
        return None, {**meta, "error": f"pdb fetch: {exc!r}"}


def per_residue_structure(pdb_text):
    """Return {resnum: {aa, sasa, rsa, plddt, approx_ss, phi, psi}} from a PDB string."""
    import io
    import math
    import warnings
    from Bio.PDB import PDBParser, PPBuilder
    from Bio.PDB.SASA import ShrakeRupley
    warnings.filterwarnings("ignore")
    st = PDBParser(QUIET=True).get_structure("af", io.StringIO(pdb_text))
    model = st[0]
    ShrakeRupley().compute(model, level="R")  # per-residue SASA
    out = {}
    for ch in model:
        for res in ch:
            if res.id[0] != " ":
                continue
            aa = THREE_TO_ONE.get(res.get_resname())
            if aa is None:
                continue
            bs = [a.get_bfactor() for a in res]  # AlphaFold stores pLDDT here
            mx = MAX_ASA_TIEN2013_THEORETICAL.get(aa)
            sasa = float(res.sasa)
            out[res.id[1]] = {
                "aa": aa, "sasa": round(sasa, 2),
                "rsa": round(sasa / mx, 4) if mx else None,
                "plddt": round(sum(bs) / len(bs), 2) if bs else None,
                "phi": None, "psi": None, "approx_ss": "?",
            }
    # backbone dihedrals -> approximate secondary structure
    for pp in PPBuilder().build_peptides(model):
        angles = pp.get_phi_psi_list()
        for res, (phi, psi) in zip(pp, angles):
            n = res.id[1]
            if n not in out:
                continue
            if phi is None or psi is None:
                continue
            ph, ps = math.degrees(phi), math.degrees(psi)
            out[n]["phi"], out[n]["psi"] = round(ph, 1), round(ps, 1)
            if -160 <= ph <= -20 and -120 <= ps <= 50:
                ss = "approx_helix"
            elif -180 <= ph <= -40 and (90 <= ps <= 180 or -180 <= ps <= -150):
                ss = "approx_strand"
            else:
                ss = "approx_other"
            out[n]["approx_ss"] = ss
    return out


CACHE = os.path.join(HERE, "cache")

# BUMP THIS WHENEVER A CHANGE HERE WOULD CHANGE THE ROWS (D-194). The cache was keyed by gene name
# alone, so it had no way to know the code that filled it had changed: tick 131 fixed the model
# selection and the per-residue guard, tick 132 re-ran, and the run answered "NF1: cached" and
# reproduced the very rows the fix existed to change. A stored artifact whose validity depends on
# something it does not record is the same defect we found in a check note and in a stale deploy.
# A version integer and not a hash of this file, deliberately: a hash invalidates 48 genes and ~96
# network fetches for a comment or a rename, so it would be ignored or worked around within a week.
# This costs one deliberate edit and makes the decision explicit and reviewable in the diff.
#   1 - original: first AlphaFold entry (j[0]), no drop report
#   2 - longest AlphaFold entry by uniprotEnd; residue-mismatch drops counted and reported
ANNOTATE_VERSION = 3


def main():
    ref = json.load(open(os.path.join(HERE, "reference_sequences.json")))
    pmap = json.load(open(os.path.join(HERE, "position_map.json")))
    genes = sys.argv[1:] or PRIORITY
    if genes == ["ALL"]:
        genes = sorted(ref["genes"])
    os.makedirs(CACHE, exist_ok=True)
    dropped_mismatch = []   # (gene, screen pos, canonical pos, screen residue, model residue) - D-192
    rows, log = [], {"_built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                     "sasa_scale": "Tien et al. 2013 PLoS ONE 8(11):e80635, theoretical set "
                                   "(UNVERIFIED against the paper in this session)",
                     "secondary_structure": "approximated from backbone phi/psi; no DSSP binary "
                                            "available; weaker than DSSP, labelled approx_",
                     "genes": {}}
    for g in genes:
        ent = ref["genes"].get(g)
        if not ent:
            log["genes"][g] = {"error": "gene not in reference_sequences.json"}
            print(f"{g}: not in reference map", file=sys.stderr)
            continue
        # skip-if-done: each gene is a unit of work saved to disk, so an
        # interrupted run resumes instead of refetching 47 structures.
        gcache = os.path.join(CACHE, f"{g}.json")
        if os.path.exists(gcache):
            c = json.load(open(gcache))
            cv = c.get("annotate_version")
            if cv == ANNOTATE_VERSION:
                rows.extend(c["rows"])
                log["genes"][g] = c["log"]
                print(f"{g}: cached v{cv} ({len(c['rows'])} rows)", file=sys.stderr)
                continue
            # A cache entry from older code is not a cache hit. Say so rather than silently
            # refetching: the whole defect this fixes was a cache that looked like a hit.
            print(f"{g}: cache is v{cv}, code is v{ANNOTATE_VERSION} - REFETCHING", file=sys.stderr)
        acc = ent["uniprot_accession"]
        screen_seq = ent["sequence"]          # what the screen's positions count along
        is_canon = ent["is_canonical"]
        feats, etype, canon_seq = uniprot_features(acc)
        pdb, meta = alphafold_model(acc, canon_seq)
        struct = per_residue_structure(pdb) if pdb else {}
        # AlphaFold models the CANONICAL sequence. Check it, do not assume it.
        af_seq = "".join(struct[i]["aa"] for i in sorted(struct)) if struct else ""
        af_matches_canonical = bool(af_seq) and af_seq == canon_seq
        log["genes"][g] = {
            "accession": acc, "entry_type": etype,
            "screen_sequence_id": ent["sequence_id"], "screen_sequence_length": ent["length"],
            "screen_numbering_is_canonical": is_canon,
            "canonical_length": len(canon_seq),
            "alphafold": meta,
            "alphafold_residues": len(struct),
            "alphafold_sequence_equals_canonical": af_matches_canonical,
            "n_uniprot_features": len(feats),
            "feature_types": sorted({f["type"] for f in feats}),
        }
        print(f"{g} ({acc}): AF residues={len(struct)} "
              f"AF==canonical:{af_matches_canonical} uniprot_features={len(feats)} "
              f"canonical_numbering:{is_canon}", file=sys.stderr)
        # screen position -> canonical position. None for the identity case means
        # "same number"; an explicit null in the map means "no counterpart at all".
        gm = pmap["genes"][g]
        tr = gm["map"]

        def to_canonical(p):
            if gm["identity"]:
                return p
            return tr[p - 1] if 1 <= p <= len(tr) else None

        # emit one row per position of the SCREEN's sequence
        grows = []
        for pos in range(1, len(screen_seq) + 1):
            ref_aa = screen_seq[pos - 1]
            # structural/functional annotation is CANONICAL-numbered, so translate
            # first. cpos is None where this residue has no canonical counterpart.
            cpos = to_canonical(pos)
            s = struct.get(cpos) if cpos else None
            # REDUNDANT BUT KEPT, and the reason matters (D-194, correcting D-192). This file ALREADY
            # emits `structure_residue_matches_ref_aa` per row, ALREADY sets `annotation_usable` false
            # where it is false, and `backbone_geometry.py` ALREADY refuses such a row by name. The 19
            # NF1 rows at positions 574-592 were fenced off twice over and never reached a skill - so
            # the earlier claim that nothing acted on the check was WRONG. What this adds is not the
            # guard but the REPORT: a count and examples of what was discarded, where before you had
            # to join two tables to find out. Dropping the structure here also keeps a wrong value from
            # being written at all, rather than written and flagged. Do not mistake this for the
            # primary defence; the primary defence is the field above and the skill that reads it.
            if s is not None and s.get("aa") != ref_aa:
                dropped_mismatch.append((g, pos, cpos, ref_aa, s.get("aa")))
                s = None
            hits = [f for f in feats if f["start"] <= cpos <= f["end"]] if cpos else []
            agree = (s is not None and s["aa"] == ref_aa)
            grows.append({
                "gene": g, "position": pos, "ref_aa": ref_aa,
                "canonical_position": cpos,
                "uniprot_accession": acc,
                "screen_sequence_id": ent["sequence_id"],
                "screen_numbering_is_canonical": is_canon,
                "annotation_usable": bool(s is not None and agree),
                "structure_residue_matches_ref_aa": agree if s is not None else None,
                "sasa_A2": s["sasa"] if s else None,
                "rsa": s["rsa"] if s else None,
                "plddt": s["plddt"] if s else None,
                "structure_is_predicted": True if s else None,
                "alphafold_entry": meta.get("alphafold_entry"),
                "alphafold_version": meta.get("alphafold_version"),
                "approx_secondary_structure": s["approx_ss"] if s else None,
                "phi_deg": s["phi"] if s else None,
                "psi_deg": s["psi"] if s else None,
                "uniprot_feature_types": ";".join(sorted({h["type"] for h in hits})),
                "uniprot_feature_descriptions": " | ".join(
                    f"{h['type']}:{h['description']}" for h in hits if h["description"])[:500],
            })
        rows.extend(grows)
        with open(gcache, "w") as f:
            json.dump({"rows": grows, "log": log["genes"][g],
                       "annotate_version": ANNOTATE_VERSION}, f)
        time.sleep(0.4)

    out = os.path.join(HERE, "residue_annotation.csv")
    cols = list(rows[0].keys()) if rows else []
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    # THESE TWO KEYS MUST BE SET BEFORE THE LOG IS WRITTEN. They were added after it (D-195), so the
    # count printed to the terminal and the examples were never persisted: a run reported "dropped 7"
    # and `annotate_log.json` held no record of which 7. A report that exists only on a terminal that
    # has scrolled away is the same as no report, and this is the second time in three ticks that an
    # instrumentation line ran after the thing it was meant to describe had already been committed.
    log["residues_dropped_for_residue_mismatch"] = len(dropped_mismatch)
    log["residue_mismatch_examples"] = [
        {"gene": g, "screen_position": p, "canonical_position": c,
         "screen_residue": a, "model_residue": b}
        for g, p, c, a, b in dropped_mismatch[:40]]
    with open(os.path.join(HERE, "annotate_log.json"), "w") as f:
        json.dump(log, f, indent=1)
    usable = sum(1 for r in rows if r["annotation_usable"])
    print(f"wrote {out}: {len(rows)} rows, {usable} with usable structural annotation",
          file=sys.stderr)
    if dropped_mismatch:
        by_gene = {}
        for g, _p, _c, _a, _b in dropped_mismatch:
            by_gene[g] = by_gene.get(g, 0) + 1
        print(f"  dropped {len(dropped_mismatch)} residues whose model disagreed with the screen's "
              f"sequence: {by_gene}", file=sys.stderr)
    else:
        print("  dropped 0 residues for residue mismatch", file=sys.stderr)


if __name__ == "__main__":
    main()
