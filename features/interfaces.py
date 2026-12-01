#!/usr/bin/env python
"""Interface residues from EXPERIMENTAL structures of complexes, not from monomer models.

WHY THIS IS THE MOST IMPORTANT MISSING COLUMN (D-304). An AlphaFold model is a
single chain with no partner bound. A residue that sits at a protein-protein
interface is therefore modelled as it looks ALONE: sticking out into solvent. Only
when the partner arrives does it become buried, against the partner's surface
rather than against its own protein's core. So a burial rule computed on a monomer
reads an interface residue as "exposed, unconstrained, probably tolerant" - the
exact opposite of the truth, because that residue may be the one holding an
essential complex together. The feature is not weak here; it is blind by
construction, and no improvement in model confidence can fix it. Only a structure
that actually contains the partner can.

The brief warned this column might not be fillable: STRING gives binding partners
but not which residues touch. The route that does work is PDBe's own aggregation,
which maps experimentally observed contacts from every PDB structure of a protein
back onto that protein's UniProt sequence, per partner. So the numbering arrives in
the coordinate system we already reconciled (D-300), and the evidence is a measured
structure rather than a prediction.

TWO DISTINCTIONS THE DATA FORCES, and getting them wrong would invent signal:

1. **Self versus other.** A protein's largest "partner" is often itself. For FAS
   that is real biology, not an artefact: death domains oligomerise, and the
   death-inducing signalling complex is built from many copies. A self-interface is
   a genuine interface, but it answers a different question from a heterodimeric
   one, so it is labelled separately rather than merged.

2. **Biological partner versus crystallisation tool.** Antibody Fab fragments,
   nanobodies and the like appear as partners because they were used to make the
   protein crystallise or to stabilise it for imaging. The contact is real; the
   partnership is not. These are flagged and excluded from the biological-interface
   flag, while still being reported, because a residue an antibody binds is usually
   genuinely exposed and that is itself useful information.

Ligand and metal sites are collected in the same pass, since they come from the
same endpoint and answer the neighbouring question: a residue contacting a
cofactor, nucleotide or metal ion is functionally loaded in a way no burial
calculation would reveal.

Usage:  python features/interfaces.py
Reads:  features/reference_sequences.json, features/position_map.json,
        features/_screen_positions.json
Writes: features/interface_residues.json, features/interface_residues.csv,
        features/interfaces.md
Source: PDBe Graph API, https://www.ebi.ac.uk/pdbe/graph-api/uniprot/{endpoint}/{accession}
        Residue numbering is UniProt canonical, which is what the endpoint returns.
"""
import csv
import json
import os
import re
import sys
import time
import urllib.request
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
UA = "python-urllib/interface-residues"
BASE = "https://www.ebi.ac.uk/pdbe/graph-api/uniprot"
CACHE = os.path.join(HERE, "cache", "interfaces")

# Names that indicate a laboratory reagent rather than a physiological partner.
TOOL_PATTERNS = [
    r"\bfab\b", r"\bfv\b", r"\bscfv\b", r"nanobody", r"\bvhh\b",
    r"immunoglobulin", r"antibody", r"heavy chain", r"light chain",
    r"\bigg\b", r"maltose[- ]binding", r"lysozyme", r"\bgfp\b",
    r"green fluorescent", r"\bdarpin\b", r"monobody", r"affibody",
    r"\bsybody\b", r"legobody", r"\bmbp\b",
]


def is_tool(name):
    n = (name or "").lower()
    return any(re.search(p, n) for p in TOOL_PATTERNS)


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch(acc, endpoint):
    """Cached per (accession, endpoint): each is a unit of work saved to disk."""
    os.makedirs(CACHE, exist_ok=True)
    p = os.path.join(CACHE, f"{acc}.{endpoint}.json")
    if os.path.exists(p):
        return json.load(open(p))
    try:
        j = get(f"{BASE}/{endpoint}/{acc}")
        out = {"ok": True, "data": (j.get(acc) or {}).get("data", [])}
    except Exception as exc:  # noqa: BLE001 - report, never guess
        out = {"ok": False, "error": repr(exc), "data": []}
    with open(p, "w") as f:
        json.dump(out, f)
    time.sleep(0.3)
    return out


def expand(residues):
    """PDBe returns ranges as startIndex..endIndex in UniProt numbering."""
    out = set()
    for r in residues or []:
        s, e = r.get("startIndex"), r.get("endIndex")
        if s is None:
            continue
        if e is None:
            e = s
        if e - s > 10000:
            continue
        out.update(range(int(s), int(e) + 1))
    return out


def main():
    ref = json.load(open(os.path.join(HERE, "reference_sequences.json")))["genes"]
    pmap = json.load(open(os.path.join(HERE, "position_map.json")))["genes"]
    spos = json.load(open(os.path.join(HERE, "_screen_positions.json")))

    result = {"_meta": {
        "source": "PDBe Graph API, www.ebi.ac.uk/pdbe/graph-api/uniprot/"
                  "{interface_residues,ligand_sites}/{accession}",
        "numbering": "UniProt canonical, as returned by the endpoint; translated to "
                     "screen numbering through features/position_map.json",
        "evidence": "experimentally determined structures aggregated by PDBe - measured "
                    "contacts, not predictions",
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tool_partner_patterns": TOOL_PATTERNS,
    }, "genes": {}}
    rows = []

    for gene in sorted(ref):
        acc = ref[gene]["uniprot_accession"]
        gm = pmap[gene]

        # canonical position -> screen position (inverse of position_map)
        if gm["identity"]:
            def to_screen(c):
                return c if 1 <= c <= gm["screen_length"] else None
        else:
            inv = {}
            for i, c in enumerate(gm["map"]):
                if c is not None:
                    inv[c] = i + 1

            def to_screen(c, _inv=inv):
                return _inv.get(c)

        iface = fetch(acc, "interface_residues")
        lig = fetch(acc, "ligand_sites")

        partners = []
        bio_res, self_res, tool_res = set(), set(), set()
        # per canonical residue -> which named partners contact it. This is what
        # lets a causal chain say WHICH contact is lost, rather than only that the
        # residue is "at an interface".
        res_partners = defaultdict(list)
        for e in iface["data"]:
            name = e.get("name") or e.get("accession") or "unknown"
            res = expand(e.get("residues"))
            p_acc = e.get("accession")
            self_p = (p_acc == acc) or (name == ref[gene].get("protein_name"))
            tool = is_tool(name)
            partners.append({"partner": name, "partner_accession": p_acc,
                             "n_residues": len(res), "is_self": bool(self_p),
                             "is_crystallisation_tool": bool(tool),
                             "residues_canonical": sorted(res)})
            kind = "tool" if tool else ("self" if self_p else "bio")
            for c in res:
                res_partners[c].append({"partner": name, "accession": p_acc, "kind": kind})
            if tool:
                tool_res |= res
            elif self_p:
                self_res |= res
            else:
                bio_res |= res

        ligands = []
        lig_res, metal_res = set(), set()
        res_ligands = defaultdict(list)
        for e in lig["data"]:
            name = e.get("name") or e.get("accession") or "unknown"
            res = expand(e.get("residues"))
            for c in res:
                res_ligands[c].append(name)
            metal = bool(re.search(r"\bion\b|zinc|magnesium|calcium|manganese|iron|"
                                   r"copper|cadmium|nickel|cobalt|potassium|sodium",
                                   name.lower()))
            ligands.append({"ligand": name, "n_residues": len(res), "is_metal_or_ion": metal})
            if metal:
                metal_res |= res
            else:
                lig_res |= res

        measured = sorted({p for p, _ in spos[gene]})

        def canon(p, _gm=gm):
            """Screen position -> canonical position, or None.

            A position can legitimately sit one past the last residue: BRCA1
            carries a measured change at position 1885 with reference amino acid
            '*' on an 1884-residue protein, which is an edit to the STOP CODON
            itself (a stop-loss, extending the protein). It is real data with no
            residue to annotate, so it maps to None rather than raising."""
            if p < 1:
                return None
            if _gm["identity"]:
                return p if p <= _gm["screen_length"] else None
            m = _gm["map"]
            return m[p - 1] if p <= len(m) else None

        hits = {"biological_interface": 0, "self_interface": 0, "tool_contact": 0,
                "ligand_site": 0, "metal_or_ion_site": 0}
        for p in measured:
            c = canon(p)
            if c is None:
                continue
            if c in bio_res:
                hits["biological_interface"] += 1
            if c in self_res:
                hits["self_interface"] += 1
            if c in tool_res:
                hits["tool_contact"] += 1
            if c in lig_res:
                hits["ligand_site"] += 1
            if c in metal_res:
                hits["metal_or_ion_site"] += 1

        result["genes"][gene] = {
            "uniprot_accession": acc,
            "interface_api_ok": iface["ok"], "ligand_api_ok": lig["ok"],
            "interface_api_error": iface.get("error"), "ligand_api_error": lig.get("error"),
            "n_partners_total": len(partners),
            "n_partners_biological": sum(1 for p in partners
                                         if not p["is_self"] and not p["is_crystallisation_tool"]),
            "n_partners_self": sum(1 for p in partners if p["is_self"]),
            "n_partners_tool": sum(1 for p in partners if p["is_crystallisation_tool"]),
            "partners": sorted(partners, key=lambda p: -p["n_residues"])[:25],
            "ligands": sorted(ligands, key=lambda l: -l["n_residues"])[:25],
            "n_residues_biological_interface": len(bio_res),
            "n_residues_self_interface": len(self_res),
            "n_measured_positions": len(measured),
            "measured_position_hits": hits,
        }

        # per-residue rows, in SCREEN numbering, for every measured position
        for p in measured:
            c = canon(p)
            rows.append({
                "gene": gene, "position": p, "canonical_position": c,
                "uniprot_accession": acc,
                "at_biological_interface": None if c is None else (c in bio_res),
                "at_self_interface": None if c is None else (c in self_res),
                "contacts_crystallisation_tool_only": None if c is None else (
                    c in tool_res and c not in bio_res and c not in self_res),
                "at_ligand_site": None if c is None else (c in lig_res),
                "at_metal_or_ion_site": None if c is None else (c in metal_res),
                "interface_evidence": "PDBe experimental structures" if iface["ok"] else "none",
                "n_partners_biological": sum(
                    1 for pt in partners
                    if not pt["is_self"] and not pt["is_crystallisation_tool"]),
                # WHICH partners, so a causal chain can name the contact that is lost
                "biological_partners_at_this_residue": "; ".join(
                    p["partner"] for p in res_partners.get(c, []) if p["kind"] == "bio"),
                "biological_partner_accessions": "; ".join(
                    p["accession"] or "" for p in res_partners.get(c, []) if p["kind"] == "bio"),
                "self_partner_at_this_residue": "; ".join(
                    p["partner"] for p in res_partners.get(c, []) if p["kind"] == "self"),
                "tool_partners_at_this_residue": "; ".join(
                    p["partner"] for p in res_partners.get(c, []) if p["kind"] == "tool"),
                "ligands_at_this_residue": "; ".join(res_ligands.get(c, [])),
                # Provenance, per the brief: observed or predicted, every time.
                "annotation_is_observed_not_predicted": True if iface["ok"] else None,
                "read_method": "FULL (PDBe Graph API record read by script)" if iface["ok"]
                               else "NOT-OPENED",
                # Leakage, per D-025: an agent with a browser can reach this in one
                # query, so it is worthless as a scored answer and valuable only as
                # one link whose assembly into a chain is what gets scored.
                "agent_findable_in_one_query": True,
            })
        print(f"{gene} ({acc}): partners={len(partners)} "
              f"(bio {result['genes'][gene]['n_partners_biological']}, "
              f"self {result['genes'][gene]['n_partners_self']}, "
              f"tool {result['genes'][gene]['n_partners_tool']}) "
              f"measured-at-bio-interface {hits['biological_interface']}/{len(measured)}",
              file=sys.stderr)

    with open(os.path.join(HERE, "interface_residues.json"), "w") as f:
        json.dump(result, f, indent=1)
    with open(os.path.join(HERE, "interface_residues.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # ---- roll-up
    tot_meas = sum(v["n_measured_positions"] for v in result["genes"].values())
    tot_bio = sum(v["measured_position_hits"]["biological_interface"]
                  for v in result["genes"].values())
    tot_self = sum(v["measured_position_hits"]["self_interface"]
                   for v in result["genes"].values())
    tot_lig = sum(v["measured_position_hits"]["ligand_site"] for v in result["genes"].values())
    tot_met = sum(v["measured_position_hits"]["metal_or_ion_site"]
                  for v in result["genes"].values())
    no_struct = [g for g, v in result["genes"].items() if v["n_partners_total"] == 0]
    result["_summary"] = {
        "measured_positions": tot_meas,
        "at_biological_interface": tot_bio,
        "at_self_interface": tot_self,
        "at_ligand_site": tot_lig,
        "at_metal_or_ion_site": tot_met,
        "genes_with_no_pdb_partner_data": sorted(no_struct),
        "measure": "a measured screen position whose UniProt-canonical equivalent is "
                   "listed by PDBe as contacting that partner class in at least one "
                   "experimentally determined structure",
    }
    with open(os.path.join(HERE, "interface_residues.json"), "w") as f:
        json.dump(result, f, indent=1)

    s = result["_summary"]
    L = ["# Interface residues from experimental complexes", "",
         "**The column the brief warned might not be fillable. It is fillable, and it matters more than",
         "any other feature here.**", "",
         "## Why a monomer model cannot answer this", "",
         "An AlphaFold model contains one chain and no partner. A residue at a protein-protein interface is",
         "therefore modelled as it looks alone: sticking out into solvent. It becomes buried only when the",
         "partner arrives, against the partner's surface rather than its own protein's core. So a burial",
         "rule computed on a monomer calls an interface residue *exposed, unconstrained, probably",
         "tolerant* - the opposite of the truth, when that residue may be the one holding an essential",
         "complex together. The feature is not weak there, it is **blind by construction**, and no gain in",
         "model confidence can repair it (D-304). Only a structure containing the partner can.", "",
         "STRING gives binding partners but not which residues touch, which is why the brief flagged this",
         "column as possibly unfillable. The route that works is PDBe's aggregation of experimentally",
         "observed contacts, mapped back onto the UniProt sequence per partner - so the numbering arrives",
         "in the coordinate system already reconciled in D-300, and the evidence is a measured structure",
         "rather than a prediction.", "",
         "## Two distinctions the data forces", "",
         "**Self versus other.** A protein's largest partner is often itself. For FAS that is real biology:",
         "death domains oligomerise, and the death-inducing signalling complex is built from many copies. A",
         "self-interface is a genuine interface but answers a different question, so it is counted",
         "separately rather than merged.", "",
         "**Biological partner versus crystallisation tool.** Antibody Fab fragments, nanobodies and",
         "maltose-binding-protein fusions appear as partners because they were used to make the protein",
         "crystallise or to stabilise it for imaging. The contact is real; the partnership is not. These are",
         "flagged and excluded from the biological-interface column, but still reported - a residue an",
         "antibody binds is usually genuinely exposed, which is itself informative.", "",
         "## Coverage of our measured positions", "",
         f"Measure: {s['measure']}", "",
         f"- Measured screen positions: **{tot_meas}**",
         f"- At a **biological** protein-protein interface: **{tot_bio}** ({tot_bio / tot_meas:.1%})",
         f"- At a **self** (homo-oligomeric) interface: **{tot_self}** ({tot_self / tot_meas:.1%})",
         f"- At a ligand or cofactor site: **{tot_lig}** ({tot_lig / tot_meas:.1%})",
         f"- At a metal or ion site: **{tot_met}** ({tot_met / tot_meas:.1%})",
         f"- Genes with no PDB partner data at all: **{len(no_struct)}** "
         f"{'(' + ', '.join(no_struct) + ')' if no_struct else ''}", "",
         "## Per gene", "",
         "| gene | accession | biological partners | self | tool | measured positions | at bio interface | at self interface | at ligand | at metal |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for g in sorted(result["genes"]):
        v = result["genes"][g]
        h = v["measured_position_hits"]
        L.append(f"| {g} | {v['uniprot_accession']} | {v['n_partners_biological']} | "
                 f"{v['n_partners_self']} | {v['n_partners_tool']} | "
                 f"{v['n_measured_positions']} | {h['biological_interface']} | "
                 f"{h['self_interface']} | {h['ligand_site']} | {h['metal_or_ion_site']} |")
    L += ["", "Per-residue table: `features/interface_residues.csv`, in SCREEN numbering with the",
          "canonical position beside it. Full partner and ligand lists: `features/interface_residues.json`.", ""]
    with open(os.path.join(HERE, "interfaces.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
