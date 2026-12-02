#!/usr/bin/env python
"""Harness adapter: exposes `sidechain_environment` as a tool the BroadBox agent can call.

SHAPE
-----
`harness/run_agent.py` wires the agent to the sandbox over MCP (Model Context Protocol, a
JSON-over-HTTP convention for giving a model a named tool with a typed input schema): it starts
`broadbox serve --for-helper` and passes the agent `--mcpConfig {"mcpServers":{"lab":...}}` with
`--allowedTools "mcp__lab__*"`.  A skill therefore has to arrive as that same thing: a name, a
description the agent reads word for word, a JSON input schema, and a function from arguments to
a JSON-serialisable result.  This file provides exactly those four and nothing else, in three
callable forms so it can be wired in whichever way the harness is extended:

  1. `TOOL_SPEC` + `call(arguments: dict) -> dict`
     Register directly with any MCP server (the dict matches MCP's `tools/list` entry shape:
     `name`, `description`, `inputSchema`).
  2. `python -P sidechain_environment_adapter.py '<json>'`  or  `... < request.json`
     One JSON object in, one JSON object out on stdout, exit 0.  A subprocess tool.
  3. `from sidechain_environment_adapter import call`
     In-process.

The description below is what the AGENT sees.  It is written for a reader who has only the
sandbox in front of it, so every abbreviation is spelled out, the number is labelled predicted and
computed, and the two things the tool is silent about are named in the description itself rather
than buried in the result -- an agent that never reads the result's `cannot_evaluate` field must
still not be able to misuse this tool.

TESTED
------
    python -P aiscientist/skills/sidechain_environment_adapter.py --selftest
Real output is in `aiscientist/skills/sidechain_environment.md`.
"""

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sidechain_environment import (  # noqa: E402
    sidechain_environment, SALT_BRIDGE_A, PDB_DIR_DEFAULT)

TOOL_NAME = "sidechain_environment"

# ---------------------------------------------------------------------------
# What the agent reads, word for word.
# ---------------------------------------------------------------------------
TOOL_DESCRIPTION = """\
Describe the physical surroundings of ONE amino-acid change, from the protein's own chemistry and
geometry. No perturbation data, no screen measurement, and NO ACCESS TO ANY ANSWER: this tool has
never seen a log fold change.

It returns three layers, each with its own abstention:

1. BACKBONE HYDROGEN BONDS (firmest). A hydrogen bond here is the Kabsch & Sander electrostatic
   energy between a backbone amide nitrogen-hydrogen group (the donor) and a backbone carbonyl
   carbon-oxygen group (the acceptor), in kilocalories per mole, counted as a bond below
   -0.5 kcal/mol. From that bond set the tool derives the secondary-structure code (H alpha-helix,
   G 3-10 helix, I pi-helix, E extended beta strand, B isolated bridge, T turn, '-' none), the
   element the residue sits in, its length, how far the residue is from the element's nearer end,
   and whether this residue's own backbone both donates and accepts a bond. The DSSP program is
   not installed on this machine, so the algorithm is implemented here from two readable
   descendants of the 1983 paper. THIS LAYER USES BACKBONE ATOMS ONLY, which is the part of a
   predicted model that the model's own confidence number actually scores.

2. BETA-BRANCH INTRODUCTION inside a hydrogen-bonded helix. A beta-branched side chain
   (isoleucine, valine, threonine) carries two carbons on the second carbon of the side chain,
   which restricts its rotation and, in a coiled helix, collides with the preceding turn's
   backbone. READ THIS BEFORE USING IT: this rule IS A MEASURED NEGATIVE RESULT. Its increment
   over a burial-plus-volume comparator is +0.0024 Matthews correlation coefficient (0.0336 ->
   0.0360, grouped 5-fold cross-validation by gene, 19,578 missense rows), and the control that
   kills it is that the same gate in BETA STRANDS, where the mechanism cannot physically operate,
   gives a HIGHER fatal-rate ratio (2.63) than in helices (1.60). Treat a firing here as a
   description of the residue's surroundings, NEVER as evidence that the change is damaging. Every
   response carries `verdict` and `measured_increment_mcc`; quote them if you quote the feature.

3. BURIED CHARGE INTRODUCTION against a NAMED partner at a MEASURED distance. The protein
   interior has an effective dielectric constant near 4-10 against water's roughly 80, so a pair
   of charges interacts about ten times more strongly when buried. The tool finds the reference
   residue's own charged group, names every oppositely charged residue within 4.0 angstrom
   nearest-heavy-atom distance with its residue number and distance, and fires only when the
   substitution turns that attraction into a repulsion. In this library that is reachable only as
   glutamate to lysine: the cytosine base editors reach 26 of 380 possible substitutions and
   glutamate-to-lysine is the only charge flip in either direction.

WHAT YOU MUST KNOW TO USE THE ANSWER CORRECTLY

* EVERY COORDINATE IS PREDICTED. The structures are AlphaFold monomer models. No experimental
  structure was consulted for any gene in this panel. `structure_is_predicted` is true in every
  response and the secondary-structure code is COMPUTED, not observed. When a PDB-evidenced
  UniProt element exists at the position it is returned separately, labelled observed, so you can
  see whether the two agree.
* SIDE-CHAIN ROTAMER ACCURACY IS NOT GUARANTEED and this tool is silent on it. The confidence
  number on a predicted model (pLDDT) scores the ALPHA-CARBON position. Layer 3's salt bridge
  depends on atoms three and four rotatable bonds away from that alpha carbon, predicted by a
  different part of the network that this confidence number does not score. A rotamer correct only
  to within 40 degrees moves a glutamate oxygen by over 1 angstrom, a quarter of the 4 angstrom
  budget. Layer 1 does not have this problem; layer 3 does.
* IT SAYS NOTHING ABOUT A PROTEIN-PROTEIN INTERFACE AS A MECHANISM. Over 2,181 fatal and 11,878
  non-fatal missense rows in this panel, an annotated interface is enriched among the fatal rows
  at only 1.15-fold, against 2.29-fold for a buried polar group and 2.15-fold for buried bulk.
  Destabilisation is the testable mechanism; an interface is not. If you want a named partner
  protein, buy that as an experiment; do not infer it from this tool.
* `no_partner_found` IS NOT "NO SALT BRIDGE". The models are single chains. 24 of 114 such
  glutamate-to-lysine positions sit at an annotated protein-protein interface, where the partner
  would be on the other chain, a 2.6-fold enrichment over positions where a partner was found.
  The measure is "no partner in this single-chain predicted model".
* A NON-FIRING ANSWER IS NOT EVIDENCE THAT THE CHANGE IS TOLERATED. The assay is one-sided: a
  near-zero log fold change cannot be told apart from "never edited", at an editing-failure rate
  of roughly a third. This tool abstains; it does not vote the other way.
* IT IS NOT INDEPENDENT OF A CONSERVATION TOOL. AlphaFold is driven by sequence alignments, so a
  predicted contact partly encodes co-evolution between the two positions. If this tool and a
  conservation tool agree, that is ONE estimate, not two.
* `damage_order_score` IS AN ORDERING, NOT A PROBABILITY AND NOT A FITTED PREDICTOR. No log fold
  change was read in choosing its three values. Do not treat 0.3 as "30% likely fatal".

APPLICABILITY, measured over the 19,578 missense rows of this panel: the tool has something to say
about 4,445 of them (22.7%), spanning 9 of the 28 substitution types the base editors produce --
3,659 isoleucine introductions plus 786 buried charge introductions. Outside that domain it
returns `in_applicability_domain: false` with the reason. It fires on 186 rows / 31 distinct
changes / 16 genes for layer 3 at usable pair confidence, and on 84 rows / 14 distinct changes for
layer 2 (which is the negative result above). Those are counts of rows, NOT hit rates.

NO VALIDATION SCORE EXISTS YET. The validation box this project requires for scoring has not been
built, so no number is quoted against the pooled ceiling of +0.441 Matthews correlation
coefficient. Nothing in this tool was tuned against any test box.
"""

TOOL_SPEC = {
    "name": TOOL_NAME,
    "description": TOOL_DESCRIPTION,
    "inputSchema": {
        "type": "object",
        "properties": {
            "gene": {"type": "string",
                     "description": "HGNC gene symbol, e.g. BAX, RNH1, EEF2."},
            "position": {"type": "integer",
                         "description": "Residue position in the SCREEN's numbering. The tool "
                                        "resolves the UniProt canonical position itself; four "
                                        "genes are not canonical and the offset is real."},
            "alt_aa": {"type": "string", "minLength": 1, "maxLength": 1,
                       "description": "The substituted (replacement) amino acid, one letter."},
            "ref_aa": {"type": "string", "minLength": 1, "maxLength": 1,
                       "description": "The reference amino acid, one letter. Optional: resolved "
                                      "from the screen table when the position is measured."},
            "canonical_position": {
                "type": "integer",
                "description": "Optional. Only needed for a position that is not in the screen "
                               "table in a gene that is not UniProt canonical."},
            "criterion": {"type": "string", "enum": ["nearest_atom", "centroid"],
                          "description": "Which salt-bridge distance decides the call. The origin "
                                         "paper's wording is ambiguous between the two and they "
                                         "disagree on 48 of 336 rows, so the response always "
                                         "names which was used. Default nearest_atom."},
            "cutoff_A": {"type": "number",
                         "description": "Salt-bridge distance cut-off in angstrom. Default 4.0, a "
                                        "convention from Barlow & Thornton 1983, not an optimum; "
                                        "the 3.0-6.0 sweep is a smooth ramp with no natural "
                                        "break."},
        },
        "required": ["gene", "position", "alt_aa"],
    },
}


# ---------------------------------------------------------------------------
def call(arguments):
    """Run the skill for one change.  Returns a JSON-serialisable dict, never raises for bad input.

    On a malformed or unanswerable request it returns {"ok": false, "error": ...} with the reason
    in the agent's own reading, rather than an exception the harness would have to interpret.
    """
    if not isinstance(arguments, dict):
        return {"ok": False, "error": "arguments must be a JSON object"}
    gene = (arguments.get("gene") or "").strip()
    alt = (arguments.get("alt_aa") or "").strip().upper()
    pos = arguments.get("position")
    if not gene:
        return {"ok": False, "error": "gene is required"}
    if not alt or len(alt) != 1 or alt not in "ACDEFGHIKLMNPQRSTVWY":
        return {"ok": False, "error": "alt_aa must be one of the twenty standard amino-acid "
                                      "letters; got %r" % (arguments.get("alt_aa"),)}
    try:
        pos = int(pos)
    except (TypeError, ValueError):
        return {"ok": False, "error": "position must be an integer; got %r" % (pos,)}
    crit = arguments.get("criterion") or "nearest_atom"
    if crit not in ("nearest_atom", "centroid"):
        return {"ok": False, "error": "criterion must be nearest_atom or centroid"}
    try:
        cut = float(arguments.get("cutoff_A") or SALT_BRIDGE_A)
    except (TypeError, ValueError):
        return {"ok": False, "error": "cutoff_A must be a number"}
    try:
        ans = sidechain_environment(
            gene, pos, alt,
            ref_aa=arguments.get("ref_aa"),
            canonical_position=arguments.get("canonical_position"),
            pdb_dir=arguments.get("pdb_dir") or PDB_DIR_DEFAULT,
            criterion=crit, cutoff_A=cut)
    except FileNotFoundError as e:
        return {"ok": False, "error": "an input file this tool needs is missing: %s. The "
                                      "AlphaFold models are not in the repository; they are "
                                      "re-downloadable with "
                                      "aiscientist/track1-firstprinciples/scripts/"
                                      "Q4-fetch_models.py." % e}
    except Exception as e:                                           # noqa: BLE001
        return {"ok": False, "error": "%s: %s" % (type(e).__name__, e)}

    if ans.get("error"):
        return {"ok": False, "error": ans["error"], "notes": ans.get("notes", [])}

    l1 = ans["layer1_hbond_environment"]
    l2 = ans["layer2_beta_branch_in_hbonded_element"]
    l3 = ans["layer3_buried_charge_partner"]
    return {
        "ok": True,
        "tool": TOOL_NAME,
        "change": "%s %s%d%s" % (ans["gene"], ans["ref_aa"], ans["position"], ans["alt_aa"]),
        "in_applicability_domain": ans["in_applicability_domain"],
        "fires": ans["fires"],
        "mechanism": ans["mechanism"],
        "damage_order_score": ans["damage_order_score"],
        "damage_order_score_is_not_a_probability": ans["damage_order_score_meaning"],
        "confidence": ans["confidence"],

        "backbone_hydrogen_bonds": ({
            "available": False, "why": l1.get("reason")} if not l1.get("available") else {
            "available": True,
            "secondary_structure_code": l1["dssp_code"],
            "secondary_structure_meaning": l1["dssp_code_meaning"],
            "element": l1["element"],
            "n_donated": l1["n_backbone_hbonds_donated"],
            "n_accepted": l1["n_backbone_hbonds_accepted"],
            "partners_donated_to": l1["hbonds_donated"],
            "partners_accepted_from": l1["hbonds_accepted"],
            "strongest_kcal_per_mol": l1["strongest_hbond_kcal_per_mol"],
            "backbone_hydrogen_bond_satisfied": l1["backbone_hbond_satisfied"],
            "label": "COMPUTED from a PREDICTED structure, using backbone atoms only",
            "plddt_backbone_confidence": l1["plddt_backbone"],
        }),
        "observed_uniprot_helix_element": ans["observed_uniprot_helix_element"],

        "beta_branch_in_hbonded_element": {
            "fires": l2["fires"],
            "abstain_reason": l2["abstain_reason"],
            "VERDICT": l2["verdict"],
            "measured_increment_mcc": l2["measured_increment_mcc"],
            "measured_increment_comparator": l2["measured_increment_comparator"],
            "helix_propensity_penalty_kcal_per_mol": l2["propensity_penalty_kcal_per_mol"],
            "helix_propensity_penalty_second_scale_kcal_per_mol":
                l2["propensity_penalty_second_scale_kcal_per_mol"],
            "two_scales_disagree_in_sign": l2["scale_disagreement"],
            "scale_disagreement_note": l2.get("scale_disagreement_note"),
            "propensity_source": l2["helix_scale_primary"],
            "propensity_numbers_from": l2["helix_scale_numbers_from"],
            "propensity_read_method": l2["helix_scale_read_method"],
            "propensity_host_system": l2["helix_scale_host_system"],
            "propensity_units": l2["helix_scale_units"],
            "scales_never_averaged": l2["never_averaged"],
            "single_guide_warning": l2.get("single_guide_warning"),
        },

        "buried_charge_partner": {
            "applicable": l3["applicable"],
            "fires": l3["fires"],
            "call": l3["call"],
            "abstain_reason": l3["abstain_reason"],
            "named_partners": l3["partners"],
            "weak_histidine_partners_excluded_from_the_call": l3["weak_histidine_partners"],
            "criterion_used": l3["criterion"],
            "criterion_provenance": l3["criterion_note"],
            "rsa_predicted": l3["rsa_predicted"],
            "burial_depth_heavy_atoms_within_10A": l3.get("n_heavy_atoms_within_10A"),
            "pair_confidence_tier": l3.get("pair_confidence_tier"),
            "min_plddt_site_and_partners": l3.get("min_plddt_site_and_partners"),
            "pae_max_A": l3.get("pae_max_A"),
            "mechanism": l3.get("mechanism"),
            "limits": l3.get("limits"),
        },

        "structure_is_predicted": True,
        "could_not_evaluate": ans["cannot_evaluate"],
        "notes": ans["notes"],
        "score_against_ceiling": ans["score_against_ceiling"],
    }


# ---------------------------------------------------------------------------
def _selftest():
    fails = []

    def check(name, ok, detail=""):
        print(("PASS  " if ok else "FAIL  ") + name + (("  -- " + detail) if detail else ""))
        if not ok:
            fails.append(name)

    r = call({"gene": "RNH1", "position": 231, "alt_aa": "K"})
    check("A1 RNH1 E231K fires with a named partner at a measured distance",
          r["ok"] and r["buried_charge_partner"]["fires"]
          and r["buried_charge_partner"]["named_partners"][0]["resname"] == "LYS",
          json.dumps(r["buried_charge_partner"]["named_partners"]))
    check("A2 the result is JSON-serialisable", bool(json.dumps(r)))
    check("A3 structure labelled predicted and both silences named",
          r["structure_is_predicted"] is True
          and any("interface" in c for c in r["could_not_evaluate"])
          and any("rotamer" in c for c in r["could_not_evaluate"]))

    r = call({"gene": "BAX", "position": 20, "alt_aa": "I"})
    check("A4 BAX M20I carries the beta-branch VERDICT and its measured increment",
          r["beta_branch_in_hbonded_element"]["VERDICT"].startswith("NEGATIVE")
          and r["beta_branch_in_hbonded_element"]["measured_increment_mcc"] == 0.0024,
          "fires=%s" % r["beta_branch_in_hbonded_element"]["fires"])
    check("A5 layer 1 reports the hydrogen bonds it found",
          r["backbone_hydrogen_bonds"]["available"]
          and r["backbone_hydrogen_bonds"]["n_donated"] >= 1,
          "code=%s strongest=%s kcal/mol" % (
              r["backbone_hydrogen_bonds"]["secondary_structure_code"],
              r["backbone_hydrogen_bonds"]["strongest_kcal_per_mol"]))

    r = call({"gene": "BAX", "position": 20, "alt_aa": "L"})
    check("A6 out of domain is said so, not guessed at",
          r["ok"] and r["in_applicability_domain"] is False and r["fires"] is False
          and r["damage_order_score"] == 0.0)

    r = call({"gene": "BRCA2", "position": 100, "alt_aa": "I"})
    check("A7 a gene with no model abstains and names the gap",
          r["ok"] and not r["backbone_hydrogen_bonds"]["available"]
          and "no_model" in r["backbone_hydrogen_bonds"]["why"],
          r["backbone_hydrogen_bonds"]["why"])

    for bad, why in (({"gene": "BAX", "position": 20, "alt_aa": "Z"}, "bad amino acid"),
                     ({"gene": "BAX", "position": "x", "alt_aa": "I"}, "bad position"),
                     ({"gene": "", "position": 20, "alt_aa": "I"}, "missing gene"),
                     ("not a dict", "wrong type")):
        r = call(bad)
        check("A8 malformed request (%s) returns ok:false, not an exception" % why,
              r["ok"] is False and bool(r["error"]), r["error"])

    check("A9 TOOL_SPEC has the MCP tools/list shape",
          set(TOOL_SPEC) == {"name", "description", "inputSchema"}
          and TOOL_SPEC["inputSchema"]["required"] == ["gene", "position", "alt_aa"])
    d = TOOL_SPEC["description"]
    check("A10 the agent-facing description names the negative result, the predicted label, the "
          "interface silence and the rotamer silence",
          "NEGATIVE RESULT" in d and "PREDICTED" in d and "1.15-fold" in d
          and "ROTAMER ACCURACY IS NOT GUARANTEED" in d and "NOT EVIDENCE THAT THE CHANGE IS "
          "TOLERATED" in d)

    print("\n%d of %d adapter tests passed." % (13 - len(fails), 13))
    return 1 if fails else 0


def main(argv):
    if argv and argv[0] == "--selftest":
        return _selftest()
    if argv and argv[0] == "--spec":
        print(json.dumps(TOOL_SPEC, indent=1))
        return 0
    raw = argv[0] if argv else sys.stdin.read()
    try:
        args = json.loads(raw)
    except ValueError as e:
        print(json.dumps({"ok": False, "error": "request is not valid JSON: %s" % e}))
        return 0
    print(json.dumps(call(args), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
