#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""backbone_geometry_adapter.py -- the harness adapter for the Ramachandran layer.

WHAT THIS IS
------------
The sandbox's agent cannot read this repository, and must not: an agent handed our
curated files would be tested on our data rather than on its own reasoning
(`INTEGRATION.md`, "Knowledge layer to the agent, not to the box"). So the skill is
served as a TOOL. The agent sends a list of amino-acid changes and gets back, per
change, a three-valued call, a reason naming the geometry, the phi/psi/pLDDT used,
its confidence, and an explicit list of what the tool could not evaluate.

WHICH SIDE OF THE WALL IT GOES ON
---------------------------------
The AGENT side, exactly like `knowledge/priors/`. It is NOT mounted inside a scored
box. It carries no log fold change, no fatal label and no guide count -- the skill
is forbidden to read them (assertion A8 in `backbone_geometry.py`) and so is this
adapter -- so it cannot leak an answer even if it were mounted by mistake. What it
can do is hand the agent a prior, which is the whole point of Track 1.

CALL IT THREE WAYS
------------------
1. In process:
       from backbone_geometry_adapter import handle
       handle({"changes": [{"gene": "ARNT", "position": 371,
                            "ref_aa": "G", "alt_aa": "N"}]})

2. As a subprocess, JSON on stdin, JSON on stdout:
       echo '{"changes":[{"gene":"ARNT","position":371,"ref_aa":"G","alt_aa":"N"}]}' \
         | python -P aiscientist/skills/adapters/backbone_geometry_adapter.py

3. As an MCP tool: `TOOL_SCHEMA` below is the JSON-Schema descriptor, so whoever
   wires `harness/run_agent.py`'s `--agent-cmd` to a local MCP server has the shape
   ready and does not have to infer it from this docstring.

THE REQUEST
-----------
    {"changes":  [{"gene": str, "position": int, "ref_aa": str, "alt_aa": str}, ...],
     "options":  {                                  # all optional
        "plddt_floor": 70.0,                        # D-020's floor
        "include_ileval": false,                    # the three types no queen researched
        "strained_collapse": "abstain",             # abstain | fatal | tolerated
        "enable_proline_tolerated_branch": false    # Q2 says keep this OFF
     }}

THE RESPONSE
------------
    {"verdicts": [...], "grounded_in": ..., "cannot_say": ..., "scope": ...,
     "options_used": ..., "n_requested": ..., "n_answered": ..., "n_refused": ...}

Each verdict carries `call`, `reason`, `confidence`, `inputs_used` (phi, psi, pLDDT,
RSA, the two contour densities and the two plot names), `cannot_evaluate`, and
`in_declared_scope`. No file path, no repository content, and no number without the
measure that produced it.

TEST ACTUALLY RUN, 2026-12-02 -- the captured output is in `../backbone_geometry.md`:
    python -P aiscientist/skills/adapters/backbone_geometry_adapter.py --selftest
"""

import json
import re
import os
import sys
import importlib.util

_HERE = os.path.dirname(os.path.abspath(__file__))
_SKILL = os.path.join(os.path.dirname(_HERE), "backbone_geometry.py")


# ---------------------------------------------------------------------------- measured limitation
# Added 2026-12-02 after measuring this skill's own classes against held-back-nothing truth: the 760
# measurable labelled missense changes of the 39-gene panel (labels an agent can buy; no held-out
# truth used). The result an agent needs to be told:
#
#     physics_has_nothing_to_say   724 of 760   fatal rate 47.24%
#     tolerated_by_physics          27 of 760   fatal rate 74.07%
#     fatal_by_physics               9 of 760   fatal rate 55.56%
#
# This skill COMMITS on 36 of 760 changes - 4.7 per cent - and its two committed classes have NOT
# been shown to differ in fatal rate. At 9 and 27 changes they cannot be told apart, and the point
# estimates run the wrong way round. So a `fatal_by_physics` or `tolerated_by_physics` call from this
# skill is a geometric observation, not evidence about survival, and the caveat below says so in every
# answer rather than leaving an agent to infer it from a confident-sounding reason string.
MEASURED_SORTING_CAVEAT = (
    "This skill commits on about 5 per cent of changes, and on the 760 measurable labelled changes of "
    "this panel its fatal_by_physics and tolerated_by_physics classes have NOT been shown to differ in "
    "how often they are actually fatal (9 and 27 changes respectively - too few to tell apart, with "
    "the point estimates running the wrong way round). Treat a call from this skill as a statement "
    "about backbone geometry, not as evidence about whether the cell lives."
)

def _load_skill():
    spec = importlib.util.spec_from_file_location("ffff_backbone_geometry", _SKILL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


bg = _load_skill()

TOOL_NAME = "backbone_geometry"

TOOL_SCHEMA = {
    "name": TOOL_NAME,
    "description": (
        "Ramachandran backbone geometry for one amino-acid substitution. Answers from "
        "FIRST PRINCIPLES ONLY: an experimental Ramachandran density (the Richardson "
        "laboratory's Top8000 contours) looked up at an AlphaFold PREDICTED position's "
        "phi and psi, twice -- once for the residue that is there, once for the residue "
        "you are installing. Returns 'fatal_by_physics', 'tolerated_by_physics' or "
        "'physics_has_nothing_to_say', with a reason naming the geometry. It uses NO "
        "perturbation data, no conservation, no pathway and no cell line, so its answer "
        "is independent of anything you measure in the lab. It speaks on glycine loss "
        "and proline loss (9 of the 28 substitution types in this screen) and abstains "
        "elsewhere, and it abstains below pLDDT 70. It cannot tell the six glycine-loss "
        "substitutions apart, it has no fatal branch for proline, and it cannot say "
        "whether an edit happened. Read `cannot_evaluate` on every verdict."),
    "input_schema": {
        "type": "object",
        "properties": {
            "changes": {
                "type": "array",
                "description": "the amino-acid changes to call, up to 500 per request",
                "items": {
                    "type": "object",
                    "properties": {
                        "gene": {"type": "string", "description": "HGNC symbol, e.g. ARNT"},
                        "position": {"type": "integer",
                                     "description": "the SCREEN position, 1-based"},
                        "ref_aa": {"type": "string",
                                   "description": "one-letter reference amino acid"},
                        "alt_aa": {"type": "string",
                                   "description": "one-letter new amino acid; one of "
                                                  "CDEFHIKLMNQRSTWY (this screen's editors "
                                                  "never install A, G, P or V)"},
                    },
                    "required": ["gene", "position", "ref_aa", "alt_aa"],
                },
            },
            "options": {
                "type": "object",
                "properties": {
                    "plddt_floor": {"type": "number"},
                    "include_ileval": {"type": "boolean"},
                    "strained_collapse": {"type": "string",
                                          "enum": ["abstain", "fatal", "tolerated"]},
                    "enable_proline_tolerated_branch": {"type": "boolean"},
                },
            },
        },
        "required": ["changes"],
    },
}

MAX_CHANGES = 500

_OPTION_DEFAULTS = {"plddt_floor": bg.PLDDT_FLOOR_DEFAULT,
                    "include_ileval": False,
                    "strained_collapse": "abstain",
                    "enable_proline_tolerated_branch": False}


def _grounded_in(store, genes):
    """Name the PREDICTED model entry per gene. A structural claim without the word
    'predicted' beside it is the error this project has made and corrected."""
    out = {}
    for gene in sorted(genes):
        entry = None
        for (g, _p), rec in store.ann.items():
            if g == gene and rec["alphafold_entry"]:
                entry = rec["alphafold_entry"]
                break
        out[gene] = {
            "structure": entry or "none",
            "structure_kind": "AlphaFold Database PREDICTED model -- NOT an observed structure",
            "screen_sequence_id": store.sequence_ids.get(gene, "unknown"),
            "screen_numbering_is_canonical":
                gene not in bg.NON_CANONICAL_SEQUENCE_IDS,
            "withdrawn": bg.STRUCTURE_UNUSABLE_GENES.get(gene),
        }
    return out


def _trim(verdict):
    # every answer carries the measured limitation above, not only the favourable parts
    """What leaves this process. No file paths, no repository contents, and every
    number beside the thing that produced it."""
    c = verdict.get("contour_layer") or {}
    p = verdict.get("proline_layer") or {}
    pp = verdict.get("pre_proline_layer") or {}
    out = {
        "gene": verdict["gene"], "position": verdict["position"],
        "ref_aa": verdict["ref_aa"], "alt_aa": verdict["alt_aa"],
        "call": verdict["call"],
        "reason": verdict["reason"],
        "confidence": verdict["confidence"],
        "layer": verdict["layer"],
        "in_declared_scope": verdict["in_declared_scope"],
        "inputs_used": {
            "phi_deg": c.get("phi"), "psi_deg": c.get("psi"),
            "plddt": c.get("plddt"), "rsa": c.get("rsa"),
            "phi_bin_deg": c.get("phi_bin"), "psi_bin_deg": c.get("psi_bin"),
            "plddt_floor": (verdict.get("geometry") or {}).get("plddt_floor"),
            "structure_is_predicted": True,
            "structure_kind": "AlphaFold PREDICTED model, not an observed structure",
            "ramachandran_plot_of_ref": c.get("ref_category"),
            "ramachandran_plot_of_alt": c.get("alt_category"),
            "contour_density_of_ref": c.get("ref_density"),
            "contour_density_of_alt": c.get("alt_density"),
            "contour_call_of_ref": c.get("ref_call"),
            "contour_call_of_alt": c.get("alt_call"),
            "next_residue": c.get("next_aa"),
            "next_residue_is_proline": c.get("next_is_pro"),
        },
        "four_valued_verdict": c.get("verdict"),
        "residue_specific": False,
        "residue_specific_note": bg.RESIDUE_BLIND_SENTENCE,
        "cannot_evaluate": verdict["cannot_evaluate"],
    }
    if p:
        out["proline_layer"] = {
            "class": p.get("class"), "branch": p.get("branch"),
            "dssp_code": (p.get("inputs_used") or {}).get("dssp"),
            "omega_deg": (p.get("inputs_used") or {}).get("omega"),
            "counterfactual_donor_energy_kcal_per_mol":
                (p.get("inputs_used") or {}).get("cf_donor_energy_kcal"),
            "counterfactual_donor_partner":
                (p.get("inputs_used") or {}).get("cf_donor_partner"),
            "counterfactual_donor_is_a_lower_bound":
                "computed on an UNRELAXED predicted backbone; a real substitution lets the "
                "backbone move, so this energy is a lower bound on the bond that would form",
            "tolerated_branch_enabled": p.get("tolerated_branch_enabled"),
        }
    out["pre_proline_layer"] = {
        "this_position_is_a_pre_proline_residue": pp.get("position_is_pre_proline"),
        "scored_on_the_pre_proline_plot": pp.get("scored_on_pre_proline_plot"),
        "residue_i_minus_1": pp.get("residue_i_minus_1"),
        "basin_of_this_residue": pp.get("basin_of_this_residue"),
        "descriptive_only": True,
        "note": pp.get("note"),
    }
    return out


def handle(request, store=None):
    """One request in, one response out. Never raises on a bad change: a refusal with
    its reason is a useful answer and an exception is not."""
    if not isinstance(request, dict):
        return {"error": "the request must be a JSON object with a 'changes' list"}
    changes = request.get("changes")
    if not isinstance(changes, list) or not changes:
        return {"error": "'changes' must be a non-empty list of "
                         "{gene, position, ref_aa, alt_aa}"}
    if len(changes) > MAX_CHANGES:
        return {"error": "at most %d changes per request; %d were sent"
                         % (MAX_CHANGES, len(changes))}

    opts = dict(_OPTION_DEFAULTS)
    for k, v in (request.get("options") or {}).items():
        if k not in _OPTION_DEFAULTS:
            return {"error": "unknown option %r; the options are %s"
                             % (k, sorted(_OPTION_DEFAULTS))}
        opts[k] = v
    if opts["strained_collapse"] not in ("abstain", "fatal", "tolerated"):
        return {"error": "strained_collapse must be abstain, fatal or tolerated"}

    store = store or bg.get_store()
    verdicts, genes, refused = [], set(), 0
    for i, ch in enumerate(changes):
        if not isinstance(ch, dict):
            verdicts.append({"index": i, "refused": True,
                             "reason": "each change must be an object with gene, "
                                       "position, ref_aa and alt_aa"})
            refused += 1
            continue
        missing = [k for k in ("gene", "position", "ref_aa", "alt_aa") if ch.get(k) in (None, "")]
        if missing:
            verdicts.append({"index": i, "refused": True,
                             "reason": "missing %s" % ", ".join(missing)})
            refused += 1
            continue
        try:
            pos = int(ch["position"])
        except (TypeError, ValueError):
            verdicts.append({"index": i, "refused": True,
                             "reason": "position %r is not an integer" % ch["position"]})
            refused += 1
            continue
        try:
            r = bg.call_change(str(ch["gene"]), pos, str(ch["ref_aa"]), str(ch["alt_aa"]),
                               store=store, **opts)
        except ValueError as exc:
            # A6 and the other caller errors. A refusal that says why is the
            # deliverable; a silent "tolerated" would be a fabricated row.
            verdicts.append({"index": i, "refused": True, "reason": str(exc),
                             "gene": ch["gene"], "position": pos,
                             "ref_aa": ch["ref_aa"], "alt_aa": ch["alt_aa"]})
            refused += 1
            continue
        except AssertionError as exc:
            # A2 / A3 / A4 / A5: a numbering or labelling failure. This must reach the
            # caller as a refusal naming the assertion, never as a verdict.
            verdicts.append({"index": i, "refused": True,
                             "reason": "the two independent numbering witnesses disagree, "
                                       "so no verdict is possible here: %s" % exc,
                             "gene": ch["gene"], "position": pos,
                             "ref_aa": ch["ref_aa"], "alt_aa": ch["alt_aa"]})
            refused += 1
            continue
        out = _trim(r)
        out["index"] = i
        out["refused"] = False
        # Every committed call carries the measured limitation, on the answer itself rather than only
        # in a summary field an agent may never read.
        if str(out.get("call", "")) in ("fatal_by_physics", "tolerated_by_physics"):
            out["measured_sorting_caveat"] = MEASURED_SORTING_CAVEAT
        verdicts.append(out)
        genes.add(str(ch["gene"]))

    return {
        "tool": TOOL_NAME,
        "n_requested": len(changes),
        "n_answered": len(changes) - refused,
        "n_refused": refused,
        "options_used": opts,
        "verdicts": verdicts,
        "grounded_in": _grounded_in(store, genes),
        "grounded_in_sources": bg.SOURCE_LINE,
        "scope": {
            "declared": "glycine loss (G->S/K/R/N/E/D) and proline loss (P->L/F/S): 9 of "
                        "the 28 substitution types observed in this screen, 5,744 of 19,578 "
                        "curated missense rows (29.3%) BEFORE the pLDDT floor. Rows are not "
                        "observations: 5,744 rows are 961 distinct changes in 46 genes.",
            "after_the_gates": "glycine loss funnels 3,098 rows / 518 changes / 45 genes -> "
                               "2,942 (withdrawn genes) -> 2,906 (model residue "
                               "authenticates) -> 2,900 (has phi and psi) -> 1,236 rows / "
                               "206 changes / 40 genes at pLDDT >= 70. The proline layer "
                               "abstains on 2,436 of 2,646 rows with the gene withdrawal on.",
            "fires_fatal_on": "174 rows / 29 distinct changes / 17 genes at pLDDT >= 70, of "
                              "which 156 rows / 26 changes / 16 genes are the high-confidence "
                              "class where the reference residue's own conformation is "
                              "favoured. All 174 are glycine loss; the proline layer has no "
                              "fatal branch.",
            "measured_by": "python -P aiscientist/skills/backbone_geometry.py --coverage",
        },
        # THE REAL DEFECT, FOUND AT D-565 AND SHIPPED FOR AS LONG AS THIS LINE HAS EXISTED.
        # `bg.WHAT_IT_CANNOT_SAY` is a STRING - a parenthesised run of implicitly concatenated
        # literals, numbered "1." to "8." - and `list()` of a string is a list of its CHARACTERS.
        # So every response this adapter has sent an agent carried `cannot_say` as **4,909
        # single-character entries** instead of eight caveats: the limits of the skill, shredded into
        # letters, in the one field whose whole job is to tell the agent what the skill cannot do.
        # A reader skimming the JSON sees a long list and reads it as thorough.
        # The adapter's own self-test should have caught it and could not: it asked
        # `"0 of 19,578" in resp["cannot_say"]`, and `in` on a list tests element EQUALITY, so the
        # check was unsatisfiable and had never passed. Two defects covering for each other - the
        # bad data made the list long, the bad check could not look inside it.
        "cannot_say": _numbered(bg.WHAT_IT_CANNOT_SAY) + [MEASURED_SORTING_CAVEAT],
    }


# --------------------------------------------------------------------------
_SELFTEST_REQUEST = {
    "changes": [
        {"gene": "ARNT", "position": 371, "ref_aa": "G", "alt_aa": "N"},
        {"gene": "ERBB2", "position": 433, "ref_aa": "G", "alt_aa": "K"},
        {"gene": "BCL2L1", "position": 180, "ref_aa": "P", "alt_aa": "L"},
        {"gene": "BRCA2", "position": 2, "ref_aa": "P", "alt_aa": "L"},
        {"gene": "ARNT", "position": 328, "ref_aa": "E", "alt_aa": "K"},
        {"gene": "ARNT", "position": 371, "ref_aa": "G", "alt_aa": "P"},
        {"gene": "ARNT", "position": 371, "ref_aa": "A", "alt_aa": "N"},
        {"gene": "NOTAGENE", "position": 1, "ref_aa": "G", "alt_aa": "S"},
        {"gene": "ARNT", "position": 371},
    ]
}


def selftest():
    store = bg.get_store()
    resp = handle(_SELFTEST_REQUEST, store=store)
    checks = []

    def ck(name, ok, detail=""):
        checks.append(ok)
        print("  [%s] %-52s %s" % ("PASS" if ok else "FAIL", name, detail))

    # Key by request index, not by (gene, position, alt_aa): two of the selftest
    # changes share all three (G371N and the deliberately wrong A371N) and keying
    # on them silently dropped one on the first run.
    v = {x["index"]: x for x in resp["verdicts"]}
    ck("9 changes in, 9 verdicts out", len(resp["verdicts"]) == 9,
       "%d answered, %d refused" % (resp["n_answered"], resp["n_refused"]))
    a = v[0]
    ck("ARNT G371N is fatal_by_physics", a["call"] == "fatal_by_physics",
       "confidence %s, four-valued %s" % (a["confidence"], a["four_valued_verdict"]))
    ck("the verdict carries phi, psi and pLDDT",
       a["inputs_used"]["phi_deg"] == 89.4 and a["inputs_used"]["psi_deg"] == 18.0
       and abs(a["inputs_used"]["plddt"] - 91.44) < 0.01,
       "phi %+.1f psi %+.1f pLDDT %.2f" % (a["inputs_used"]["phi_deg"],
                                           a["inputs_used"]["psi_deg"],
                                           a["inputs_used"]["plddt"]))
    ck("every verdict says the structure is predicted",
       all(x.get("inputs_used", {}).get("structure_is_predicted") is True
           for x in resp["verdicts"] if not x["refused"]), "")
    ck("proline introduction is REFUSED, not answered", v[5]["refused"] is True,
       v[5]["reason"][:70] + "...")
    ck("a ref_aa mismatch is REFUSED, not answered", v[6]["refused"] is True,
       "the A2 numbering assertion reaches the caller as a refusal")
    ck("an unknown gene abstains rather than guessing",
       v[7]["call"] == "physics_has_nothing_to_say", "")
    ck("a malformed change is refused with a reason", v[8]["refused"] is True,
       v[8]["reason"])
    ck("BRCA2 abstains by gene (no AlphaFold model exists)",
       v[3]["call"] == "physics_has_nothing_to_say"
       and v[3]["proline_layer"]["branch"] == "abstain_gene_withdrawn", "")
    ck("a helix N-cap proline abstains with the branch named",
       v[2]["call"] == "physics_has_nothing_to_say"
       and v[2]["proline_layer"]["branch"] == "tolerated_helix_ncap",
       "class %s, counterfactual donor %s kcal/mol"
       % (v[2]["proline_layer"]["class"],
          v[2]["proline_layer"]["counterfactual_donor_energy_kcal_per_mol"]))
    ck("the same-plot case abstains and says so",
       v[4]["call"] == "physics_has_nothing_to_say", v[4]["reason"][:70] + "...")
    # FIXED AT D-565, AND IT HAD NEVER PASSED. `cannot_say` is a LIST (built at the top of `handle`
    # from `bg.WHAT_IT_CANNOT_SAY` plus one caveat), and `"0 of 19,578" in <list>` asks whether some
    # ELEMENT EQUALS that string, not whether any element contains it. So the check could only ever
    # have passed if a caveat were exactly the four characters of a fragment - it tested a condition
    # that cannot be true. The adapter has been reporting 16 of 17 for as long as the list has been a
    # list, and the one red line was the check, not the content: the text is all present. Joining the
    # list is the fix, and the `in` here is now a substring test on a string, which is what was meant.
    _cannot = " ".join(resp["cannot_say"])
    ck("cannot_say travels with the response",
       "0 of 19,578" in _cannot and "PREDICTED" in _cannot,
       "%d caveats, %d characters" % (len(resp["cannot_say"]), len(_cannot)))
    ck("grounded_in names a PREDICTED model per gene",
       all("PREDICTED" in g["structure_kind"] for g in resp["grounded_in"].values()),
       ", ".join("%s=%s" % (k, g["structure"]) for k, g in
                 sorted(resp["grounded_in"].items())))
    blob = json.dumps(resp)
    # What must not leave: anything that describes THIS MACHINE -- an absolute path,
    # a drive letter, a home directory, a scratch directory. What may leave, and
    # does: repository-relative file names, because the standing rule is to state
    # the measure with every number and "0 of 19,578 missense rows" is not a measure
    # until it says which file was counted. The first version of this check forbade
    # ".csv" outright and failed on exactly those measure statements, which would
    # have been the wrong thing to delete.
    machine_markers = ["C:\\", "D:\\", "C:/", "D:/", "\\Users\\", "/Users/",
                       "ashenoy", "Temp\\ffff", "Temp/ffff", os.path.expanduser("~")]
    found = [m for m in machine_markers if m and m in blob]
    ck("nothing that describes this machine leaves the adapter", not found,
       "no absolute path, drive letter or home directory; repository-relative file "
       "names DO appear, inside measure statements, on purpose"
       if not found else "found %r" % found)
    ck("no label reaches the agent",
       not any(w in blob for w in ("lfc_mean", "is_fatal", "n_guides", "lfc_min")), "")
    ck("the response is JSON-serialisable", isinstance(blob, str), "%d bytes" % len(blob))
    ck("the tool schema is well formed",
       TOOL_SCHEMA["input_schema"]["required"] == ["changes"], "")
    print("\nADAPTER %s (%d of %d)" % ("SELFTEST PASSED" if all(checks) else "SELFTEST FAILED",
                                       sum(1 for c in checks if c), len(checks)))
    return all(checks)


def _numbered(text):
    """Split one numbered caveat block into its caveats, so the list is a list of SENTENCES.

    Added at D-565, replacing `list(<string>)`, which returned the string's characters. A caveat the
    agent cannot read is worse than no caveat, because the field still looks populated.
    """
    if isinstance(text, (list, tuple)):
        return list(text)
    parts = re.split(r"\n(?=\s*\d+\.\s)", str(text).strip())
    return [re.sub(r"\s+", " ", p).strip() for p in parts if p.strip()]


def main(argv):
    if "--selftest" in argv:
        return 0 if selftest() else 1
    if "--schema" in argv:
        print(json.dumps(TOOL_SCHEMA, indent=1))
        return 0
    if "--help" in argv or "-h" in argv:
        print(__doc__)
        return 0
    try:
        # A UTF-8 byte-order mark is what PowerShell's `echo ... |` puts in front of
        # a JSON document on this machine, and json.load refuses it. Strip it rather
        # than making every caller know that.
        request = json.loads(sys.stdin.read().lstrip("﻿").lstrip())
    except (ValueError, OSError) as exc:
        print(json.dumps({"error": "could not read a JSON request from stdin: %s" % exc}))
        return 1
    print(json.dumps(handle(request), indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
