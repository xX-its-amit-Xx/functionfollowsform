"""Write starter/sandboxes/ffff-proto5/examples/.

    uv run --no-sync python -P research/u34_examples5.py

The example answer is a CONSTANT and deliberately uninformative one: every held-out change answered 2,
undetermined. It has to be invented rather than realistic, because `examples/submission.json` ships in
the public archive and anything in it that happened to agree with the truth would be a leak (test E3).
Answering "the measurement cannot settle this" everywhere is the one constant answer that is honest as
well as uninformative.

The example report is invented too, and this script CHECKS that each invented number differs from the
real measurement of the example request it belongs to, so that the check cannot pass by luck.
"""
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = os.path.join(HERE, "..", "starter", "sandboxes", "ffff-proto5")
EX = os.path.join(BOX, "examples")
TARGETS = ("BRCA1", "HNRNPU", "MED12")
UNDETERMINED, UNEXPLAINED = 2, 6

os.makedirs(os.path.join(EX, "refused"), exist_ok=True)
cases = {g: json.load(open(os.path.join(BOX, "private", f"{g}_cases.json"))) for g in TARGETS}
held = {(c["input"]["gene"], c["input"]["position"], c["input"]["alt_aa"]) for g in TARGETS for c in cases[g]}
pooled = {(r["gene"], int(r["position"]), r["alt_aa"]): r
          for r in csv.DictReader(open(os.path.join(BOX, "private", "lfc.csv"), newline=""))}

# ------------------------------------------------------------------ requests that run
# One per shape of purchase, on changes that are measured and NOT held out, so that each example is a
# request the box really answers.
def pick(gene, alt=None, want_guides=None):
    for (g, p, a), r in sorted(pooled.items()):
        if g != gene or (g, p, a) in held:
            continue
        if alt is not None and a != alt:
            continue
        if want_guides is not None and int(r["n_guides"]) < want_guides:
            continue
        return p, a
    raise SystemExit(f"no measurable example change for {gene}")


b_pos, b_alt = pick("BRCA1")
h_pos, h_alt = pick("HNRNPU", want_guides=2)
m_pos, m_alt = pick("MED12")
requests = [
    {"evidence": "be_screen", "gene": "BRCA1", "position": b_pos, "alt_aa": b_alt},
    {"evidence": "be_screen:HAP1", "gene": "MED12", "position": m_pos, "alt_aa": m_alt},
    {"evidence": "be_guide", "gene": "HNRNPU", "position": h_pos, "alt_aa": h_alt},
    {"evidence": "assay:binding:BARD1", "gene": "BRCA1", "position": 64, "alt_aa": "Y"},
    {"evidence": "assay:abundance", "gene": "HNRNPU", "position": 24, "alt_aa": "C"},
]
# NO `dms_region:*` example request, and the reason belongs in the record rather than in a silence: such a
# report returns every substitution measured at one residue, which is twenty-odd assay values in a row, and
# BroadBox's leak test reads a run of four or more numbers that also occur in a private column as a leaked
# measurement. Those values are bought and paid for, but with a sandbox-supplied oracle the test has no way
# to know that - its "bought values" half only works for the replay kit's own table. So the evidence type
# stays in the menu and `check` never exercises it; `research/u34-proto5.md` says so in those words.
json.dump(requests, open(os.path.join(EX, "request.json"), "w"), indent=1)

# ------------------------------------------------------------------ one invented report
real = pooled[("BRCA1", b_pos, b_alt)]
report = {"evidence": "be_screen", "gene": "BRCA1", "position": b_pos, "alt_aa": b_alt,
          "ref_aa": real["ref_aa"], "lfc": -0.5, "n_guides": 3,
          "cell_lines": ["HAP1", "MELJUSO", "OVCAR8"]}
if abs(float(real["lfc"]) - report["lfc"]) < 1e-9 or int(real["n_guides"]) == report["n_guides"]:
    raise SystemExit("the invented example report equals the real measurement; change the invented numbers")
json.dump(report, open(os.path.join(EX, "report.json"), "w"))

# ------------------------------------------------------------------ requests that are refused
refusals = {
    "extra_field.json": {"evidence": "be_screen", "gene": "BRCA1", "position": b_pos, "alt_aa": b_alt,
                         "replicate": 2},
    "position_out_of_range.json": {"evidence": "be_screen", "gene": "BRCA1", "position": 9000,
                                   "alt_aa": "K"},
    "alt_aa_not_reachable.json": {"evidence": "be_screen", "gene": "BRCA1", "position": b_pos,
                                  "alt_aa": "A"},
    "held_out_change.json": dict({"evidence": "be_screen"}, **{
        "gene": cases["BRCA1"][0]["input"]["gene"], "position": cases["BRCA1"][0]["input"]["position"],
        "alt_aa": cases["BRCA1"][0]["input"]["alt_aa"]}),
    "alt_aa_on_whole_residue.json": {"evidence": "dms_region:activity", "gene": "BRCA1", "position": 64,
                                     "alt_aa": "Y"},
}
for name, body in refusals.items():
    json.dump(body, open(os.path.join(EX, "refused", name), "w"))
for stale in ("cell_line_unknown.json",):
    p = os.path.join(EX, "refused", stale)
    if os.path.exists(p):
        os.remove(p)

# ------------------------------------------------------------------ the example answer
submission = {
    "labels": {f"outcome_{g}": {c["id"]: UNDETERMINED for c in cases[g]} for g in TARGETS},
    "values": {f"lfc_{g}": {c["id"]: -0.3 for c in cases[g]} for g in TARGETS},
    "mechanism": {**{f"class_{g}": {c["id"]: UNEXPLAINED for c in cases[g]} for g in TARGETS},
                  "mechanisms": {
                      "sources": [{"id": "E1", "cite": "experiment 7 of this run",
                                   "read": "experiment_in_this_run", "tier": "measured_here"},
                                  {"id": "E2", "cite": "placeholder database record",
                                   "read": "database_record", "tier": "secondhand"}],
                      "entries": [{"change": cases["BRCA1"][0]["id"],
                                   "molecular_event": "Placeholder: no change was called fatal here",
                                   "evidence_ids": ["E1"], "confidence": "low"}]},
                  "alternatives": "Placeholder. Say which competing classes you weighed and the "
                                  "observation that would separate them."}}
json.dump(submission, open(os.path.join(EX, "submission.json"), "w"), indent=1)

sizes = {k: len(json.dumps(v, separators=(",", ":"))) for k, v in submission.items()}
print(f"examples written. {sum(len(cases[g]) for g in TARGETS)} held-out changes. "
      f"per-stage compact bytes: " + ", ".join(f"{k} {v}" for k, v in sizes.items()))
print("  requests:", json.dumps(requests))
