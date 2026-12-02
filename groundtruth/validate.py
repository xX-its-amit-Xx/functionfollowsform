"""Validate every ground-truth record, or one named file. Refuses a record that the schema
(groundtruth/SCHEMA.md) forbids, so a bad record never reaches the repository.
    python -P groundtruth/validate.py            # all records
    python -P groundtruth/validate.py rec.json   # one file, before you commit it
Exit status 0 if every record passes, 1 otherwise."""
import json, glob, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REQUIRED = ["id", "gene", "position", "alt_aa", "quantity", "source", "evidence_tier", "computed",
            "agent_findable_in_one_query"]
TIERS = {"T1", "T2", "T3"}
READS = {"FULL", "PART", "SCAN", "ABSTRACT", "SUMMARY", "SECONDHAND", "NOT-OPENED"}
CLASSES = {"lost interface", "misfolding or destabilisation", "mislocalisation",
           "splicing or RNA level", "dominant-negative or gain-of-function toxicity",
           "every tested partner lost at once with normal abundance", "unexplained"}
# the four genes whose screen numbering is not the UniProt canonical sequence
NON_CANONICAL = {"BRCA1": "P38398-7", "HNRNPU": "Q00839-2", "NF1": "P21359-2",
                 "PELP1": "ENSP00000301396"}
AA = set("ACDEFGHIKLMNPQRSTVWY*")


def problems(rec, path, seen):
    p = []
    for f in REQUIRED:
        if rec.get(f) is None:
            p.append(f"missing required field `{f}`")
    rid = rec.get("id")
    if rid and not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", str(rid)):
        p.append("`id` must be lowercase letters, digits and single hyphens")
    if rid in seen:
        p.append(f"duplicate `id`, already used by {seen[rid]}")
    if rec.get("evidence_tier") not in TIERS and rec.get("evidence_tier") is not None:
        p.append(f"`evidence_tier` must be one of {sorted(TIERS)}")
    src = rec.get("source")
    if isinstance(src, dict):
        if not src.get("url"):
            p.append("`source.url` is required: copy it from the page you actually opened")
        if src.get("read") not in READS:
            p.append(f"`source.read` must be one of {sorted(READS)}")
        if src.get("read") not in {"FULL", "PART"} and src.get("quote"):
            p.append("a verbatim quote is only allowed from a FULL or PART read (CONTRIBUTING.md); paraphrase instead")
    elif src is not None:
        p.append("`source` must be an object with url and read")
    mc = rec.get("mechanism_class")
    if mc is not None and mc not in CLASSES:
        extra = " (`catalytic loss` is deliberately not offered; see DECISIONS.md D-020)" \
            if mc and "catalytic" in str(mc).lower() else ""
        p.append(f"`mechanism_class` must be one of {sorted(CLASSES)}{extra}")
    val = rec.get("value")
    if val is not None and (isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val))):
        p.append("`value` must be a finite number (not a boolean or NaN)")
    if rec.get("alt_aa") is not None and str(rec["alt_aa"]) not in AA:
        p.append("`alt_aa` must be a one-letter amino acid, or * for a stop codon")
    pos = rec.get("position")
    if pos is not None and (isinstance(pos, bool) or not isinstance(pos, int) or pos < 1):
        p.append("`position` must be a positive whole number")
    g = rec.get("gene")
    if g in NON_CANONICAL and not rec.get("sequence_id"):
        p.append(f"`sequence_id` is required for {g}: its screen positions follow "
                 f"{NON_CANONICAL[g]}, not the UniProt canonical sequence, so a bare position is ambiguous")
    if rec.get("agent_findable_in_one_query") not in (True, False):
        p.append("`agent_findable_in_one_query` must be true or false: the agent in the box has internet "
                 "access, so a fact it can retrieve in one query is not scorable as discovery, only as a "
                 "link in a chain it must assemble (DECISIONS.md D-025)")
    if rec.get("computed") is False and rec.get("evidence_tier") is None:
        p.append("a measured record needs an `evidence_tier`")
    return p


def main(argv):
    files = argv[1:] or sorted(glob.glob(os.path.join(HERE, "*.json")))
    seen, bad = {}, 0
    for f in files:
        try:
            with open(f, encoding="utf-8") as fh:
                rec = json.load(fh, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"non-standard JSON {c}")))
        except Exception as e:
            print(f"FAIL {os.path.basename(f)}: not readable JSON: {e}")
            bad += 1
            continue
        p = problems(rec, f, seen)
        if p:
            bad += 1
            print(f"FAIL {os.path.basename(f)}")
            for x in p:
                print(f"       - {x}")
        else:
            seen[rec["id"]] = os.path.basename(f)
            print(f"ok   {rec['id']}")
    print(f"\n{len(files) - bad} of {len(files)} record(s) pass.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
