"""Log one case study: python -P casestudies/log_case.py case.json   (or pipe JSON on stdin with '-')
Writes casestudies/<id>.json, then run: python -P dashboard/build_status.py && (cd dashboard && npx wrangler deploy)
Required: id, title, system, observation, explanation_status (explained|partly|unexplained), evidence_tier (T1|T2|T3),
          source {id,title,url,read}, read tag one of FULL PART SCAN ABSTRACT SUMMARY SECONDHAND NOT-OPENED.
Optional: gene, variant, expected, mechanism_class, difficulty_proposed (easy|medium|hard), caveats, next_experiment, logged_by.
Public literature only. No held-out answers, no Broad data."""
import json, sys, os, datetime, re
REQ = ["id","title","system","observation","explanation_status","evidence_tier","source"]
TAGS = {"FULL","PART","SCAN","ABSTRACT","SUMMARY","SECONDHAND","NOT-OPENED"}
if sys.argv[1] == "-":
    c = json.load(sys.stdin)
else:
    with open(sys.argv[1], encoding="utf-8") as fh:
        c = json.load(fh)
miss = [k for k in REQ if not c.get(k)]
assert not miss, f"missing {miss}"
assert c["explanation_status"] in ("explained","partly","unexplained"), "explanation_status"
assert c["evidence_tier"] in ("T1","T2","T3"), "evidence_tier"
assert c["source"].get("read") in TAGS and c["source"].get("url"), "source needs url and read tag"
assert not (c["source"].get("quote") and c["source"].get("read") not in ("FULL", "PART")), (
    "verbatim source.quote is only allowed from FULL or PART reads (CONTRIBUTING.md); paraphrase instead"
)
assert re.fullmatch(r"[a-z0-9-]+", c["id"]), "id: lowercase letters, digits, hyphens"
c.setdefault("date", datetime.date.today().isoformat())
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), c["id"] + ".json")
with open(out, "w", encoding="utf-8") as out_fh:
    json.dump(c, out_fh, indent=1, allow_nan=False)
    out_fh.write("\n")
print("logged", out)
