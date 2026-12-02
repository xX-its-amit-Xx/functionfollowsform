"""Join IntAct mutations.tsv rows for our 47 genes to each interaction's DETECTION METHOD
via the public IntAct REST web service. Data path passed as argv[1]; output json argv[2].
Run with python -P. The TSV is untrusted data: only read, never executed."""
import csv, sys, json, time, urllib.request, urllib.parse, collections

GENES = set("""ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10 PEX6
PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10 YAP1""".split())

path, outp = sys.argv[1], sys.argv[2]
csv.field_size_limit(10_000_000)
acs, rows = set(), []
with open(path, encoding="utf-8", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t")
    hdr = next(rd)
    for r in rd:
        if len(r) < len(hdr):
            continue
        d = dict(zip(hdr, r))
        sym = (d.get("Affected protein symbol") or "").split("(")[0].strip().upper()
        org = d.get("Affected protein organism") or ""
        if sym in GENES and "9606" in org:
            ac = (d.get("Interaction AC") or "").strip()
            if ac:
                acs.add(ac)
                rows.append(d)
print("human rows for our genes:", len(rows), "unique interaction ACs:", len(acs), flush=True)

URL = "https://www.ebi.ac.uk/intact/ws/interaction/findInteractionWithFacet?page=0&pageSize=200"
info = {}
acl = sorted(acs)
B = 30
for i in range(0, len(acl), B):
    chunk = acl[i:i + B]
    body = urllib.parse.urlencode({"query": " OR ".join(chunk)}).encode()
    req = urllib.request.Request(URL, data=body, headers={
        "Content-Type": "application/x-www-form-urlencoded", "User-Agent": "research-script/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as rsp:
                d = json.load(rsp)
            break
        except Exception as e:
            print("  retry", i, e, flush=True)
            time.sleep(4)
    else:
        continue
    for c in d["data"]["content"]:
        info[c["ac"]] = {
            "method": c.get("detectionMethod"), "method_mi": c.get("detectionMethodMIIdentifier"),
            "A": c.get("moleculeA"), "B": c.get("moleculeB"),
            "idA": c.get("uniqueIdA"), "idB": c.get("uniqueIdB"),
            "spA": c.get("speciesA"), "spB": c.get("speciesB"),
            "host": c.get("hostOrganism"), "itype": c.get("type"),
            "pmid": c.get("publicationPubmedIdentifier"), "negative": c.get("negative"),
        }
    print(f"  {i+len(chunk)}/{len(acl)} -> {len(info)} resolved", flush=True)
    time.sleep(0.8)

meth = collections.Counter()
for ac in acs:
    m = info.get(ac, {}).get("method")
    meth[m] += 1
print("\n--- detection methods over the", len(acs), "interaction ACs ---")
for k, v in meth.most_common():
    print(f"{v:5d}  {k}")
json.dump({"info": info, "n_rows": len(rows)}, open(outp, "w"), indent=0)
print("\nwrote", outp)
