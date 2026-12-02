import json, re, sys, time, urllib.parse, urllib.request

GENES = """ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10
PEX6 PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10
YAP1""".split()
# common protein-name aliases, so the measure is not symbol-only
ALIAS = {
 "NFE2L2": ["NRF2"], "PMAIP1": ["NOXA"], "NF2": ["MERLIN"], "TNFSF10": ["TRAIL", "APO2L"],
 "FAS": ["CD95", "APO-1", "APO1"], "TFRC": ["CD71", "TRANSFERRIN RECEPTOR"],
 "KPNB1": ["IMPORTIN-BETA", "IMPORTIN BETA"], "EEF2": ["EEF2", "ELONGATION FACTOR 2"],
 "BCL2L1": ["BCL-XL", "BCLXL", "BCL-X"], "BCL2L2": ["BCL-W", "BCLW"],
 "MCL1": ["MCL-1"], "BAK1": ["BAK"], "SF3B1": ["HSH155", "SF3B155"],
 "HPRT1": ["HPRT"], "PIK3CA": ["P110ALPHA", "P110A"], "YAP1": ["YAP65"],
 "HNRNPU": ["SAF-A", "SAFA"], "POLR1C": ["AC40"], "NUDT5": ["NUDT5"],
 "SLC25A28": ["MITOFERRIN-2", "MITOFERRIN 2"], "STEAP3": ["TSAP6"],
 "RNH1": ["RIBONUCLEASE INHIBITOR"], "ARNT": ["HIF1B", "HIF-1BETA"],
 "ELOF1": ["ELOF1", "ELF1"], "ERBB2": ["HER2"], "PELP1": ["PELP1"],
}
TERMS = ('"deep mutational scanning"[tiab] OR "deep mutational scan"[tiab] OR '
         '"deep mutational scans"[tiab] OR "saturation mutagenesis"[tiab] OR '
         '"multiplexed assay of variant effect"[tiab] OR "multiplexed assays of variant effect"[tiab] OR '
         '"variant effect map"[tiab] OR "variant effect maps"[tiab] OR '
         '"saturation genome editing"[tiab] OR "mutational scanning"[tiab] OR '
         '"massively parallel splicing"[tiab] OR "VAMP-seq"[tiab] OR "deep mutational"[ti]')
UA = {"User-Agent": "research-literature-client/1.0"}
B = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(u):
    with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=90) as r:
        return r.read().decode("utf-8", "replace")

def norm(s):
    return " " + re.sub(r"[^A-Z0-9]+", " ", s.upper()).strip() + " "

j = json.loads(get(B + "esearch.fcgi?db=pubmed&retmode=json&retmax=4000&term=" +
                   urllib.parse.quote(TERMS)))
ids = j["esearchresult"]["idlist"]
print("PubMed hits for MAVE method terms:", j["esearchresult"]["count"], "fetched", len(ids))

recs = []
for i in range(0, len(ids), 200):
    s = json.loads(get(B + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids[i:i+200])))
    for k, v in s.get("result", {}).items():
        if k != "uids":
            recs.append(v)
    time.sleep(0.35)
print("summaries fetched:", len(recs))

found = {}
for v in recs:
    t = norm(v.get("title", ""))
    for g in GENES:
        pats = [g] + ALIAS.get(g, [])
        for p in pats:
            if (" " + re.sub(r"[^A-Z0-9]+", " ", p) + " ") in t:
                found.setdefault(g, []).append(
                    (v.get("uid"), v.get("pubdate", "")[:4], v.get("title", "")[:170]))
                break
        else:
            continue
        break

print("\n== genes of the 47 appearing in a MAVE-method paper TITLE ==")
for g in sorted(found):
    print(f"\n### {g}  ({len(found[g])})")
    for uid, yr, t in sorted(set(found[g]), key=lambda x: -int(x[1] or 0)):
        print(f"  PMID {uid} {yr}  {t}")
print("\nGENES WITH NO TITLE HIT:", " ".join(g for g in GENES if g not in found))
