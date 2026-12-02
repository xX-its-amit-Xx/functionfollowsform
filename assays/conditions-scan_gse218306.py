import gzip, sys, collections

GENES = set("""ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10 PEX6
PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10 YAP1""".split())

path = sys.argv[1]
cnt = collections.Counter()
allg = collections.Counter()
with gzip.open(path, "rt", errors="replace") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    n = 0
    for line in f:
        p = line.rstrip("\n").split("\t")
        sg = p[0]
        g = sg.split("_")[0]
        allg[g] += 1
        if g in GENES:
            cnt[g] += 1
        n += 1
print("header:", hdr)
print("rows:", n, "distinct gene prefixes:", len(allg))
print("OUR GENES PRESENT:", dict(cnt))
print("top 15 gene prefixes:", allg.most_common(15))
