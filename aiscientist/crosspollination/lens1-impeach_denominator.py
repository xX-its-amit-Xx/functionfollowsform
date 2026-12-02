"""Measure the denominator for an A-vs-B impeachment channel in Track 2's alignments.

Reads only files already on disk. No label is read: residue_features.csv is opened
for the (gene, position, is_stop_gain) columns ONLY, to define the measured set.

Usage:  python -P impeach_denominator.py <msa_dir> <residue_features.csv>
"""
import sys, os, csv, collections

msadir, featpath = sys.argv[1], sys.argv[2]
GAPS = set("-.")


def read_fasta(path):
    names, seqs, cur = [], [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                names.append(line[1:]); seqs.append([])
            else:
                seqs[-1].append(line)
    return names, ["".join(s) for s in seqs]


# measured set: distinct (gene, position) with at least one missense row
measured = collections.defaultdict(set)
with open(featpath, newline="") as fh:
    for row in csv.DictReader(fh):
        if row["is_stop_gain"].strip().lower() in ("true", "1"):
            continue
        measured[row["gene"]].add(int(row["position"]))

tot = {k: 0 for k in ("measured", "a_gate", "both", "b_present",
                      "modal_disagree", "human_modal_a", "human_modal_b",
                      "human_modal_disagree")}
human_row_identical = 0
genes_done = 0
per_gene = []

for gene in sorted(measured):
    pa = os.path.join(msadir, "%s.A.fasta" % gene)
    pb = os.path.join(msadir, "%s.B.fasta" % gene)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        per_gene.append((gene, "MISSING_FASTA")); continue
    na, sa = read_fasta(pa)
    nb, sb = read_fasta(pb)
    if sa[0] != sb[0]:
        per_gene.append((gene, "HUMAN_ROW_DIFFERS len_a=%d len_b=%d" % (len(sa[0]), len(sb[0]))))
        continue
    human_row_identical += 1
    genes_done += 1
    L = len(sa[0])
    A = sa[1:]   # exclude the human row, Q2's convention
    B = sb[1:]
    g_meas = g_gate = g_both = g_bpres = g_dis = 0
    for pos in sorted(measured[gene]):
        k = pos - 1
        if k < 0 or k >= L:
            continue
        g_meas += 1; tot["measured"] += 1
        ca = collections.Counter(r[k] for r in A if r[k] not in GAPS)
        n_a = sum(ca.values())
        gap_a = 1.0 - (n_a / len(A)) if A else 1.0
        a_ok = n_a >= 20 and gap_a <= 0.50
        cb = collections.Counter(r[k] for r in B if r[k] not in GAPS)
        n_b = sum(cb.values())
        b_ok = n_b >= 20
        if b_ok:
            g_bpres += 1; tot["b_present"] += 1
        if a_ok:
            g_gate += 1; tot["a_gate"] += 1
            if b_ok:
                g_both += 1; tot["both"] += 1
                ma = ca.most_common(1)[0][0]
                mb = cb.most_common(1)[0][0]
                if ma != mb:
                    g_dis += 1; tot["modal_disagree"] += 1
                h = sa[0][k]
                if ma == h:
                    tot["human_modal_a"] += 1
                if mb == h:
                    tot["human_modal_b"] += 1
                if (ma == h) != (mb == h):
                    tot["human_modal_disagree"] += 1
    per_gene.append((gene, "meas=%d a_gate=%d b>=20=%d both=%d modal_disagree=%d"
                     % (g_meas, g_gate, g_bpres, g_both, g_dis)))

print("genes with A and B human rows CHARACTER-FOR-CHARACTER identical: %d of %d"
      % (human_row_identical, len(measured)))
print()
for g, s in per_gene:
    print("%-10s %s" % (g, s))
print()
print("TOTALS over distinct (gene, position) pairs carrying >=1 missense row")
for k in ("measured", "a_gate", "b_present", "both", "modal_disagree",
          "human_modal_a", "human_modal_b", "human_modal_disagree"):
    print("  %-22s %d" % (k, tot[k]))
if tot["both"]:
    print("  modal_disagree / both  = %.4f" % (tot["modal_disagree"] / tot["both"]))
    print("  human_modal_disagree / both = %.4f" % (tot["human_modal_disagree"] / tot["both"]))
if tot["a_gate"]:
    print("  both / a_gate          = %.4f" % (tot["both"] / tot["a_gate"]))
