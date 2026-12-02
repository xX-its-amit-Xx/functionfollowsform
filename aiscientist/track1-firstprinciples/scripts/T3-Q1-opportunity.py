"""T3-Q1 step 5: THE OPPORTUNITY TEST.

The annotated edits contain ZERO cytosines whose immediate 5' neighbour is a G. A zero is usually a
property of the measure, so this script computes the DENOMINATOR: over the same coding sequences, how
many cytosines in a 5'-GC-3' context could have produced exactly the same kind of amino-acid change?
If the opportunity is large and the observed count is zero, the annotation pipeline filtered on the
motif before we ever saw the data.

Run:  python -P t3q1_opportunity.py <T3-Q1-cds.json> <scorability.csv> <outdir>
"""
import csv, json, sys, collections, math

CDSJ, SCOR, OUT = sys.argv[1], sys.argv[2], sys.argv[3]

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a + b + c] = _aa[_i]; _i += 1
COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}

cdsd = json.load(open(CDSJ, encoding="utf-8"))["genes"]
rows = list(csv.DictReader(open(SCOR, newline="", encoding="utf-8")))

# observed: distinct (gene, position, ref, alt) that the screen annotates, with their 5' base
obs = {}
for x in rows:
    obs[(x["gene"], int(x["position"]), x["ref_aa"], x["alt_aa"])] = x["motif_5prime_nt"]
obs_nt = collections.Counter(v for v in obs.values() if v)
print("OBSERVED annotated edits, distinct (gene,pos,ref,alt) with a resolved 5' base:",
      sum(obs_nt.values()))
print("  5' base:", dict(obs_nt))

# opportunity: every single-base C->T (sense) or G->A (sense, = C->T on the template strand) in
# every CDS, that changes the amino acid, with its 5' base on the strand carrying the cytosine.
opp = collections.Counter()               # 5' base -> count
opp_by_sub = collections.Counter()        # (ref,alt,5'base) -> count
opp_gene = collections.Counter()
for gene, rec in sorted(cdsd.items()):
    if rec.get("match") != "exact_full":
        continue
    cds = rec["cds"].upper()
    ncod = len(cds) // 3
    for p in range(1, ncod + 1):
        i0 = 3 * (p - 1)
        codon = cds[i0:i0 + 3]
        ref = CODON.get(codon, "X")
        if ref == "X" or ref == "*":
            continue
        for k in range(3):
            idx = i0 + k
            base = codon[k]
            if base == "C":
                newcodon = codon[:k] + "T" + codon[k + 1:]
                nt5 = cds[idx - 1] if idx > 0 else ""
            elif base == "G":
                newcodon = codon[:k] + "A" + codon[k + 1:]
                nt5 = COMP.get(cds[idx + 1], "") if idx + 1 < len(cds) else ""
            else:
                continue
            alt = CODON.get(newcodon, "X")
            if alt == ref or alt == "X":
                continue                  # silent or unusable
            if not nt5:
                continue
            opp[nt5] += 1
            opp_by_sub[(ref, alt, nt5)] += 1
            opp_gene[(gene, nt5)] += 1

tot = sum(opp.values())
print(f"\nOPPORTUNITY over all 47 coding sequences: {tot} single-base CBE-reachable "
      f"amino-acid-changing positions")
for nt in "ACGT":
    print(f"  5'-{nt}C-3' : {opp[nt]:6d}  ({100*opp[nt]/tot:5.2f}%)")

g_frac = opp["G"] / tot
n_obs = sum(obs_nt.values())
# exact binomial probability of observing zero G among n_obs draws at rate g_frac
p_zero = (1 - g_frac) ** n_obs
print(f"\nIf the annotated edits were a motif-blind sample of those positions, the expected number "
      f"with a 5'-G would be {g_frac * n_obs:.1f} of {n_obs}.")
print(f"Observed: {obs_nt.get('G', 0)}.")
print(f"P(exactly zero | motif-blind sampling at {g_frac:.4f}) = "
      f"{p_zero:.3e}" if p_zero > 0 else
      f"P(exactly zero | motif-blind sampling at {g_frac:.4f}) < 1e-300")
print(f"  log10 P = {n_obs * math.log10(1 - g_frac):.1f}")

# the same calculation restricted to Q->* (glutamine to stop), the single commonest clean class
q = {k: v for k, v in opp_by_sub.items() if k[0] == "Q" and k[1] == "*"}
qt = sum(q.values())
qg = sum(v for k, v in q.items() if k[2] == "G")
obs_q = [v for (g, p, r, a), v in obs.items() if (r, a) == ("Q", "*") and v]
print(f"\nQ->* alone: opportunity {qt} positions, of which {qg} ({100*qg/qt:.2f}%) have a 5'-G.")
print(f"  observed annotated Q->* positions with a resolved 5' base: {len(obs_q)}, "
      f"of which 5'-G: {sum(1 for v in obs_q if v == 'G')}")
print(f"  expected if motif-blind: {qg/qt*len(obs_q):.1f};  "
      f"P(zero) = {(1-qg/qt)**len(obs_q):.3e}")

res = {
    "_meta": {
        "question": "the annotated edits contain no cytosine with a 5'-G neighbour; is that the "
                    "biology, the chemistry, or the annotation pipeline?",
        "measure": "opportunity = every position in the 47 screen-matched coding sequences where a "
                   "single C->T on the coding strand, or a single G->A on the coding strand (which "
                   "is a C->T on the template strand), changes the amino acid; the 5' base is taken "
                   "on the strand that carries the cytosine",
        "cds_source": "Ensembl REST, transcript chosen by exact translation match to the "
                      "screen-verified protein (T3-Q1-cds.json); read FULL by script",
        "what_this_does_not_cover": [
            "opportunity counts GENOMIC positions, not guides: a position with no guide within "
            "editing range of it was never a candidate for the library at all, and this "
            "calculation cannot tell those apart",
            "the 5' neighbour is taken from the SPLICED coding sequence, so at a coding-exon "
            "boundary it is not the genomic neighbour; those positions are excluded from the "
            "observed set but NOT from the opportunity set, which therefore slightly overcounts",
            "it assumes a single base change; multi-C processive edits (Komor 2016: the editor "
            "'will efficiently convert most or all Cs to Us on the same DNA strand within the "
            "5-base activity window') are excluded from both sides",
        ],
    },
    "observed_5prime_base": dict(obs_nt),
    "opportunity_5prime_base": {k: opp[k] for k in "ACGT"},
    "opportunity_total": tot,
    "expected_G_if_motif_blind": round(g_frac * n_obs, 2),
    "observed_G": obs_nt.get("G", 0),
    "log10_p_zero": round(n_obs * math.log10(1 - g_frac), 2),
    "Q_to_stop": {"opportunity_total": qt, "opportunity_G": qg,
                  "observed_positions": len(obs_q),
                  "observed_G": sum(1 for v in obs_q if v == "G"),
                  "expected_G_if_motif_blind": round(qg / qt * len(obs_q), 2),
                  "p_zero": (1 - qg / qt) ** len(obs_q)},
    "per_gene_opportunity_G": {f"{g}": opp_gene[(g, 'G')] for g, nt in opp_gene if nt == "G"},
}
with open(OUT + "/T3-Q1-motif-opportunity.json", "w", encoding="utf-8") as f:
    json.dump(res, f, indent=1)
print(f"\nwrote {OUT}/T3-Q1-motif-opportunity.json")
