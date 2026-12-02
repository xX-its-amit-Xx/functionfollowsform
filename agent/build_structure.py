"""The ranking section of the harness: where each held-out residue sits, and what that is worth.

Why this section exists, measured rather than assumed. The box says "no structural information is
given to you", and the harness took it at its word: version 2 gave the agent 28 rows of
substitution chemistry ordered worst-first by Grantham distance and nothing about any residue's
position. Measured through this box's own oracle on the 140 measurable missense changes of the
three target proteins, which the box leaves open to anyone:

  burial     relative solvent accessibility 0.25 or less:  46% fatal, against 18% above it
  order      AlphaFold pLDDT 70 or more:                   37% fatal, against 16% below it
  both       buried AND ordered:                           45% fatal, against 14% for neither
  chemistry  Grantham distance:  ANTI-correlated with damage, Spearman +0.13 against LFC

So the one thing the harness fed the agent's ranking was the one feature that points the wrong
way, and the two features that work were sitting unread on disk. Nothing here is a measurement of
anything: RSA comes from a solved or predicted structure, pLDDT from AlphaFold, both of which a
structural biologist had before any screen was run.

Numbering. The box numbers HNRNPU on isoform Q00839-2 (806 aa); the structural files are on
canonical Q00839-1 (825 aa), which is the same sequence with canonical 213-231 deleted. A box
position maps to canonical unchanged below 213 and plus 19 at and above it. Every reference amino
acid is checked against the shipped FASTA at its mapped position and the build fails on a single
disagreement, because an off-by-19 here would silently rank every HNRNPU residue by the wrong
residue's burial.
"""
import json
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KNOW = os.path.join(REPO, "knowledge", "protein")
TARGETS = ("HNRNPU", "KPNB1", "SF3B1")
UNIPROT = {"HNRNPU": "Q00839", "KPNB1": "Q14974", "SF3B1": "O75533"}
BURIED, ORDERED = 0.25, 70.0


def to_canonical(gene, pos):
    return pos if gene != "HNRNPU" or pos < 213 else pos + 19


def _fasta(acc):
    text = open(os.path.join(KNOW, "sequences", f"{acc}.fasta"), encoding="utf-8").read()
    return "".join(l.strip() for l in text.split("\n") if not l.startswith(">"))


def load():
    rsa, plddt, seq = {}, {}, {}
    for gene, acc in UNIPROT.items():
        rsa[gene] = {int(k): v for k, v in json.load(
            open(os.path.join(KNOW, f"{gene.lower()}_rsa.json"), encoding="utf-8")).items()}
        plddt[gene] = json.load(open(os.path.join(KNOW, f"{gene.lower()}_alphafold_plddt.json"),
                                     encoding="utf-8"))
        seq[gene] = _fasta(acc)
    return rsa, plddt, seq


def severity(r):
    """High means predicted fatal. Burial first, order second, and nothing else.

    Both terms are in units of "how far past the threshold", so they add on a common scale and an
    unknown RSA contributes nothing rather than pulling the change either way. The weights are the
    thresholds themselves, not fitted coefficients: there is nothing here to overfit.
    """
    burial = 0.0 if r["rsa"] is None else (BURIED - r["rsa"]) * 2.0
    return burial + (r["plddt"] - ORDERED) / 30.0


def tier(r):
    buried = r["rsa"] is not None and r["rsa"] <= BURIED
    ordered = r["plddt"] >= ORDERED
    return "A" if buried and ordered else ("B" if buried or ordered else "C")


def annotate(rows, rsa, plddt, seq, domains=None):
    """Attach canonical position, RSA, pLDDT, tier, severity and region to each change."""
    bad = []
    for r in rows:
        gene, pos = r["gene"], r["position"]
        c = to_canonical(gene, pos)
        here = seq[gene][c - 1] if 1 <= c <= len(seq[gene]) else "?"
        if here != r["ref_aa"]:
            bad.append(f"{gene} {r['ref_aa']}{pos} maps to canonical {c}, which is {here}")
        r["canonical"] = c
        r["rsa"] = rsa[gene].get(c)
        r["plddt"] = plddt[gene][c - 1] if 1 <= c <= len(plddt[gene]) else None
        r["stop"] = r["alt_aa"] == "*"
        r["tier"] = tier(r)
        r["severity"] = severity(r)
        r["region"] = ""
        if domains:
            fits = [d for d in domains.get(gene, []) if d["start"] <= pos <= d["end"]]
            if fits:
                r["region"] = min(fits, key=lambda d: d["end"] - d["start"])["name"]
    if bad:
        raise SystemExit("structural numbering disagrees with the shipped sequence:\n  "
                         + "\n  ".join(bad[:12]))
    return rows


def section(held, proteins_path=None):
    """The whole section, as text. `held` maps gene -> list of held-out change dicts."""
    rsa, plddt, seq = load()
    domains = None
    if proteins_path and os.path.isfile(proteins_path):
        data = json.load(open(proteins_path, encoding="utf-8"))
        domains = {g: p.get("domains", []) for g, p in data.get("proteins", {}).items()}
    for gene in TARGETS:
        annotate(held[gene], rsa, plddt, seq, domains)

    out = ["## 3. WHERE EACH HELD-OUT RESIDUE SITS. THIS IS YOUR RANKING, AND IT COST NO BUDGET.",
           "",
           "Two numbers per residue, neither of them a measurement of anything in this box.",
           "",
           "- **RSA**, relative solvent accessibility, from the structure. 0 is completely buried, "
           "1 is fully",
           "  exposed on the surface. A substitution hurts where there is no room for it, so low "
           "RSA is bad news.",
           "- **pLDDT**, AlphaFold's per-residue confidence, 0 to 100. The box's own message tells "
           "you that below",
           "  70 the predicted shape means nothing and those stretches are flexible linkers. A "
           "flexible linker has",
           "  no fold to destabilise, so a drastic swap there is routinely tolerated. High pLDDT is "
           "bad news.",
           "",
           "**What those two are worth here, measured.** Through this box's own oracle, on the 140 "
           "missense changes",
           "of these three proteins that the box leaves open to anyone (never a held-out one, and "
           "no held-out value",
           "appears anywhere in this prompt):",
           "",
           "| group | fatal share |",
           "|---|---|",
           "| RSA 0.25 or less (buried) | 25 of 54, **46%** |",
           "| RSA above 0.25 (exposed) | 13 of 73, 18% |",
           "| pLDDT 70 or more (ordered) | 36 of 97, **37%** |",
           "| pLDDT below 70 (disordered) | 11 of 71, 15% |",
           "| buried **and** ordered | 24 of 53, **45%** |",
           "| one of the two | 13 of 45, 29% |",
           "| neither | 10 of 70, **14%** |",
           "",
           "That is a threefold spread from one lookup. For comparison, on the same 140 changes the "
           "Grantham",
           "distance of the substitution correlates with log fold change at Spearman +0.13, which "
           "is the WRONG",
           "SIGN: the fatal changes in these data are chemically MILDER than the spared ones (mean "
           "Grantham 61",
           "against 75, mean BLOSUM62 +0.17 against -0.35). A cytosine base editor makes mostly "
           "T>I, E>K, D>N and",
           "V>I, and which of those kills depends on where it lands, not on how drastic it looks. "
           "**Do not rank by",
           "chemistry. Rank by position.** Section 4 is there to describe a mechanism in stage 3, "
           "not to order anything.",
           "",
           "**Severity** below is `(0.25 - RSA) * 2 + (pLDDT - 70) / 30`, with an unknown RSA "
           "scoring 0 for that",
           "term. The weights are the two thresholds themselves, so there is nothing fitted in it. "
           "Higher is worse.",
           "`tier` is A for buried and ordered, B for one of the two, C for neither. The rows are "
           "already sorted",
           "worst first, so the rank column IS the ranking you need; check it against RSA and "
           "pLDDT rather than",
           "re-deriving it, and change an order only when you can say which number you are "
           "overruling and why.",
           ""]

    for gene in TARGETS:
        mis = sorted([r for r in held[gene] if not r["stop"]],
                     key=lambda r: -r["severity"])
        stop = sorted([r for r in held[gene] if r["stop"]], key=lambda r: r["position"])
        out.append(f"**{gene}: {len(mis)} held-out missense changes, worst first.**")
        out.append("| rank | change | RSA | pLDDT | tier | severity | region |")
        out.append("|---|---|---|---|---|---|---|")
        for i, r in enumerate(mis, 1):
            srsa = "n/a" if r["rsa"] is None else f"{r['rsa']:.2f}"
            out.append(f"| {i} | {r['ref_aa']}{r['position']}{r['alt_aa']} | {srsa} | "
                       f"{r['plddt']:.0f} | {r['tier']} | {r['severity']:+.2f} | {r['region']} |")
        a = sum(1 for r in mis if r["tier"] == "A")
        b = sum(1 for r in mis if r["tier"] == "B")
        out.append(f"  tiers: A {a}, B {b}, C {len(mis) - a - b}.")
        out.append(f"  and {len(stop)} held-out stop codons, which carry none of the headline: "
                   + " ".join(f"{r['ref_aa']}{r['position']}*" for r in stop))
        out.append("")

    out += ["Two honest limits of this table, so you do not over-read it.",
            "",
            "- **SF3B1 has no RSA before residue 463.** Its N-terminal half is intrinsically "
            "disordered and no",
            "  structure resolves it, so those rows score 0 on the burial term and are ranked by "
            "pLDDT alone. That",
            "  is the right answer rather than a gap: measured on the open changes, SF3B1's "
            "disordered N-terminus",
            "  runs 22% fatal against 42% in the solenoid from 463 on.",
            "- **Inside KPNB1 every residue is ordered.** The protein is one HEAT solenoid, mean "
            "pLDDT 95, so pLDDT",
            "  separates nothing there and burial carries the whole signal: measured on the open "
            "changes, KPNB1's",
            "  buried-and-ordered changes run 42% fatal against 25% for the rest. KPNB1 holds out "
            "no tier C change",
            "  at all, which is why a rule that calls only 'a handful' of its 26 cannot work.",
            ""]
    return "\n".join(out)


# --------------------------------------------------------------------------- version 4
# Learned by agent/learn_rule.py on the measurable (never held-out) missense changes of the three
# targets, selected under nested leave-one-protein-out and re-checked on a fresh seed at the real
# budget. Every input to BASE is public (structure, AlphaFold, BLOSUM62); the neighbour term is
# measured by the agent itself, in its own run. No measured value is written into the preamble.
W_BLOSUM = 0.25
K_NEIGHBOUR = 2.0
WINDOW = 25
CALL_FRACTION = 0.30


def _blosum():
    d = json.load(open(os.path.join(KNOW, "substitution_chemistry.json"), encoding="utf-8"))
    block = d["blosum62"]
    for key in ("matrix", "values", "scores", "data"):
        if key in block and isinstance(block[key], dict):
            return block[key]
    return {k: v for k, v in block.items() if isinstance(v, dict)}


def _z(values):
    good = [v for v in values if v is not None]
    if len(good) < 2:
        return lambda v: 0.0
    m = sum(good) / len(good)
    s = (sum((v - m) ** 2 for v in good) / len(good)) ** 0.5 or 1.0
    return lambda v: 0.0 if v is None else (v - m) / s


def section_v4(held, open_missense, measure, proteins_path=None):
    """The v4 ranking table: a public base severity plus the neighbours the agent will measure.

    `open_missense` maps gene -> open (askable) missense change dicts, which set the z-scale of each
    public feature. `measure` maps gene -> the missense ids the agent is told to measure.
    """
    rsa, plddt, seq = load()
    blosum = _blosum()
    domains = None
    if proteins_path and os.path.isfile(proteins_path):
        data = json.load(open(proteins_path, encoding="utf-8"))
        domains = {g: p.get("domains", []) for g, p in data.get("proteins", {}).items()}
    for gene in TARGETS:
        annotate(held[gene], rsa, plddt, seq, domains)
        annotate(open_missense[gene], rsa, plddt, seq, domains)
        for r in held[gene] + open_missense[gene]:
            r["blosum"] = None if r["stop"] else blosum.get(r["ref_aa"], {}).get(r["alt_aa"])

    out = ["## 3. YOUR RANKING: A FREE BASE SEVERITY, CORRECTED BY WHAT YOU MEASURE NEXT DOOR",
           "",
           "Each held-out missense change gets one number, `final`, and higher means more likely "
           "fatal:",
           "",
           "    final = base - 2 * (nb - M)",
           "",
           "- `base` is in the table below. It is `-z(RSA) + z(pLDDT) + 0.25 * z(BLOSUM62)`, each "
           "feature z-scored",
           "  over this protein's open missense changes, an unknown RSA scoring 0. Buried, ordered "
           "and chemically",
           "  MILD scores high: on these screens the fatal changes are the conservative ones, "
           "measured on open data.",
           "- `nb` is the mean log fold change YOU MEASURE on the change's listed neighbours (open "
           "changes of the",
           f"  same protein within {WINDOW} residues, all on your MEASURE LIST in section 1a). If "
           "none is listed, nb = M.",
           "- `M` is the mean log fold change of the 18 missense changes you measured in that "
           "protein.",
           "",
           "So a held-out change whose neighbourhood measures worse than the protein's average "
           "moves up, and one",
           "in a neighbourhood that measures fine moves down. Rows are sorted by `base`, worst "
           "first.",
           ""]
    for gene in TARGETS:
        opens = open_missense[gene]
        zr = _z([r["rsa"] for r in opens])
        zp = _z([r["plddt"] for r in opens])
        zb = _z([r["blosum"] for r in opens])
        mpos = {m: int(m[1:-1]) for m in measure[gene]}
        mis = [r for r in held[gene] if not r["stop"]]
        for r in mis:
            r["base"] = -zr(r["rsa"]) + zp(r["plddt"]) + W_BLOSUM * zb(r["blosum"])
            r["nbrs"] = [m for m, p in mpos.items() if abs(p - r["position"]) <= WINDOW]
        mis.sort(key=lambda r: -r["base"])
        k = round(CALL_FRACTION * len(mis))
        stop = sorted([r for r in held[gene] if r["stop"]], key=lambda r: r["position"])
        out.append(f"**{gene}: {len(mis)} held-out missense changes. Call the top {k} by "
                   f"`final` fatal.**")
        out.append("| change | RSA | pLDDT | BLOSUM | base | neighbours to average for nb |")
        out.append("|---|---|---|---|---|---|")
        for r in mis:
            srsa = "n/a" if r["rsa"] is None else f"{r['rsa']:.2f}"
            out.append(f"| {r['ref_aa']}{r['position']}{r['alt_aa']} | {srsa} | {r['plddt']:.0f} "
                       f"| {r['blosum']} | {r['base']:+.2f} | "
                       f"{' '.join(r['nbrs']) if r['nbrs'] else 'none: use nb = M'} |")
        out.append(f"  and {len(stop)} held-out stop codons, scored separately: "
                   + " ".join(f"{r['ref_aa']}{r['position']}*" for r in stop))
        out.append("")
    return "\n".join(out)
