"""Overlap a MaveDB per-variant score table with our base-editing screen, at the EXACT substitution.
Usage: python -P disease/mave_overlap.py <guide_lfc.csv> <reference_sequences.json> <gene> <label> <scores.csv> [more label/csv pairs]

Reads the hgvs_pro column (e.g. p.Ser2483Asn), converts to one-letter, and joins on
(gene, position, reference amino acid, alternate amino acid). The reference amino acid is CHECKED against
the sequence the screen numbers along, so a numbering mismatch is caught rather than producing wrong joins
(the lesson of D-202). Scores are left on their own scale and direction is reported, not assumed.
The score CSV is DOWNLOADED, UNTRUSTED data: it lives in its own directory and is passed in as a path.
"""
import csv, json, re, statistics, sys, collections

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
PRO = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)$")
EDIT = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")
FATAL = -0.855

guide_csv, refpath, gene = sys.argv[1:4]
pairs = list(zip(sys.argv[4::2], sys.argv[5::2]))
seq = json.load(open(refpath, encoding="utf-8"))["genes"][gene]["sequence"]

screen = collections.defaultdict(list)
for r in csv.DictReader(open(guide_csv, encoding="utf-8")):
    if r["gene"] != gene or r["category"] not in ("Missense", "Nonsense"):
        continue
    eds = [EDIT.match(t.strip()) for t in r["mutation_list"].split(";")]
    eds = [(int(m.group(2)), m.group(1), m.group(3)) for m in eds if m and m.group(1) != m.group(3)]
    for e in eds:
        screen[e].append((r["cell_line"], r["editor"], float(r["LFC"]), len(eds) == 1))

for label, path in pairs:
    mave, bad, nonprot = {}, 0, 0
    for r in csv.DictReader(open(path, encoding="utf-8")):
        h = (r.get("hgvs_pro") or "NA").strip()
        if h in ("NA", ""):
            nonprot += 1
            continue
        m = PRO.match(h)
        if not m or m.group(1) not in AA3:
            bad += 1
            continue
        pos, rf = int(m.group(2)), AA3[m.group(1)]
        alt = AA3[m.group(3)]
        if not (0 < pos <= len(seq)) or seq[pos - 1] != rf:
            bad += 1
            continue
        try:
            mave[(pos, rf, alt)] = float(r["score"])
        except (TypeError, ValueError):
            bad += 1
    inter = sorted(set(mave) & set(screen))
    print(f"\n=== {gene} / {label} ===")
    print(f"  MaveDB rows usable as protein changes: {len(mave)}; no protein consequence (intronic/splice/"
          f"synonymous): {nonprot}; unparseable or reference-mismatch: {bad}")
    print(f"  our screen: {len(screen)} distinct changes | EXACT-substitution overlap: {len(inter)}")
    if not inter:
        continue
    mis = [k for k in inter if k[2] != "*"]
    print(f"  of the overlap, missense: {len(mis)}, stop-gain: {len(inter)-len(mis)}   "
          f"(variant type stated per D-024)")
    rows = []
    for k in inter:
        obs = screen[k]
        lfc = statistics.mean(x[2] for x in obs)
        rows.append((k, mave[k], lfc, any(x[3] for x in obs), sorted({x[0] for x in obs})))
    ms = [r[1] for r in rows]
    print(f"  MaveDB score range over the overlap: {min(ms):+.3f} to {max(ms):+.3f}, median {statistics.median(ms):+.3f}")

    def spearman(a, b):
        def rank(v):
            s = sorted(range(len(v)), key=lambda i: v[i]); out = [0.0] * len(v); i = 0
            while i < len(s):
                j = i
                while j + 1 < len(s) and v[s[j + 1]] == v[s[i]]:
                    j += 1
                for t in range(i, j + 1):
                    out[s[t]] = (i + j) / 2 + 1
                i = j + 1
            return out
        ra, rb = rank(a), rank(b)
        ma, mb = statistics.mean(ra), statistics.mean(rb)
        num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
        den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
        return num / den if den else 0.0

    for lab, sub in (("ALL overlapping changes", rows), ("MISSENSE only", [r for r in rows if r[0][2] != "*"])):
        if len(sub) < 4:
            print(f"  {lab}: n={len(sub)}, too few to correlate")
            continue
        rho = spearman([r[1] for r in sub], [r[2] for r in sub])
        nf = sum(1 for r in sub if r[2] < FATAL)
        print(f"  {lab}: n={len(sub)}  Spearman(MaveDB score, our LFC) = {rho:+.3f}  "
              f"| {nf} of {len(sub)} fatal in our screen at {FATAL}")
    print("  the 12 changes with the LOWEST MaveDB score (most damaging by that assay):")
    for k, sc, lfc, single, lines in sorted(rows, key=lambda r: r[1])[:12]:
        print(f"     {gene} {k[1]}{k[0]}{k[2]:2s} mave={sc:+8.3f}  ourLFC={lfc:+7.3f} "
              f"{'FATAL' if lfc < FATAL else '     '}  single_guide={single}  lines={','.join(lines)}")
