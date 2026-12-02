"""T3-Q1 step 4: build scorability.csv -- one row per (gene, position, ref_aa, alt_aa, cell_line).

Run:  python -P t3q1_build.py <guide_lfc.csv> <T3-Q1-cds.json> <T3-Q1-exons.json> <outdir>

Every column's provenance is in the companion .md. Nothing here is fitted to anything: the only
numbers that enter are counts, the control-guide 5th percentile, and an ORDINAL encoding of one
qualitative sentence from Komor 2016.
"""
import csv, json, math, sys, collections

GUIDES, CDSJ, EXONJ, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a + b + c] = _aa[_i]; _i += 1
COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}

# ---------------------------------------------------------------- the motif scale, and its warrant
# Komor AC, Kim YB, Packer MS, Zuris JA, Liu DR. Nature 2016;533:420-424. doi 10.1038/nature17946.
# Read PART (PMC4873371 JATS XML, Results + Fig. 2 legend, parsed by script 2026-12-02).
# Verbatim, Results: "BE1 activity followed the order T C >= C C >= A C > G C, with maximum editing
# efficiency achieved when the target C is at or near position 7".
# Verbatim, Results: "Editing efficiency was independent of sequence context unless the base
# immediately 5' of the target C was a G, in which case editing efficiency was substantially lower".
# NO RATE RATIO IS GIVEN IN THE TEXT. The scale below is therefore an ORDINAL ENCODING OF AN ORDINAL
# STATEMENT, not a rate. The only break the primary text asserts with a strict ">" is GC below the
# other three, so that is the only break this encoding leans on.
MOTIF_CLASS = {"T": "favourable", "C": "favourable", "A": "neutral", "G": "disfavoured"}
MOTIF_WEIGHT = {"favourable": 1.0, "neutral": 0.5, "disfavoured": 0.0}


def translate_codon(c):
    return CODON.get(c.upper(), "X")


def parse_entry(e):
    """'T589I' -> ('T', 589, 'I'); 'Q506*' -> ('Q', 506, '*'). None if unparseable."""
    if len(e) < 3:
        return None
    ref, alt = e[0], e[-1]
    try:
        pos = int(e[1:-1])
    except ValueError:
        return None
    return ref, pos, alt


# ---------------------------------------------------------------- load the coding sequences
cdsd = json.load(open(CDSJ, encoding="utf-8"))["genes"]
exond = json.load(open(EXONJ, encoding="utf-8"))["genes"]


def motif_for(gene, pos, ref, alt):
    """Derive the nucleotide immediately 5' of the deaminated cytosine, on the strand that CARRIES
    that cytosine, from the coding sequence alone. Returns a dict; `status` says what happened."""
    rec = cdsd.get(gene, {})
    if rec.get("status") != "ok" or rec.get("match") != "exact_full":
        return {"status": "no_cds"}
    cds = rec["cds"]
    i0 = 3 * (pos - 1)
    if i0 + 3 > len(cds):
        return {"status": "position_past_cds_end"}
    codon = cds[i0:i0 + 3].upper()
    if translate_codon(codon) != ref:
        return {"status": "codon_does_not_encode_ref", "codon": codon,
                "codon_aa": translate_codon(codon)}
    ex = exond.get(gene, {})
    starts = set(ex.get("cds_exon_starts", [])) if ex.get("status") == "ok" else None
    ends = set(ex.get("cds_exon_ends", [])) if ex.get("status") == "ok" else None

    cands = []
    for k in range(3):
        base = codon[k]
        for newbase, strand in (("T", "sense"), ("A", "antisense")):
            # sense C->T  (the cytosine is on the coding strand)
            # sense G->A  (the cytosine is on the template strand; G->A is how it reads here)
            if strand == "sense" and base != "C":
                continue
            if strand == "antisense" and base != "G":
                continue
            newcodon = codon[:k] + newbase + codon[k + 1:]
            if translate_codon(newcodon) != alt:
                continue
            idx = i0 + k
            if strand == "sense":
                if starts is not None and idx in starts:
                    nt, st = "", "exon_junction_5prime_unknown"
                elif idx == 0:
                    nt, st = "", "cds_start_5prime_outside_cds"
                else:
                    nt, st = cds[idx - 1].upper(), "ok"
            else:
                if ends is not None and idx in ends:
                    nt, st = "", "exon_junction_5prime_unknown"
                elif idx + 1 >= len(cds):
                    nt, st = "", "cds_end_5prime_outside_cds"
                else:
                    nt, st = COMP.get(cds[idx + 1].upper(), "N"), "ok"
            cands.append({"codon_index": k, "cds_index": idx, "strand": strand,
                          "sense_change": base + ">" + newbase, "nt5": nt, "nt_status": st})
    if not cands:
        return {"status": "no_single_CBE_route", "codon": codon}
    classes = {MOTIF_CLASS.get(c["nt5"], "unknown") for c in cands}
    out = {"status": "ok", "codon": codon, "n_candidate_bases": len(cands),
           "candidates": cands}
    if len(cands) == 1:
        out["nt5"] = cands[0]["nt5"]
        out["motif_class"] = MOTIF_CLASS.get(cands[0]["nt5"], "unknown")
        out["strand"] = cands[0]["strand"]
        out["nt_status"] = cands[0]["nt_status"]
    elif len(classes) == 1:
        out["nt5"] = cands[0]["nt5"] if len({c["nt5"] for c in cands}) == 1 else ""
        out["motif_class"] = classes.pop()
        out["strand"] = "multiple"
        out["nt_status"] = "multiple_bases_same_class"
    else:
        out["nt5"] = ""
        out["motif_class"] = "ambiguous"
        out["strand"] = "multiple"
        out["nt_status"] = "multiple_bases_different_class"
    return out


# ---------------------------------------------------------------- pass 1: control cut per cell line+editor
ctrl = collections.defaultdict(list)
with open(GUIDES, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        if row["category"] == "No Mutation":
            try:
                ctrl[(row["cell_line"], row["editor"])].append(float(row["LFC"]))
            except ValueError:
                pass
CUT = {}
for k, v in ctrl.items():
    v = sorted(v); n = len(v); idx = 0.05 * (n - 1); lo = int(idx); hi = min(lo + 1, n - 1)
    CUT[k] = v[lo] + (idx - lo) * (v[hi] - v[lo])
print("fatal cut (5th percentile of non-targeting control guides) per cell_line|editor:")
for k, v in sorted(CUT.items()):
    print(f"  {k[0]}|{k[1]}: {v:.4f}  (n={len(ctrl[k])})")

# ---------------------------------------------------------------- pass 2: accumulate
# change key -> per cell line record
CH = collections.defaultdict(lambda: {"lfc": [], "n_edits": [], "n_aa": [], "byst": set(),
                                      "editors": set(), "guide_ids": set(), "cats": set(),
                                      "nonaa": set(), "n_clean": 0})
SIL = collections.defaultdict(lambda: {"lfc": [], "below": 0, "n": 0})   # (gene, cell_line)
STOPGAIN_GENE = collections.defaultdict(lambda: {"lfc": [], "n": 0})     # (gene, cell_line)
n_rows = n_used = 0
bad_entries = collections.Counter()

with open(GUIDES, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        n_rows += 1
        cat = row["category"]
        if cat in ("No Mutation", "Intron", "Splice Site", "UTR", ""):
            continue
        try:
            lfc = float(row["LFC"])
        except ValueError:
            bad_entries["unparseable_LFC"] += 1
            continue
        gene, cell, ed, gid = row["gene"], row["cell_line"], row["editor"], row["guide_id"]
        cut = CUT.get((cell, ed))
        raw = [e for e in row["mutation_list"].split(";") if e]
        parsed = [parse_entry(e) for e in raw]
        # A token that is not an amino-acid edit at all: `UTR`, or `EXON5:+1` style splice-site
        # annotations. These are NOT noise. A guide carrying one edits something outside the codon
        # series -- an untranslated region, or a splice donor/acceptor -- and a splice lesion removes
        # or retains a whole exon, which is a far larger event than one substitution. Such a guide
        # therefore cannot isolate the amino-acid change the row is named after.
        nonaa = [t for t, p in zip(raw, parsed) if p is None]
        for t in nonaa:
            bad_entries["nonaa_edit_token:" + ("UTR" if t == "UTR" else "EXON_offset")] += 1
        entries = [e for e in parsed if e]
        changing = [e for e in entries if e[0] != e[2]]
        if cat == "Silent" and not changing:
            s = SIL[(gene, cell)]
            s["lfc"].append(lfc); s["n"] += 1
            if cut is not None and lfc < cut:
                s["below"] += 1
            continue
        if cat == "Silent" and changing:
            bad_entries["silent_category_with_aa_change"] += 1
            # fall through: it is treated as a change-bearing guide, and the anomaly is recorded
        if cat == "Nonsense":
            sg = STOPGAIN_GENE[(gene, cell)]
            sg["lfc"].append(lfc); sg["n"] += 1
        for (ref, pos, alt) in changing:
            key = (gene, pos, ref, alt, cell)
            r = CH[key]
            r["lfc"].append(lfc)
            r["n_edits"].append(int(row["n_edits"]))
            r["n_aa"].append(len(changing))
            r["editors"].add(ed)
            r["guide_ids"].add(gid)
            r["cats"].add(cat)
            r["nonaa"].update(nonaa)
            # a guide ISOLATES this change only if it makes exactly one amino-acid change AND no
            # untranslated-region or splice-site edit
            if len(changing) == 1 and not nonaa:
                r["n_clean"] += 1
            for (r2, p2, a2) in changing:
                if (r2, p2, a2) != (ref, pos, alt):
                    r["byst"].add(f"{r2}{p2}{a2}")
            n_used += 1
print(f"\nrows read {n_rows}; change-entry observations accumulated {n_used}; "
      f"distinct (gene,pos,ref,alt,cell_line) keys {len(CH)}")
print("anomalies:", dict(bad_entries))

# ---------------------------------------------------------------- silent null
silent_null = {}
for (gene, cell), s in SIL.items():
    n = s["n"]
    m = sum(s["lfc"]) / n if n else None
    sd = (math.sqrt(sum((x - m) ** 2 for x in s["lfc"]) / (n - 1)) if n > 1 else None)
    silent_null[(gene, cell)] = {"n": n, "mean": m, "sd": sd,
                                 "frac_below_cut": s["below"] / n if n else None}

# ---------------------------------------------------------------- motif cache (per gene,pos,ref,alt)
motif_cache = {}
motif_status = collections.Counter()
for (gene, pos, ref, alt, cell) in CH:
    mk = (gene, pos, ref, alt)
    if mk not in motif_cache:
        motif_cache[mk] = motif_for(gene, pos, ref, alt)
        motif_status[motif_cache[mk]["status"]] += 1
print("\nmotif derivation status over distinct (gene,pos,ref,alt):", dict(motif_status))
nt_status = collections.Counter(m.get("nt_status", "-") for m in motif_cache.values())
print("5' neighbour status:", dict(nt_status))
cls = collections.Counter(m.get("motif_class", "-") for m in motif_cache.values())
print("motif class:", dict(cls))

# ---------------------------------------------------------------- write scorability.csv
FIELDS = ["gene", "position", "ref_aa", "alt_aa", "cell_line",
          "verdict", "verdict_attributability",
          "n_guides", "n_edits_max", "n_edits_min",
          "n_guides_isolating", "bystander_aa_changes", "bystander_nonaa_edits",
          "motif_5prime_nt", "motif_class", "motif_strand", "motif_nt_status",
          "motif_codon", "motif_n_candidate_bases",
          "propensity_computed",
          "silent_null_mean", "silent_null_sd", "silent_null_frac_below_cut", "silent_null_n",
          "mean_lfc", "min_lfc", "fatal_cut", "label_public_rule",
          "category", "editors", "evidence_note"]

rows_out = []
for (gene, pos, ref, alt, cell), r in sorted(CH.items()):
    m = motif_cache[(gene, pos, ref, alt)]
    mclass = m.get("motif_class", "unknown") if m["status"] == "ok" else "unknown"
    nt5 = m.get("nt5", "") if m["status"] == "ok" else ""
    prop = MOTIF_WEIGHT.get(mclass, "")
    ng = len(r["guide_ids"])
    n_iso = r["n_clean"]
    att = "measured" if n_iso >= 1 else "unattributable"
    if att == "unattributable":
        verdict = "unattributable"
    elif mclass == "disfavoured":
        verdict = "unmeasured"
    else:
        verdict = "measured"
    # proto5's PUBLIC three-valued rule (sandbox.py header comment), recomputed here for testing only
    eds = sorted(r["editors"])
    cut = CUT.get((cell, eds[0])) if eds else None
    mean_lfc = sum(r["lfc"]) / len(r["lfc"])
    if cut is not None and mean_lfc < cut:
        lab = "fatal"
    elif cut is not None and ng >= 2 and min(r["lfc"]) >= cut:
        lab = "tolerated"
    else:
        lab = "undetermined"
    sn = silent_null.get((gene, cell), {})
    note = []
    if m["status"] != "ok":
        note.append("motif:" + m["status"])
    elif m.get("nt_status") != "ok":
        note.append("motif:" + str(m.get("nt_status")))
    if att == "unattributable":
        note.append(f"no guide isolates this change; every one of {ng} guide(s) also makes "
                    f"{sorted(r['byst']) + sorted(r['nonaa'])}")
    if r["nonaa"]:
        note.append("at least one guide also edits an untranslated region or a splice site: "
                    + ";".join(sorted(r["nonaa"])))
    rows_out.append({
        "gene": gene, "position": pos, "ref_aa": ref, "alt_aa": alt, "cell_line": cell,
        "verdict": verdict, "verdict_attributability": att,
        "n_guides": ng, "n_edits_max": max(r["n_edits"]), "n_edits_min": min(r["n_edits"]),
        "n_guides_isolating": n_iso,
        "bystander_aa_changes": ";".join(sorted(r["byst"])),
        "bystander_nonaa_edits": ";".join(sorted(r["nonaa"])),
        "motif_5prime_nt": nt5, "motif_class": mclass,
        "motif_strand": m.get("strand", ""), "motif_nt_status": m.get("nt_status", m["status"]),
        "motif_codon": m.get("codon", ""), "motif_n_candidate_bases": m.get("n_candidate_bases", ""),
        "propensity_computed": prop,
        "silent_null_mean": round(sn["mean"], 6) if sn.get("mean") is not None else "",
        "silent_null_sd": round(sn["sd"], 6) if sn.get("sd") is not None else "",
        "silent_null_frac_below_cut": round(sn["frac_below_cut"], 6) if sn.get("frac_below_cut") is not None else "",
        "silent_null_n": sn.get("n", 0),
        "mean_lfc": round(mean_lfc, 6), "min_lfc": round(min(r["lfc"]), 6),
        "fatal_cut": round(cut, 6) if cut is not None else "",
        "label_public_rule": lab,
        "category": ";".join(sorted(r["cats"])), "editors": ";".join(eds),
        "evidence_note": " | ".join(note),
    })

with open(OUT + "/scorability.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows_out)
print(f"\nwrote {len(rows_out)} rows to {OUT}/scorability.csv")

with open(OUT + "/T3-Q1-silent-null.json", "w", encoding="utf-8") as f:
    json.dump({"_meta": {"definition": "per (gene, cell_line): mean, SD and fraction below the fatal "
                                       "cut of the LFC of guides whose category is Silent and whose "
                                       "mutation_list carries no amino-acid change",
                         "cut": "5th percentile of that cell line's and editor's non-targeting "
                                "control guides, linear interpolation",
                         "cut_values": {f"{a}|{b}": round(v, 6) for (a, b), v in sorted(CUT.items())}},
               "silent_null": {f"{g}|{c}": v for (g, c), v in sorted(silent_null.items())},
               "stopgain_by_gene_line": {f"{g}|{c}": {"n": v["n"],
                                                      "mean": round(sum(v["lfc"]) / v["n"], 6)}
                                         for (g, c), v in sorted(STOPGAIN_GENE.items()) if v["n"]}},
              f, indent=1)
print(f"wrote {OUT}/T3-Q1-silent-null.json")
