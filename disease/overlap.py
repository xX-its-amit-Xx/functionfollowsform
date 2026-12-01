"""ClinVar x base-editing-screen overlap for the 47 box genes, with protein numbering reconciled, not assumed.
Usage: python -P disease/overlap.py <guide_lfc.csv> <clinvar_dir> <reference_sequences.json> <position_map.json> <out_dir>

Matching key: gene SYMBOL + protein position + reference AA + alternate AA (the exact change: D-014, D-017).

THE NUMBERING PROBLEM AND HOW IT IS SOLVED HERE.
  The screen table and ClinVar each count residues along a protein sequence, and they are not always the
  SAME sequence. ffff-features established which sequence the screen counts along (features/position_check.md,
  D-300): canonical UniProt for 43 of 47 genes, but a non-canonical isoform for BRCA1 (P38398-7, 1884 aa),
  HNRNPU (Q00839-2), NF1 (P21359-2) and PELP1 (+50 N-terminal residues). ClinVar numbers along a RefSeq
  protein, which may be a different isoform again - including for genes where the screen IS canonical
  (STEAP3, FOXA2, KRAS, RPS20).
  Rather than trust an offset or discard those genes, every ClinVar record is translated through a map built
  by ALIGNING the RefSeq protein ClinVar names in its own title against the screen's reference sequence
  (disease/build_position_map.py). A position inside a stretch present in RefSeq but absent from the screen's
  isoform has no counterpart and is recorded unmappable rather than matched to a neighbour.
  Every record is then CHECKED: its own reference amino acid must sit at the mapped position in the screen's
  sequence. Records failing that check are counted and excluded, never matched. The per-gene pass rate is
  reported so the reader can see the join was verified rather than asserted.
"""
import csv, json, os, re, sys, collections, statistics

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V", "Ter": "*"}
PAT = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*)\)")
TX = re.compile(r"^(N[MR]_\d+)\.")
EDIT = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")
PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BLB = {"Benign", "Likely benign", "Benign/Likely benign"}
STARS = {"practice guideline": 4, "reviewed by expert panel": 3,
         "criteria provided, multiple submitters, no conflicts": 2,
         "criteria provided, conflicting classifications": 1, "criteria provided, single submitter": 1}
FATAL = -0.855  # D-017: 5th percentile of the non-targeting control guides

guide_csv, cdir, refpath, mappath, odir = sys.argv[1:6]
os.makedirs(odir, exist_ok=True)
REF = json.load(open(refpath, encoding="utf-8"))["genes"]
PMAP = json.load(open(mappath, encoding="utf-8"))


def map_pos(gene, tx, pos):
    """ClinVar position -> screen position. Returns None if that residue has no counterpart."""
    g = PMAP.get(gene)
    if not g:
        return pos               # no map needed: the two sequences are the same one
    t = g.get(tx)
    if t is None:
        return None              # a transcript we did not align: refuse to guess
    for s, e, off in t["blocks"]:
        if s <= pos <= e:
            return pos + off
    return None


# ---- screen side -------------------------------------------------------------------------------------------
changes = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(guide_csv, encoding="utf-8")):
    if r["category"] not in ("Missense", "Nonsense"):
        continue
    eds = []
    for tok in r["mutation_list"].split(";"):
        m = EDIT.match(tok.strip())
        if m and m.group(1) != m.group(3):
            eds.append((int(m.group(2)), m.group(1), m.group(3)))
    for e in eds:
        changes[r["gene"]][e].append((r["cell_line"], r["editor"], float(r["LFC"]), len(eds) == 1))

summary, matched = [], []
for gene in sorted(changes):
    ref = REF[gene]
    seq = ref["sequence"]
    cv = json.load(open(os.path.join(cdir, f"{gene}.clinvar.json"), encoding="utf-8"))
    cvc = {}
    unparsed = unmapped = refmismatch = accepted = 0
    txs = collections.Counter()
    for rec in cv["records"]:
        t = rec["title"] or ""
        m, mt = PAT.search(t), TX.match(t)
        if not m or f"({gene})" not in t or m.group(1) not in AA3:
            unparsed += 1
            continue
        alt = "*" if m.group(3) in ("Ter", "*") else AA3.get(m.group(3))
        if alt is None:
            unparsed += 1
            continue
        cpos, rf = int(m.group(2)), AA3[m.group(1)]
        txs[mt.group(1) if mt else "?"] += 1
        spos = map_pos(gene, mt.group(1) if mt else "?", cpos)
        if spos is None:
            unmapped += 1
            continue
        if not (0 < spos <= len(seq)) or seq[spos - 1] != rf:
            refmismatch += 1
            continue
        accepted += 1
        key = (spos, rf, alt)
        cls = "PLP" if rec["germline"] in PLP else "BLB" if rec["germline"] in BLB else "OTHER"
        stars = STARS.get(rec["review_status"], 0)
        old = cvc.get(key)
        if old is None or (cls != "OTHER" and old["cls"] == "OTHER") or (cls == old["cls"] and stars > old["stars"]):
            cvc[key] = {"cls": cls, "stars": stars, "acc": rec["accession"], "germline": rec["germline"],
                        "review": rec["review_status"], "traits": rec["traits"], "clinvar_pos": cpos}

    sc = changes[gene]
    spos_set = {k[0] for k in sc}
    single = {k for k, v in sc.items() if any(x[3] for x in v)}
    plp = {k for k, v in cvc.items() if v["cls"] == "PLP"}
    plp2 = {k for k in plp if cvc[k]["stars"] >= 2}
    blb = {k for k, v in cvc.items() if v["cls"] == "BLB"}
    considered = accepted + unmapped + refmismatch
    summary.append({
        "gene": gene, "screen_sequence_id": ref["sequence_id"], "screen_is_canonical": ref["is_canonical"],
        "protein_len": ref["length"], "clinvar_transcripts": ";".join(f"{k}:{v}" for k, v in txs.most_common(3)),
        "remapped": "yes" if gene in PMAP else "no (same sequence)",
        "clinvar_records": cv["fetched"], "clinvar_unparsed": unparsed,
        "clinvar_accepted": accepted, "clinvar_unmappable": unmapped, "clinvar_ref_mismatch": refmismatch,
        "clinvar_accept_frac": round(accepted / considered, 4) if considered else 0.0,
        "clinvar_changes": len(cvc),
        "screen_positions": len(spos_set), "screen_changes": len(sc), "screen_changes_single_edit": len(single),
        "plp_changes": len(plp), "plp_2star": len(plp2), "plp_positions": len({k[0] for k in plp}),
        "plp_pos_overlap": len({k[0] for k in plp} & spos_set),
        "plp_exact_overlap": len(plp & set(sc)), "plp_exact_single_edit": len(plp & single),
        "plp2_exact_overlap": len(plp2 & set(sc)),
        "blb_changes": len(blb), "blb_exact_overlap": len(blb & set(sc)),
        "any_class_exact_overlap": len(set(cvc) & set(sc)),
    })
    for k in sorted(set(cvc) & set(sc)):
        v, obs = cvc[k], sc[k]
        be3 = [x[2] for x in obs if x[1] == "be3"]
        mean = statistics.mean(x[2] for x in obs)
        matched.append({
            "gene": gene, "screen_pos": k[0], "clinvar_pos": v["clinvar_pos"], "ref": k[1], "alt": k[2],
            "clinvar_class": v["cls"], "germline": v["germline"], "review_stars": v["stars"],
            "accession": v["acc"], "n_rows": len(obs), "single_edit_guide": any(x[3] for x in obs),
            "mean_lfc": round(mean, 3),
            "mean_lfc_be3": round(statistics.mean(be3), 3) if be3 else "",
            "min_lfc": round(min(x[2] for x in obs), 3),
            "fatal_at_d017": "YES" if mean < FATAL else "no",
            "cell_lines": "|".join(sorted({x[0] for x in obs})), "trait": (v["traits"] or [""])[0],
        })

for name, rows in (("overlap_by_gene.csv", summary), ("overlap_matched_changes.csv", matched)):
    with open(os.path.join(odir, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

tot = lambda k: sum(r[k] for r in summary)
print(f"genes: {len(summary)}")
print(f"ClinVar records: {tot('clinvar_records')} fetched; {tot('clinvar_unparsed')} not a parseable protein change; "
      f"of the rest {tot('clinvar_accepted')} accepted, {tot('clinvar_unmappable')} unmappable (no counterpart "
      f"in the screen's isoform), {tot('clinvar_ref_mismatch')} rejected on reference-amino-acid mismatch")
low = [r for r in summary if r["clinvar_accept_frac"] < 0.95 and r["clinvar_accepted"] + r["clinvar_unmappable"] > 0]
print(f"genes still below 95% acceptance: {len(low)}" + (f" -> {[(r['gene'], r['clinvar_accept_frac']) for r in low]}" if low else ""))
print("\n--- OVERLAP ---")
for k in ("screen_positions", "screen_changes", "clinvar_changes", "plp_changes", "plp_2star",
          "plp_pos_overlap", "plp_exact_overlap", "plp_exact_single_edit", "plp2_exact_overlap",
          "blb_changes", "blb_exact_overlap", "any_class_exact_overlap"):
    print(f"  {k}: {tot(k)}")
for k in ("plp_exact_overlap", "plp2_exact_overlap", "blb_exact_overlap"):
    print(f"  genes with {k} >= 1: {sum(1 for r in summary if r[k] >= 1)} of {len(summary)}")
print("\n--- do ClinVar's calls agree with the screen? (D-017 threshold LFC < -0.855) ---")
for cls, lab in (("PLP", "pathogenic / likely pathogenic"), ("BLB", "benign / likely benign")):
    s = [m for m in matched if m["clinvar_class"] == cls]
    if s:
        n = sum(1 for m in s if m["fatal_at_d017"] == "YES")
        print(f"  {lab}: {len(s)} exact overlaps, {n} fatal ({n/len(s):.0%}), "
              f"median LFC {statistics.median(m['mean_lfc'] for m in s):+.3f}")
        s2 = [m for m in s if m["review_stars"] >= 2]
        if s2:
            n2 = sum(1 for m in s2 if m["fatal_at_d017"] == "YES")
            print(f"    of these, {len(s2)} with >=2 review stars: {n2} fatal ({n2/len(s2):.0%}), "
                  f"median LFC {statistics.median(m['mean_lfc'] for m in s2):+.3f}")
print("\ngene        screen_seq     remap | scr pos/chg | CV acc/unmap/mism | PLP chg/posovl/exact/2star | BLB exact")
for r in summary:
    print(f"{r['gene']:11s}{r['screen_sequence_id']:15s}{'Y' if r['remapped']=='yes' else '-':6s}| "
          f"{r['screen_positions']:4d}/{r['screen_changes']:4d} | {r['clinvar_accepted']:5d}/{r['clinvar_unmappable']:4d}/{r['clinvar_ref_mismatch']:4d} | "
          f"{r['plp_changes']:5d} {r['plp_pos_overlap']:4d} {r['plp_exact_overlap']:4d} {r['plp2_exact_overlap']:4d} | {r['blb_exact_overlap']:4d}")
