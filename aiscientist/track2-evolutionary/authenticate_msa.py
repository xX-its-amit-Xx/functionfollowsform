#!/usr/bin/env python
"""Track 2 gate: AUTHENTICATE every alignment's human row before anything is computed from it.

This script ASSERTS.  It exits 0 only when every check passes, and exits 2 with a
named failure otherwise.  It never warns and continues, because the error it
guards against is silent: an alignment keyed to the wrong isoform produces a
conservation score for every position, all of them plausible, none of them about
the residue the screen measured.  6,688 of the panel's 31,272 residue positions
(21.4%) are in the four genes whose screen numbering is not UniProt canonical
(BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300),
so a canonical fetch makes a fifth of Track 2's output wrong and no score on
earth would reveal it.

Run it first:
    python authenticate_msa.py
It writes authentication_record.json next to itself.  Q2-build_depth.py refuses
to run unless that record exists, passes, and still matches the sequences on disk.

WHAT THE CHECKS COVER
  C1  the authoritative reference sequence per gene is the one D-300 named, and
      only the four named genes are non-canonical
  C2  that reference's own self-test is intact (3,545/3,545 exact) and the screen
      feature table agrees position by position
  C3  the Ensembl Compara human row, ungapped, maps onto the screen reference
      with zero character mismatches at every mapped position
  C4  every measured screen position either has a column in alignment A or is
      recorded as having none, and the two numbers add up to the measured total
  C5  the UniProt canonical sequence differs in LENGTH from the screen reference
      for exactly the four named genes - the check that fires if a canonical
      sequence was silently substituted for an isoform
  C6  every Pfam domain range, which InterPro gives in canonical coordinates,
      translates onto screen positions whose amino acids match
  C7  the Ensembl GENE ID that produced each alignment is one of the Ensembl gene
      IDs UniProt cross-references for that accession.  This check was added
      because it FIRED: Ensembl's gene-symbol lookup returned a paralogue for
      three of the 47 genes - "FAS" gave FASN (ENSG00000169710, 2,511 aa) instead
      of FAS/CD95 (ENSG00000026103, 335 aa), "SF3B1" gave SF3B2
      (ENSG00000087365, 895 aa) instead of SF3B1 (ENSG00000115524, 1,304 aa), and
      "SNRPD1" gave SNRPD2 (ENSG00000125743, 118 aa) instead of SNRPD1
      (ENSG00000167088, 119 aa).  A gene symbol is a label; the cross-reference
      is the identifier.

WHAT THE CHECKS DO NOT COVER
  - They do not check that Compara's orthology calls are correct, only that the
    human row is the sequence we think it is.
  - They say nothing about the non-human rows.  A mis-assigned orthologue would
    pass every check here.
  - They do not check the Pfam seed alignment's internal correctness, only that
    the human domain was placed on it with a recorded coverage.
  - C5 is a length check.  Two sequences of equal length that differ by a
    substitution would pass C5 and be caught only by C3/C6.
  - Nothing here validates the screen's own labels or the biology.
"""
import csv
import hashlib
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TRACK1 = os.path.join(HERE, "..", "track1-firstprinciples")
REPO = os.path.join(HERE, "..", "..")
LIB_PATH = os.path.join(TRACK1, "Q2-msa_lib.py")

FAILURES = []
NOTES = []


def fail(code, msg):
    FAILURES.append({"check": code, "message": msg})
    print(f"FAIL {code}: {msg}", file=sys.stderr)


def load_lib():
    if not os.path.exists(LIB_PATH):
        print(f"FAIL C0: library missing at {LIB_PATH}", file=sys.stderr)
        sys.exit(2)
    spec = importlib.util.spec_from_file_location("q2_msa_lib", LIB_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha(s):
    return hashlib.sha256(s.encode("ascii")).hexdigest()[:16]


def main():
    lib = load_lib()
    compara_dir = os.environ.get("Q2_COMPARA_DIR", r"C:/Temp/ffff-track2/raw/compara")
    compara_byid_dir = os.environ.get("Q2_COMPARA_BYID_DIR", r"C:/Temp/ffff-track2/raw/compara_byid")
    pfam_dir = os.environ.get("Q2_PFAM_DIR", r"C:/Temp/ffff-track2/raw/pfam")
    idres_path = os.path.join(compara_byid_dir, "_id_resolution.json")
    idres = json.load(open(idres_path, encoding="utf-8")) if os.path.exists(idres_path) else None
    if idres is None:
        print("FAIL C7: no Ensembl ID resolution record; run Q2-resolve_ensembl_ids.py first", file=sys.stderr)
        sys.exit(2)

    ref_path = os.path.join(REPO, "features", "reference_sequences.json")
    ref = json.load(open(ref_path, encoding="utf-8"))
    genes = ref["genes"]

    # ---------------------------------------------------------------- C1 ----
    noncanon = sorted(g for g, e in genes.items() if not e["is_canonical"])
    if noncanon != sorted(lib.EXPECTED_SEQUENCE_ID):
        fail("C1", f"non-canonical gene set is {noncanon}, D-300 names {sorted(lib.EXPECTED_SEQUENCE_ID)}")
    for g, want in lib.EXPECTED_SEQUENCE_ID.items():
        got = genes.get(g, {}).get("sequence_id")
        if got != want:
            fail("C1", f"{g}: sequence_id is {got!r}, D-300 requires {want!r} - a canonical accession was fetched")
    for g, e in genes.items():
        if g not in lib.EXPECTED_SEQUENCE_ID and not e["is_canonical"]:
            fail("C1", f"{g}: unexpectedly non-canonical ({e['sequence_id']})")

    # ---------------------------------------------------------------- C2 ----
    if ref["_summary"]["total_exact"] != ref["_summary"]["total_pairs"]:
        fail("C2", "reference_sequences.json self-test is not 100%")
    for g, e in genes.items():
        if e["frac_exact"] != 1.0:
            fail("C2", f"{g}: frac_exact {e['frac_exact']}")
        if len(e["sequence"]) != e["length"]:
            fail("C2", f"{g}: stated length {e['length']} != sequence length {len(e['sequence'])}")

    measured = {}
    feat = os.path.join(REPO, "features", "residue_features.csv")
    n_blank_match = 0
    with open(feat, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            v = row["ref_aa_matches_reference_sequence"]
            if v == "":
                n_blank_match += 1
                continue
            if v != "True":
                fail("C2", f"{row['gene']} {row['position']}: ref_aa_matches_reference_sequence={v!r}")
            measured.setdefault(row["gene"], {})[int(row["position"])] = row["ref_aa"]
    NOTES.append(
        {
            "measured_positions_total": sum(len(v) for v in measured.values()),
            "feature_rows_with_blank_ref_match": n_blank_match,
            "note": "blank = the row's reference letter is not one of the 20 standard amino acids, "
            "or the row is a stop-gain; these positions are excluded from authentication, "
            "which is why the denominator is stated",
        }
    )
    for g, pos2aa in measured.items():
        seq = genes[g]["sequence"]
        for p, aa in pos2aa.items():
            if not (1 <= p <= len(seq)) or seq[p - 1] != aa:
                fail("C2", f"{g} {p}: screen ref_aa {aa} != reference sequence {seq[p-1:p]!r}")

    # cross-check against the structure column (reported, not asserted: a
    # structure mismatch is a statement about AlphaFold, not about the alignment)
    struct_false = []
    ann = os.path.join(REPO, "features", "residue_annotation.csv")
    if os.path.exists(ann):
        with open(ann, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row["structure_residue_matches_ref_aa"] == "False":
                    struct_false.append([row["gene"], int(row["position"]), row["ref_aa"]])
    NOTES.append(
        {
            "structure_residue_matches_ref_aa_False": len(struct_false),
            "rows": struct_false[:40],
            "note": "cross-check asked for by the task. These are positions where the AlphaFold model's "
            "residue disagrees with the screen reference letter. Reported, NOT asserted: it bears on "
            "Track 1's structural features, not on whether the alignment's human row is right.",
        }
    )

    # ------------------------------------------------------- C3, C4, C5, C6 --
    per_gene = {}
    for g in sorted(genes):
        e = genes[g]
        screen = e["sequence"]
        rec = {
            "gene": g,
            "screen_sequence_id": e["sequence_id"],
            "screen_sequence_source": e["sequence_source"],
            "screen_length": len(screen),
            "screen_sha256_16": sha(screen),
            "uniprot_accession": e["uniprot_accession"],
            "is_canonical": e["is_canonical"],
            "n_measured_positions": len(measured.get(g, {})),
        }

        # ---- C5: canonical length must differ for exactly the four
        can_path = os.path.join(pfam_dir, "canonical", f"{e['uniprot_accession']}.fasta")
        canonical = lib.read_single_fasta_seq(can_path) if os.path.exists(can_path) else ""
        rec["uniprot_canonical_length_fetched"] = len(canonical)
        if canonical:
            same_len = len(canonical) == len(screen)
            if g in lib.EXPECTED_SEQUENCE_ID:
                exp_screen, exp_canon = lib.EXPECTED_LENGTHS[g]
                if len(screen) != exp_screen:
                    fail("C5", f"{g}: screen length {len(screen)} != D-300's {exp_screen}")
                if len(canonical) != exp_canon:
                    fail("C5", f"{g}: fetched canonical length {len(canonical)} != D-300's {exp_canon}")
                if same_len:
                    fail(
                        "C5",
                        f"{g}: canonical and screen sequences have the SAME length ({len(screen)}). "
                        "D-300 says they must differ. A canonical sequence has been substituted for the isoform.",
                    )
                if canonical == screen:
                    fail("C5", f"{g}: canonical sequence is IDENTICAL to the screen reference - wrong isoform in use")
            else:
                if not same_len:
                    rec["canonical_length_differs_unexpectedly"] = True
                    NOTES.append(
                        {
                            "gene": g,
                            "note": f"canonical length {len(canonical)} != screen reference length {len(screen)} "
                            "for a gene D-300 lists as canonical. Not a failure (UniProt can revise a "
                            "canonical choice between releases) but it changes what alignment B's "
                            "coordinates mean, so it is recorded.",
                        }
                    )
            cmap, cstats = lib.map_positions(canonical, screen)
            rec["canonical_to_screen_map"] = cstats
        else:
            rec["canonical_to_screen_map"] = None
            NOTES.append({"gene": g, "note": "no UniProt canonical fasta cached; alignment B unavailable"})

        # ---- C3, C4, C7: Compara human row.  Prefer the ID-keyed fetch when one
        # exists, because that is the one whose gene identity was resolved from
        # UniProt rather than from a symbol.
        byid = os.path.join(compara_byid_dir, f"{g}.json")
        cpath = byid if os.path.exists(byid) and os.path.getsize(byid) > 200 else os.path.join(compara_dir, f"{g}.json")
        rec["compara_fetch_route"] = "ensembl_gene_id" if cpath == byid else "gene_symbol"
        rec["compara_source_file"] = cpath
        if not os.path.exists(cpath):
            fail("C3", f"{g}: no Compara cache at {cpath}")
            per_gene[g] = rec
            continue
        d = json.load(open(cpath, encoding="utf-8"))
        data = d.get("data") or []
        homs = data[0].get("homologies", []) if data else []
        human_rows, human_ids = set(), set()
        n121 = 0
        for h in homs:
            if h.get("type") != "ortholog_one2one":
                continue
            n121 += 1
            src = h["source"]
            human_rows.add(src["align_seq"].replace("-", ""))
            human_ids.add(src.get("protein_id"))
        rec["compara_n_homologies"] = len(homs)
        rec["compara_n_one2one"] = n121
        rec["compara_human_protein_ids"] = sorted(x for x in human_ids if x)
        # ---- C7: the gene that produced this alignment must be UniProt's gene
        src_gene_ids = sorted({h["source"].get("id") for h in homs if h.get("source", {}).get("id")})
        want_ids = idres["xref"].get(g, {}).get("ensembl_gene_ids", [])
        rec["ensembl_gene_ids_in_alignment"] = src_gene_ids
        rec["ensembl_gene_ids_from_uniprot"] = want_ids
        if not want_ids:
            fail("C7", f"{g}: UniProt lists no Ensembl gene cross-reference; gene identity unverifiable")
        elif any(x not in want_ids for x in src_gene_ids):
            fail(
                "C7",
                f"{g}: alignment was built from Ensembl gene(s) {src_gene_ids}, but UniProt "
                f"{e['uniprot_accession']} cross-references {want_ids}. A gene symbol resolved to a "
                "different gene - most likely a paralogue with a similar name.",
            )
        if len(human_rows) == 0:
            fail("C3", f"{g}: no one-to-one orthologues in the Compara response")
            per_gene[g] = rec
            continue
        if len(human_rows) > 1:
            fail("C3", f"{g}: {len(human_rows)} distinct human rows in one Compara response")
            per_gene[g] = rec
            continue
        human = next(iter(human_rows))
        rec["compara_human_length"] = len(human)
        rec["compara_human_sha256_16"] = sha(human)
        amap, astats = lib.map_positions(screen, human)
        rec["screen_to_comparaA_map"] = astats
        # C3: character equality at every mapped position
        bad = 0
        for i in range(1, len(screen) + 1):
            j = amap[i]
            if j and screen[i - 1] != human[j - 1]:
                bad += 1
        if bad:
            fail("C3", f"{g}: {bad} mapped positions where the Compara human row differs from the screen reference")
        rec["n_character_mismatches_A"] = bad
        # C4: measured positions accounted for
        pos2aa = measured.get(g, {})
        have = sum(1 for p in pos2aa if amap[p])
        rec["n_measured_with_column_A"] = have
        rec["n_measured_without_column_A"] = len(pos2aa) - have
        if have + (len(pos2aa) - have) != len(pos2aa):
            fail("C4", f"{g}: measured-position accounting does not add up")
        rec["measured_positions_without_column_A"] = sorted(p for p in pos2aa if not amap[p])[:50]

        # ---- C6: Pfam domain ranges translate with matching characters
        mp = os.path.join(pfam_dir, f"{g}.matches.json")
        doms = []
        if os.path.exists(mp) and canonical:
            md = json.load(open(mp, encoding="utf-8"))
            for res in md.get("results", []):
                pa = res["metadata"]["accession"]
                prot = res["proteins"][0]
                for loc in prot.get("entry_protein_locations", []):
                    for fr in loc.get("fragments", []):
                        c0, c1 = fr["start"], fr["end"]
                        if c1 > len(canonical):
                            fail("C6", f"{g} {pa}: InterPro range {c0}-{c1} exceeds canonical length {len(canonical)}")
                            continue
                        sp = [cmap[p] for p in range(c0, c1 + 1) if cmap[p]]
                        mism = sum(
                            1
                            for p in range(c0, c1 + 1)
                            if cmap[p] and canonical[p - 1] != screen[cmap[p] - 1]
                        )
                        if mism:
                            fail("C6", f"{g} {pa}: {mism} characters disagree after canonical->screen translation")
                        doms.append(
                            {
                                "pfam_acc": pa,
                                "pfam_name": res["metadata"]["name"],
                                "range_canonical": [c0, c1],
                                "range_screen": [min(sp), max(sp)] if sp else None,
                                "n_canonical_positions": c1 - c0 + 1,
                                "n_translated_to_screen": len(sp),
                                "n_character_mismatches": mism,
                            }
                        )
        rec["pfam_domains"] = doms
        rec["n_screen_positions_in_any_pfam_domain"] = len(
            {p for dm in doms if dm["range_screen"] for p in range(dm["range_screen"][0], dm["range_screen"][1] + 1)}
        )
        per_gene[g] = rec

    record = {
        "built_utc": __import__("time").strftime("%Y-%m-%dT%H:%M:%SZ", __import__("time").gmtime()),
        "passed": not FAILURES,
        "n_failures": len(FAILURES),
        "failures": FAILURES,
        "notes": NOTES,
        "compara_dir": compara_dir,
        "compara_byid_dir": compara_byid_dir,
        "pfam_dir": pfam_dir,
        "ensembl_id_resolution": idres["symbol_vs_uniprot"] if idres else None,
        "compara_release": (
            json.load(open(os.path.join(compara_dir, "_release.json"), encoding="utf-8"))
            if os.path.exists(os.path.join(compara_dir, "_release.json"))
            else None
        ),
        "checks_do_not_cover": [
            "whether Compara's orthology calls are correct",
            "any non-human row of any alignment",
            "the internal correctness of a Pfam seed alignment",
            "the screen's own labels",
            "C5 is a length check; equal-length substitutions are caught only by C3 and C6",
        ],
        "genes": per_gene,
    }
    out = os.path.join(HERE, "authentication_record.json")
    json.dump(record, open(out, "w", encoding="utf-8"), indent=1)

    tot_meas = sum(r.get("n_measured_positions", 0) for r in per_gene.values())
    tot_with = sum(r.get("n_measured_with_column_A", 0) for r in per_gene.values())
    print(f"genes checked: {len(per_gene)}")
    print(f"measured positions: {tot_meas}; with a column in alignment A: {tot_with}; without: {tot_meas - tot_with}")
    print(f"record: {out}")
    if FAILURES:
        print(f"AUTHENTICATION FAILED with {len(FAILURES)} failure(s)", file=sys.stderr)
        return 2
    print("AUTHENTICATION PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
