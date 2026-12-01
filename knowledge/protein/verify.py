#!/usr/bin/env python3
"""Verify the protein prior-knowledge files in this directory.

Runs offline. Checks, per gene file:
  1. declared length matches the shipped canonical sequence and its UniProt CRC64
  2. every domain/region/motif/annotation range lies inside 1..length and has start <= end
  3. domains + regions tile 1..length exactly: full coverage, no gaps, no overlaps
  4. a lookup of every position 1..length returns exactly one domain-or-region
  5. every critical_residue position is in range and its recorded wt matches the sequence
  6. every citation key resolves in the file's own `sources` map
  7. counts claims and distinct cited sources
and, for substitution_chemistry.json:
  8. BLOSUM62 is complete, symmetric and matches known anchors
  9. Grantham matrix is complete, symmetric, and its extremes are the published pairs
 10. every amino acid has a full property row and every property cites a source

Usage:  python3 verify.py          (run from anywhere; paths are resolved next to this file)
Exit status is 0 only if every check passes.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
AAS = list("ACDEFGHIKLMNPQRSTVWY")
EXPECTED = {  # independently stated lengths, cross-checked against UniProt
    "BRCA1": {"uniprot": "P38398", "length": 1863, "crc64": "89C6D83FF56312AF"},
    "BRCA2": {"uniprot": "P51587", "length": 3418, "crc64": "98A48F16848D2644"},
    "HNRNPU": {"uniprot": "Q00839", "length": 825, "crc64": "5D4EC4188436831F"},
    "KPNB1": {"uniprot": "Q14974", "length": 876, "crc64": "F3BB8B73E7E51639"},
    "SF3B1": {"uniprot": "O75533", "length": 1304, "crc64": "12F051757D2B9DEE"},
}
GENE_FILES = ["brca1.json", "brca2.json", "hnrnpu.json", "kpnb1.json", "sf3b1.json"]
# Per-residue side files: gene file -> (plddt file, rsa file or None)
SIDE = {
    "brca1.json": ("brca1_alphafold_plddt.json", None),
    "brca2.json": (None, None),
    "hnrnpu.json": ("hnrnpu_alphafold_plddt.json", "hnrnpu_rsa.json"),
    "kpnb1.json": ("kpnb1_alphafold_plddt.json", "kpnb1_rsa.json"),
    "sf3b1.json": ("sf3b1_alphafold_plddt.json", "sf3b1_rsa.json"),
}
FOLDS = ("structured", "disordered", "disorder_to_order", "partially_structured")
EVIDENCE = ("structural", "mutagenesis_biochem", "computed_from_PDB", "computed_from_sequence")
fails, checks = [], 0


def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        fails.append(msg)
    return cond


def crc64(s):
    """UniProt/SWISS-PROT CRC64 (ISO 3309, reflected, POLY64REV)."""
    poly, tab = 0xD800000000000000, []
    for b in range(256):
        c = b
        for _ in range(8):
            c = (c >> 1) ^ poly if c & 1 else c >> 1
        tab.append(c)
    crc = 0
    for ch in s.encode():
        crc = tab[(crc ^ ch) & 0xFF] ^ (crc >> 8)
    return f"{crc:016X}"


def read_fasta(path):
    return "".join(l.strip() for l in open(path) if not l.startswith((">", "sp|")))


def check_gene(fname):
    print("=" * 78)
    d = json.load(open(os.path.join(HERE, fname)))
    gene, L = d["gene"], d["length"]
    exp = EXPECTED[gene]
    print(f"{fname}: gene={gene} uniprot={d['uniprot']} length={L}")
    print(f"  isoform: {d['isoform']}")

    ok(d["uniprot"] == exp["uniprot"], f"{gene}: accession {d['uniprot']} != {exp['uniprot']}")
    ok(L == exp["length"], f"{gene}: declared length {L} != expected {exp['length']}")

    seq = read_fasta(os.path.join(HERE, "sequences", f"{d['uniprot']}.fasta"))
    ok(len(seq) == L, f"{gene}: shipped sequence is {len(seq)} aa, file declares {L}")
    got = crc64(seq)
    ok(got == exp["crc64"], f"{gene}: sequence CRC64 {got} != UniProt {exp['crc64']}")
    print(f"  sequence: {len(seq)} aa, CRC64 {got} (UniProt {exp['crc64']}) -> "
          f"{'MATCH' if got == exp['crc64'] else 'MISMATCH'}")

    # --- ranges in bounds
    elems = [("domain", x) for x in d["domains"]] + [("region", x) for x in d["regions"]]
    for kind, x in elems + [("motif", m) for m in d.get("motifs", [])] \
                 + [("annotation", a) for a in d.get("functional_annotations", [])]:
        nm = x.get("name", "?")
        ok(1 <= x["start"] <= L, f"{gene}: {kind} '{nm}' start {x['start']} outside 1..{L}")
        ok(1 <= x["end"] <= L, f"{gene}: {kind} '{nm}' end {x['end']} outside 1..{L}")
        ok(x["start"] <= x["end"], f"{gene}: {kind} '{nm}' has start > end")

    # --- tiling: coverage, gaps, overlaps
    cover = [0] * (L + 1)
    for kind, x in elems:
        for i in range(x["start"], x["end"] + 1):
            cover[i] += 1
    gaps = [i for i in range(1, L + 1) if cover[i] == 0]
    overl = [i for i in range(1, L + 1) if cover[i] > 1]
    ok(not gaps, f"{gene}: {len(gaps)} uncovered positions, first few {gaps[:10]}")
    ok(not overl, f"{gene}: {len(overl)} doubly covered positions, first few {overl[:10]}")
    tiled = sum(x["end"] - x["start"] + 1 for _, x in elems)
    ok(tiled == L, f"{gene}: tiled residues {tiled} != length {L}")
    print(f"  tiling: {len(d['domains'])} domains + {len(d['regions'])} regions = "
          f"{tiled} residues; gaps={len(gaps)} overlaps={len(overl)}")

    # --- lookup every position returns exactly one element
    bad = 0
    for i in range(1, L + 1):
        hits = [x for _, x in elems if x["start"] <= i <= x["end"]]
        if len(hits) != 1:
            bad += 1
    ok(bad == 0, f"{gene}: {bad} positions do not resolve to exactly one domain-or-region")
    print(f"  lookup: all {L} positions resolve to exactly one element -> "
          f"{'OK' if bad == 0 else f'{bad} BAD'}")

    # --- critical residues: position in range, wt matches sequence
    wtbad = []
    for c in d["critical_residues"]:
        p = c["position"]
        if not (1 <= p <= L):
            wtbad.append(f"{p} out of range")
        elif seq[p - 1] != c["wt"]:
            wtbad.append(f"{c['wt']}{p} but sequence has {seq[p-1]}")
    ok(not wtbad, f"{gene}: {len(wtbad)} critical-residue mismatches: {wtbad[:10]}")
    print(f"  critical_residues: {len(d['critical_residues'])} entries, "
          f"wild-type identity verified against the sequence -> "
          f"{'all OK' if not wtbad else f'{len(wtbad)} MISMATCH'}")
    dup = len(d["critical_residues"]) - len({c["position"] for c in d["critical_residues"]})
    ok(dup == 0, f"{gene}: {dup} duplicate critical-residue positions")

    # --- citations resolve
    src = d["sources"]
    claims = 0
    unres = set()
    for kind, x in [("domain", y) for y in d["domains"]] + [("region", y) for y in d["regions"]] \
                 + [("critical_residue", y) for y in d["critical_residues"]] \
                 + [("motif", y) for y in d.get("motifs", [])] \
                 + [("annotation", y) for y in d.get("functional_annotations", [])]:
        key = x.get("citation")
        claims += 1
        if key is None:
            unres.add(f"{kind} with no citation")
        elif key not in src:
            unres.add(key)
    ok(not unres, f"{gene}: unresolved citation keys: {sorted(unres)[:10]}")
    used = {x.get("citation") for x in d["domains"] + d["regions"] + d["critical_residues"]
            + d.get("motifs", []) + d.get("functional_annotations", [])}
    print(f"  citations: {claims} cited claims, {len(used)} distinct sources used, "
          f"{len(src)} declared; unresolved={len(unres)}")
    # Informational, not a failure: declared sources referenced only from `notes`
    # or from `why` prose rather than by a citation key.
    unkeyed = sorted(set(src) - used)
    print(f"  sources declared but not referenced by a citation key "
          f"(these back prose in notes/why): {len(unkeyed)}")
    if unkeyed:
        print(f"    {', '.join(unkeyed)}")

    sev = {}
    for c in d["critical_residues"]:
        sev[c["severity"]] = sev.get(c["severity"], 0) + 1
    print(f"  severity breakdown: {dict(sorted(sev.items()))}")
    roles = {}
    for c in d["critical_residues"]:
        roles[c["role"]] = roles.get(c["role"], 0) + 1
    print(f"  distinct critical-residue roles: {len(roles)}")
    ev = {}
    for c in d["critical_residues"]:
        ev[c["evidence_type"]] = ev.get(c["evidence_type"], 0) + 1
    print(f"  evidence types: {dict(sorted(ev.items()))}")
    for t in set(x.get("tolerance") for _, x in elems):
        ok(t in ("low", "medium", "high", "unknown"), f"{gene}: bad tolerance value {t!r}")
    for f in set(x.get("fold") for _, x in elems):
        ok(f in FOLDS, f"{gene}: bad fold value {f!r}")
    for e in set(c.get("evidence_type") for c in d["critical_residues"]):
        ok(e in EVIDENCE, f"{gene}: bad evidence_type {e!r}")

    # --- per-residue side files line up with the declared length
    pl, rs = SIDE.get(fname, (None, None))
    if pl:
        p = json.load(open(os.path.join(HERE, pl)))
        ok(isinstance(p, list) and len(p) == L,
           f"{gene}: {pl} has {len(p) if isinstance(p, list) else '?'} entries, expected {L}")
        ok(all(isinstance(x, (int, float)) and 0 <= x <= 100 for x in p),
           f"{gene}: {pl} has a value outside 0..100")
        print(f"  {pl}: {len(p)} per-residue pLDDT, mean {sum(p)/len(p):.1f}")
    if rs:
        r = json.load(open(os.path.join(HERE, rs)))
        keys = sorted(int(k) for k in r)
        ok(keys and 1 <= keys[0] and keys[-1] <= L,
           f"{gene}: {rs} has a position outside 1..{L}")
        ok(all(0 <= v <= 1.6 for v in r.values()), f"{gene}: {rs} has an RSA outside 0..1.6")
        print(f"  {rs}: {len(r)} per-residue RSA over {keys[0]}..{keys[-1]}, "
              f"{sum(1 for v in r.values() if v < 0.05)} at RSA<0.05")

    # --- every range that claims computed statistics must be self-consistent
    nstats = 0
    for _, x in elems:
        for key in ("alphafold",):
            if key in x and pl:
                p = json.load(open(os.path.join(HERE, pl)))
                v = p[x["start"] - 1:x["end"]]
                got = round(sum(v) / len(v), 1)
                ok(abs(got - x[key]["mean_plddt"]) <= 0.1,
                   f"{gene}: {x.get('name')} {key} mean_plddt {x[key]['mean_plddt']} != {got}")
                nstats += 1
    if nstats:
        print(f"  recomputed {nstats} per-range alphafold means from the shipped pLDDT -> OK")
    return claims, len(src)


def check_chem():
    print("=" * 78)
    d = json.load(open(os.path.join(HERE, "substitution_chemistry.json")))
    print("substitution_chemistry.json")
    b = d["blosum62"]["matrix"]
    ok(len(b) == 20 and all(len(v) == 20 for v in b.values()), "BLOSUM62 is not 20x20")
    ok(all(b[x][y] == b[y][x] for x in AAS for y in AAS), "BLOSUM62 is not symmetric")
    anchors = {("W", "W"): 11, ("C", "C"): 9, ("A", "A"): 4, ("I", "L"): 2,
               ("W", "C"): -2, ("D", "W"): -4, ("K", "R"): 2}
    bad = [(k, v, b[k[0]][k[1]]) for k, v in anchors.items() if b[k[0]][k[1]] != v]
    ok(not bad, f"BLOSUM62 anchor mismatches: {bad}")
    print(f"  blosum62: 20x20, symmetric, {len(anchors)} published anchors match")

    g = d["grantham_distance"]["matrix"]
    ok(len(g) == 20 and all(len(v) == 20 for v in g.values()), "Grantham is not 20x20")
    ok(all(g[x][y] == g[y][x] for x in AAS for y in AAS), "Grantham is not symmetric")
    offd = [(g[x][y], x, y) for x in AAS for y in AAS if x != y]
    lo, hi = min(offd), max(offd)
    ok(lo[0] == 5 and {lo[1], lo[2]} == {"I", "L"}, f"Grantham min is {lo}, expected 5 for Leu-Ile")
    ok(abs(hi[0] - 215) <= 1 and {hi[1], hi[2]} == {"C", "W"},
       f"Grantham max is {hi}, expected ~215 for Cys-Trp")
    print(f"  grantham: 20x20, symmetric, min {lo[0]} ({lo[1]}-{lo[2]}), "
          f"max {hi[0]} ({hi[1]}-{hi[2]}; published 215, recomputed, rounding)")

    p = d["properties"]["by_residue"]
    ok(set(p) == set(AAS), "properties missing residues")
    req = ["hydropathy_kd", "charge_ph7", "volume_A3", "helix_propensity_kcal_mol",
           "is_proline", "is_glycine"]
    missing = [(a, k) for a in AAS for k in req if k not in p[a]]
    ok(not missing, f"missing property fields: {missing[:10]}")
    nulls = [(a, k) for a in AAS for k in req if p[a][k] is None]
    print(f"  properties: 20 residues x {len(p['A'])} fields; required fields present; "
          f"deliberate nulls: {nulls}")
    ok(p["P"]["is_proline"] and p["G"]["is_glycine"], "proline/glycine flags wrong")
    ok(p["D"]["charge_ph7"] == -1 and p["K"]["charge_ph7"] == 1, "charges wrong")

    src = d["sources"]
    unres = {v for v in d["properties"]["field_sources"].values()
             if v not in src and " " not in v}
    ok(not unres, f"unresolved property source keys: {unres}")
    mech_unres = {m["source"] for m in d["damage_mechanisms"] if m["source"] not in src}
    ok(not mech_unres, f"unresolved mechanism source keys: {mech_unres}")
    print(f"  sources: {len(src)} declared; {len(d['damage_mechanisms'])} damage mechanisms, "
          f"all citing a declared source")
    return len(d["damage_mechanisms"]), len(src)


if __name__ == "__main__":
    tot_claims = 0
    allsrc = set()
    ngenes = 0
    for f in GENE_FILES:
        if not os.path.exists(os.path.join(HERE, f)):
            print("=" * 78)
            print(f"{f}: NOT PRESENT")
            fails.append(f"{f} is missing")
            continue
        c, s = check_gene(f)
        tot_claims += c
        ngenes += 1
        d = json.load(open(os.path.join(HERE, f)))
        allsrc |= set(d["sources"])
    mech, csrc = check_chem()
    d = json.load(open(os.path.join(HERE, "substitution_chemistry.json")))
    allsrc |= set(d["sources"])
    print("=" * 78)
    print(f"TOTAL: {tot_claims} cited claims across the {ngenes} gene files, "
          f"plus {mech} damage mechanisms")
    print(f"TOTAL: {len(allsrc)} distinct source entries across all files")
    print(f"{checks} assertions run, {len(fails)} failed")
    for m in fails:
        print("  FAIL:", m)
    sys.exit(1 if fails else 0)
