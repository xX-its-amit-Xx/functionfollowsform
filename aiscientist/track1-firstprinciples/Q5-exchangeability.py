"""Q5 unit 3 - the amino-acid exchangeability matrices, as ORDERED 380-entry quantities.

WHAT AN EXCHANGEABILITY MATRIX IS, in plain words. Take many pairs of related proteins from
different species, line them up, and count how often each amino acid sits opposite each other
amino acid. Divide by how often you would expect that pairing if the two columns were
independent. The logarithm of that ratio is the matrix entry. A positive entry means
evolution swaps those two amino acids more often than chance - they are interchangeable in
real proteins. A negative entry means lineages that tried the swap left fewer descendants.
That is why the matrix is evidence about fitness and not merely about chemistry.

THE PROBLEM THIS UNIT SOLVES, and it is the reason the unit exists at all. BLOSUM62 and PAM250
are SYMMETRIC: the file contains one number for the pair {D, K}, so they cannot distinguish
D->K from K->D. The deliverable is a prior over 380 ORDERED substitutions. A symmetric matrix
supplies only 190 numbers.

The fix is a time-reversible rate model, which is what WAG and LG are. Such a model stores a
symmetric 'exchangeability' s_ij AND a vector of equilibrium frequencies pi_i, and the
instantaneous rate is

    q_ij = s_ij * pi_j            (i != j)

which IS asymmetric, because pi_j differs from pi_i. The honest consequence, stated here and
repeated in the specification: under a reversible model ALL of the directional asymmetry comes
from how common the TARGET amino acid is overall, through pi_j. Nothing in these published
matrices knows that losing a buried tryptophan is worse than gaining one at the same site.
Direction-specific information has to come from the position's own alignment column, which is
why the prior is a per-position twenty-vector and not a matrix alone.

SOURCES, each with its read method:
  wag.dat, lg.dat, dayhoff.dat - fetched from the PAML source distribution
      (github.com/abacus-gene/paml, Ziheng Yang's own repository), read FULL including the
      notes section, which states 's_ij = s_ji' and gives the pi_i. Primary papers cited in
      the companion .md; the data file is the distribution of those papers' tables.
  BLOSUM62, PAM250 - the files bundled with Biopython 1.88 in
      Bio/Align/substitution_matrices/data, read FULL including their header comments, which
      record how each was produced ('Matrix made by matblas from blosum62.iij', 'Blocks
      Database = /data/blocks_5.0', 'Cluster Percentage: >= 62').

Run:
    python -P aiscientist/track1-firstprinciples/Q5-exchangeability.py

Writes (beside this file):
    Q5-exchangeability_380.csv     one row per ordered substitution
    Q5-exchangeability_meta.json   provenance, scaling, agreement and asymmetry measures
"""
from __future__ import annotations

import csv
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MATDIR = r"C:\Temp\ffff-track2\q5\mat"  # downloaded data, its own directory
PAML_ORDER = "ARNDCQEGHILKMFPSTWYV"

# Biopython's bundled copies of the NCBI matrix files.
try:
    from Bio.Align import substitution_matrices as _sm

    BIO_DATA = os.path.join(os.path.dirname(_sm.__file__), "data")
except Exception:  # pragma: no cover
    BIO_DATA = None


def read_paml(path: str) -> tuple[dict, list[float], list[str]]:
    """Parse a PAML .dat empirical model: lower-triangular symmetric exchangeabilities, then
    a blank line, then the 20 equilibrium frequencies. Returns (s[(a,b)], pi, header_notes).

    Measure note: the s_ij in these files are UNSCALED (the file says so); scaling is applied
    below and the scale factor is recorded, because a rate is only meaningful with its scale."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        raw = fh.read()
    lines = raw.splitlines()
    # Collect the leading run of purely numeric tokens: the first 190 are the lower triangle
    # (rows of length 1..19), the next 20 are pi. Stop at the first non-numeric line after
    # we have 210 numbers, so the notes section is never parsed as data.
    flat: list[float] = []
    for ln in lines:
        toks = ln.split()
        if not toks:
            continue
        try:
            vals = [float(t) for t in toks]
        except ValueError:
            if len(flat) >= 210:
                break
            continue
        flat.extend(vals)
        if len(flat) >= 210:
            break
    assert len(flat) >= 210, (path, len(flat))
    tri_flat, pi = flat[:190], flat[190:210]
    assert abs(sum(pi) - 1.0) < 1e-3, (path, sum(pi))
    s: dict[tuple[str, str], float] = {}
    k = 0
    for i in range(1, 20):
        for j in range(i):
            a, b = PAML_ORDER[i], PAML_ORDER[j]
            s[(a, b)] = tri_flat[k]
            s[(b, a)] = tri_flat[k]
            k += 1
    assert k == 190
    notes = [ln for ln in lines if ln.strip().startswith(("Citation", "Whelan", "Le ", "Dayhoff"))]
    return s, pi, notes


def read_ncbi_matrix(name: str) -> tuple[dict, list[str]]:
    """Parse an NCBI-format symmetric log-odds matrix (BLOSUM62, PAM250) from the Biopython
    data directory, keeping its '#' header comments as provenance."""
    path = os.path.join(BIO_DATA, name)
    comments, header, out = [], None, {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                comments.append(ln.rstrip())
                continue
            toks = ln.split()
            if not toks:
                continue
            if header is None:
                header = toks
                continue
            row, vals = toks[0], toks[1:]
            for col, v in zip(header, vals):
                out[(row, col)] = float(v)
    return out, comments


def main() -> None:
    aas = list(PAML_ORDER)
    pairs = [(a, b) for a in sorted(aas) for b in sorted(aas) if a != b]
    assert len(pairs) == 380

    models = {}
    for name, fn in (("wag", "wag.dat"), ("lg", "lg.dat"), ("dayhoff_paml", "dayhoff.dat")):
        path = os.path.join(MATDIR, fn)
        if not os.path.exists(path):
            print(f"MISSING {path} - run the curl step in Q5-DATA.md first")
            continue
        s, pi, notes = read_paml(path)
        # PAML scaling: one expected substitution per site per unit time.
        mu = sum(pi[i] * s[(aas[i], aas[j])] * pi[j] for i in range(20) for j in range(20) if i != j)
        models[name] = {
            "s": s,
            "pi": {a: pi[i] for i, a in enumerate(aas)},
            "scale_mu": mu,
            "notes": notes,
            "source_file": path,
        }

    ncbi = {}
    if BIO_DATA:
        for name in ("BLOSUM62", "PAM250"):
            m, c = read_ncbi_matrix(name)
            ncbi[name] = {"m": m, "comments": c, "source_file": os.path.join(BIO_DATA, name)}

    rows = []
    for a, b in pairs:
        rec = {"ref_aa": a, "alt_aa": b}
        for name, mod in models.items():
            s_ab = mod["s"][(a, b)]
            pi_b = mod["pi"][b]
            q_ab = s_ab * pi_b / mod["scale_mu"]
            rec[f"{name}_s_symmetric"] = round(s_ab, 6)
            rec[f"{name}_pi_alt"] = round(pi_b, 6)
            rec[f"{name}_q_ordered"] = round(q_ab, 8)
            # A zero exchangeability is a ZERO COUNT in that model's training alignments, not
            # a forbidden substitution. Dayhoff's 1978 matrix has several, because the 1978
            # dataset was small. The log-odds is therefore undefined, not minus infinity, and
            # it is written as empty rather than as a large negative number.
            rec[f"{name}_log2_q_over_pi_alt"] = (
                round(math.log2(q_ab / pi_b), 6) if q_ab > 0 else ""
            )
            # P(alt | ref, one substitution happened) - the conditional used as the
            # pseudocount source in the prior (PSI-BLAST-style target frequencies).
            denom = sum(
                mod["s"][(a, z)] * mod["pi"][z] for z in aas if z != a
            )
            rec[f"{name}_p_alt_given_ref"] = round(s_ab * pi_b / denom, 8)
        for name, blk in ncbi.items():
            v = blk["m"].get((a, b))
            rec[f"{name.lower()}_symmetric"] = v
        rows.append(rec)

    out_csv = os.path.join(HERE, "Q5-exchangeability_380.csv")
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # --- measures of agreement and of asymmetry -------------------------------------------
    def spearman(xs, ys):
        def rank(v):
            order = sorted(range(len(v)), key=lambda i: v[i])
            r = [0.0] * len(v)
            i = 0
            while i < len(order):
                j = i
                while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                    j += 1
                avg = (i + j) / 2 + 1
                for k in range(i, j + 1):
                    r[order[k]] = avg
                i = j + 1
            return r

        rx, ry = rank(xs), rank(ys)
        n = len(xs)
        mx, my = sum(rx) / n, sum(ry) / n
        num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
        den = math.sqrt(sum((rx[i] - mx) ** 2 for i in range(n)) * sum((ry[i] - my) ** 2 for i in range(n)))
        return round(num / den, 4) if den else None

    cols = [c for c in rows[0] if c.endswith(("_q_ordered", "_symmetric")) and c != "ref_aa"]
    agreement = {}
    for i, c1 in enumerate(cols):
        for c2 in cols[i + 1:]:
            xs = [r[c1] for r in rows if r.get(c1) is not None and r.get(c2) is not None]
            ys = [r[c2] for r in rows if r.get(c1) is not None and r.get(c2) is not None]
            if len(xs) > 100:
                agreement[f"{c1} vs {c2}"] = spearman(xs, ys)

    asym = []
    if "lg" in models:
        pi = models["lg"]["pi"]
        for a, b in pairs:
            if a < b:
                asym.append((abs(math.log2(pi[b] / pi[a])), f"{a}<->{b}"))
        asym.sort(reverse=True)

    meta = {
        "_what_this_is": (
            "Published amino-acid exchangeability, expressed as ordered 380-entry quantities. "
            "q_ordered = s_ij * pi_j / scale, the instantaneous rate of a reversible model."
        ),
        "_measure": {
            "n_ordered_substitutions": len(pairs),
            "n_independent_numbers_in_a_symmetric_matrix": 190,
            "scaling": (
                "q divided by mu = sum_i sum_{j!=i} pi_i s_ij pi_j, so one expected "
                "substitution per site per unit time (the PAML convention)"
            ),
            "read_method": {
                "paml_dat_files": "FULL - whole file including the notes section",
                "ncbi_matrix_files": "FULL - whole file including the # header comments",
                "primary_papers": "ABSTRACT via PubMed metadata; see Q5-DATA.md for citations",
            },
        },
        "models": {
            k: {
                "source_file": v["source_file"],
                "scale_mu": round(v["scale_mu"], 8),
                "pi": {a: round(p, 6) for a, p in v["pi"].items()},
                "citation_lines_in_file": v["notes"][:6],
            }
            for k, v in models.items()
        },
        "ncbi_matrices": {
            k: {"source_file": v["source_file"], "header_comments": v["comments"]}
            for k, v in ncbi.items()
        },
        "zero_entries_per_model": {
            k: {
                "n_ordered_pairs_with_zero_rate": sum(
                    1 for r in rows if r.get(f"{k}_q_ordered") == 0
                ),
                "measure": (
                    "a zero is a zero COUNT in that model's training alignments, i.e. a "
                    "property of its sample size, not a forbidden substitution"
                ),
                "examples": sorted(
                    f"{r['ref_aa']}->{r['alt_aa']}"
                    for r in rows
                    if r.get(f"{k}_q_ordered") == 0
                )[:12],
            }
            for k in models
        },
        "agreement_spearman_over_380": agreement,
        "agreement_caveat": (
            "High agreement is NOT corroboration. Every matrix here is a count of observed "
            "substitutions in alignments of homologous proteins; BLOSUM62 counts blocks of "
            "aligned segments, WAG and LG fit a rate model to protein families, Dayhoff "
            "counted closely related pairs. They share the data TYPE and largely the same "
            "sequence databases, so they are one witness measured several ways, not several "
            "witnesses. Treat the spread between them as a lower bound on uncertainty."
        ),
        "directional_asymmetry": {
            "where_it_comes_from": (
                "entirely from pi_j. log2(q_ij / q_ji) = log2(pi_j / pi_i) exactly, for every "
                "reversible model. So these matrices order a substitution and its reverse only "
                "by how common the target amino acid is."
            ),
            "largest_asymmetries_lg_log2_ratio": [
                {"pair": p, "abs_log2_ratio": round(v, 3)} for v, p in asym[:8]
            ],
            "median_abs_log2_ratio_lg": round(
                sorted(v for v, _ in asym)[len(asym) // 2], 3
            )
            if asym
            else None,
        },
    }
    out_json = os.path.join(HERE, "Q5-exchangeability_meta.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)

    print("models parsed:", sorted(models), "| ncbi:", sorted(ncbi))
    print("scale mu:", {k: round(v["scale_mu"], 5) for k, v in models.items()})
    print("\nagreement (Spearman over the 380 ordered entries):")
    for k, v in sorted(agreement.items(), key=lambda kv: -(kv[1] or 0)):
        print(f"  {v:+.4f}  {k}")
    print("\nlargest directional asymmetries (LG, |log2 pi_j/pi_i|):")
    for v, p in asym[:6]:
        print(f"  {v:.3f}  {p}")
    print("\nwrote", out_csv)
    print("wrote", out_json)


if __name__ == "__main__":
    main()
