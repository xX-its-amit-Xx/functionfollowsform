"""Re-fetch the four AAindex entries, parse them mechanically, verify against the values hard-coded
in q3_rule.py, and emit Q3-propensity_table.csv. A typo in a transcription is invisible otherwise.

Usage: python -P q3_build_table.py <outdir>
"""
import csv, html, os, re, sys, urllib.request

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
ORDER1 = "ARNDCQEGHI"
ORDER2 = "LKMFPSTWYV"

ENTRIES = {
    "ONEK900102": dict(
        scale="helix", quantity="delta delta G of helix formation",
        units="kcal/mol", reference_residue="Gly = 0.00",
        sign_convention="more negative = more helix-stabilising",
        primary_authors="O'Neil KT, DeGrado WF",
        primary_citation="Science 250:646-651 (1990)",
        primary_doi="10.1126/science.2237415", primary_pmid="2237415",
        measurement_type="experimental",
        host_system=("designed peptide that forms a non-covalent alpha-helical dimer (coiled coil) in "
                     "equilibrium with a random-coil monomer; one solvent-exposed guest site "
                     "surrounded by small neutral side chains; aqueous solution"),
        read_method_numbers="SECONDHAND (AAindex entry ONEK900102, read FULL)",
        read_method_primary="ABSTRACT (PubMed record; Science 1990 full text NOT-OPENED, paywall)"),
    "KIMC930101": dict(
        scale="sheet", quantity="thermodynamic beta-sheet propensity",
        units="kcal/mol", reference_residue="Gly = 0.00",
        sign_convention="more negative = more sheet-favouring",
        primary_authors="Kim CA, Berg JM",
        primary_citation="Nature 362:267-270 (1993)",
        primary_doi="10.1038/362267a0", primary_pmid="8459852",
        measurement_type="experimental",
        host_system=("zinc-finger host peptide, unfolded without metal and folded with it; guest site at "
                     "a solvent-exposed position in an antiparallel beta-sheet; folding free energy "
                     "inferred from a competitive cobalt(II)-binding assay; aqueous solution"),
        read_method_numbers="SECONDHAND (AAindex entry KIMC930101, read FULL)",
        read_method_primary="ABSTRACT (PubMed record; Nature 1993 full text NOT-OPENED, paywall)"),
    "KOEP990101": dict(
        scale="helix", quantity="alpha-helix propensity from designed sequences",
        units="arbitrary (paper's energy units)", reference_residue="not Gly-referenced; Pro absent",
        sign_convention="more negative = more helix-favouring",
        primary_authors="Koehl P, Levitt M",
        primary_citation="Proc Natl Acad Sci USA 96:12524-12529 (1999)",
        primary_doi="10.1073/pnas.96.22.12524", primary_pmid="10535955",
        measurement_type="COMPUTED (structure-based, not an experiment)",
        host_system="none; derived computationally from designed sequences for known structures",
        read_method_numbers="SECONDHAND (AAindex entry KOEP990101, read FULL)",
        read_method_primary="NOT-OPENED"),
    "KOEP990102": dict(
        scale="sheet", quantity="beta-sheet propensity from designed sequences",
        units="arbitrary (paper's energy units)", reference_residue="not Gly-referenced; Pro absent",
        sign_convention="more negative = more sheet-favouring",
        primary_authors="Koehl P, Levitt M",
        primary_citation="Proc Natl Acad Sci USA 96:12524-12529 (1999)",
        primary_doi="10.1073/pnas.96.22.12524", primary_pmid="10535955",
        measurement_type="COMPUTED (structure-based, not an experiment)",
        host_system="none; derived computationally from designed sequences for known structures",
        read_method_numbers="SECONDHAND (AAindex entry KOEP990102, read FULL)",
        read_method_primary="NOT-OPENED"),
}

EXPECT = {
    "ONEK900102": {"A": -0.77, "R": -0.68, "N": -0.07, "D": -0.15, "C": -0.23, "Q": -0.33,
                   "E": -0.27, "G": 0.00, "H": -0.06, "I": -0.23, "L": -0.62, "K": -0.65,
                   "M": -0.50, "F": -0.41, "P": 3.00, "S": -0.35, "T": -0.11, "W": -0.45,
                   "Y": -0.17, "V": -0.14},
    "KIMC930101": {"A": -0.35, "R": -0.44, "N": -0.38, "D": -0.41, "C": -0.47, "Q": -0.40,
                   "E": -0.41, "G": 0.00, "H": -0.46, "I": -0.56, "L": -0.48, "K": -0.41,
                   "M": -0.46, "F": -0.55, "P": -0.23, "S": -0.39, "T": -0.48, "W": -0.48,
                   "Y": -0.50, "V": -0.53},
    "KOEP990101": {"A": -0.04, "R": -0.30, "N": 0.25, "D": 0.27, "C": 0.57, "Q": -0.02,
                   "E": -0.33, "G": 1.24, "H": -0.11, "I": -0.26, "L": -0.38, "K": -0.18,
                   "M": -0.09, "F": -0.01, "P": None, "S": 0.15, "T": 0.39, "W": 0.21,
                   "Y": 0.05, "V": -0.06},
    "KOEP990102": {"A": -0.12, "R": 0.34, "N": 1.05, "D": 1.12, "C": -0.63, "Q": 1.67,
                   "E": 0.91, "G": 0.76, "H": 1.34, "I": -0.77, "L": 0.15, "K": 0.29,
                   "M": -0.71, "F": -0.67, "P": None, "S": 1.45, "T": -0.70, "W": -0.14,
                   "Y": -0.49, "V": -0.70},
}


def parse(acc):
    url = f"https://www.genome.jp/dbget-bin/www_bget?aaindex:{acc}"
    cache = os.path.join(OUT, f"aaindex_{acc}.txt")
    if os.path.exists(cache):
        txt = open(cache, encoding="utf-8").read()
    else:
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        raw = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", "replace")
        m = re.search(r"<pre>(.*?)</pre>", raw, re.S)
        txt = html.unescape(re.sub(r"<[^>]+>", "", m.group(1)))
        open(cache, "w", encoding="utf-8").write(txt)
    lines = txt.split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("I "))
    r1 = lines[i + 1].split()
    r2 = lines[i + 2].split()
    vals = {}
    for aa, v in list(zip(ORDER1, r1)) + list(zip(ORDER2, r2)):
        vals[aa] = None if v.upper() == "NA" else float(v.rstrip("."))
    desc = next(l[2:].strip() for l in lines if l.startswith("D "))
    # The AAindex J line for KOEP990101/2 says "(Pro missing)" / "(Pro!)" and the data field
    # carries a bare "0." placeholder in the proline slot. A placeholder is not a measurement:
    # read it as absent, or proline silently acquires a propensity of exactly zero.
    jline = " ".join(l for l in lines if l.startswith("J "))
    if "Pro missing" in jline or "Pro!" in jline:
        vals["P"] = None
    return vals, desc, url


rowsout = []
problems = []
for acc, meta in ENTRIES.items():
    vals, desc, url = parse(acc)
    for aa in ORDER1 + ORDER2:
        got, exp = vals[aa], EXPECT[acc][aa]
        if (got is None) != (exp is None) or (got is not None and abs(got - exp) > 1e-9):
            problems.append(f"{acc} {aa}: parsed {got} but q3_rule.py used {exp}")
        rowsout.append({
            "amino_acid_1letter": aa, "scale": meta["scale"], "quantity": meta["quantity"],
            "value": "" if got is None else f"{got:.2f}", "units": meta["units"],
            "reference_residue": meta["reference_residue"],
            "sign_convention": meta["sign_convention"],
            "measurement_type": meta["measurement_type"],
            "host_system": meta["host_system"],
            "primary_authors": meta["primary_authors"],
            "primary_citation": meta["primary_citation"],
            "primary_doi": meta["primary_doi"], "primary_pmid": meta["primary_pmid"],
            "numeric_source": f"AAindex {acc}",
            "numeric_source_url": url,
            "read_method_numbers": meta["read_method_numbers"],
            "read_method_primary_paper": meta["read_method_primary"],
            "beta_branched": "yes" if aa in "IVT" else "no",
        })

with open(os.path.join(OUT, "Q3-propensity_table.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rowsout[0]))
    w.writeheader()
    w.writerows(rowsout)

print("rows", len(rowsout), "scales", len(ENTRIES))
print("TRANSCRIPTION CHECK:", "ALL 80 VALUES MATCH" if not problems else problems)
