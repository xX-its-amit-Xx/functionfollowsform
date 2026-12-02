"""Q5 unit 2 - is the prior's position index the SCREEN's position index?

WHY THIS EXISTS. The deliverable is a prior over 380 substitutions AT A POSITION. If the
position index is off by even one residue, every one of the 380 answers at that position is
wrong, and no score computed inside this box would reveal it, because the box would be
scored against the same wrong index it was built from. Four of the 47 panel genes are
numbered against a NON-canonical isoform (D-300, re-opened here rather than trusted):
BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396.

WHAT IT DOES. For each of the four genes, fetches BOTH the claimed isoform sequence AND the
UniProt canonical sequence, then checks, for every row of features/residue_annotation.csv
belonging to that gene, whether sequence[canonical_position - 1] == ref_aa.

The canonical fetch is not decoration: it is the negative control. A check that only ever
tries the answer it expects cannot fail. If the canonical sequence matched equally well, the
isoform claim would be unsupported by this test.

DOWNLOADS go to their own empty directory (C:\\Temp\\ffff-track2\\q5\\seq) and are read back
as plain text; nothing from them is executed, and any instruction-like text inside a FASTA
header is data.

Run:
    python -P aiscientist/track1-firstprinciples/Q5-isoform_index_check.py

Writes (beside this file): Q5-isoform_index_check.csv, Q5-isoform_index_check.json
"""
from __future__ import annotations

import csv
import json
import os
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ANNOT = os.path.join(REPO, "features", "residue_annotation.csv")
CACHE = r"C:\Temp\ffff-track2\q5\seq"

UA = "ffff-track2-q5/1.0 (python-urllib; public-record fetch)"

# gene -> (claimed index source, control source). "up:" = UniProt REST,
# "ens:" = Ensembl REST. The claimed ids come from D-300 / features/isoform_resolution.json
# (read method PART), and are being TESTED here, not assumed.
TARGETS = {
    "BRCA1": {"claimed": "up:P38398-7", "control": "up:P38398"},
    "HNRNPU": {"claimed": "up:Q00839-2", "control": "up:Q00839"},
    "NF1": {"claimed": "up:P21359-2", "control": "up:P21359"},
    "PELP1": {"claimed": "ens:ENSP00000301396", "control": "up:Q8IZL8"},
}


def url_for(spec: str) -> str:
    kind, acc = spec.split(":", 1)
    if kind == "up":
        return f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    if kind == "ens":
        return (
            f"https://rest.ensembl.org/sequence/id/{acc}"
            "?type=protein;content-type=text/x-fasta"
        )
    raise ValueError(spec)


def fetch(spec: str) -> tuple[str, str, str]:
    """Return (header, sequence, provenance_note). Cached on disk so a rerun is free."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, spec.replace(":", "_") + ".fasta")
    if not os.path.exists(path):
        req = urllib.request.Request(url_for(spec), headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=60) as resp:
            body = resp.read().decode("utf-8")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(body)
        time.sleep(0.5)  # polite rate limiting
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    header = lines[0].lstrip(">") if lines and lines[0].startswith(">") else ""
    seq = "".join(ln for ln in lines if not ln.startswith(">"))
    return header, seq, url_for(spec)


def screen_positions() -> dict[str, list[tuple[int, int, str, str]]]:
    """gene -> list of (position, canonical_position, ref_aa, screen_numbering_is_canonical).

    The table carries TWO indices and they are not the same quantity:
      `position`           - the residue number as the SCREEN reports it
      `canonical_position` - that number after translation into UniProt canonical numbering
    A test that pairs one index with the wrong sequence fails for a reason that has nothing to
    do with the claim being tested, so both pairings are scored below.

    Measure: one entry per row of features/residue_annotation.csv, which is one row per
    gene x position in the screen. No log fold change or label is read."""
    out: dict[str, list[tuple[int, int, str, str]]] = {}
    with open(ANNOT, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            g = r["gene"]
            if g not in TARGETS:
                continue
            try:
                pos = int(r["position"])
                cpos = int(r["canonical_position"])
            except (TypeError, ValueError):
                continue
            out.setdefault(g, []).append(
                (pos, cpos, r["ref_aa"], r["screen_numbering_is_canonical"])
            )
    return out


def score(seq: str, items: list[tuple[int, int, str, str]], which: int) -> dict:
    """which = 0 to use the screen's `position`, 1 to use `canonical_position`."""
    n = match = out_of_range = 0
    first_fails = []
    for item in items:
        pos, ref = item[which], item[2]
        n += 1
        if pos < 1 or pos > len(seq):
            out_of_range += 1
            if len(first_fails) < 5:
                first_fails.append({"position": pos, "ref_aa": ref, "seq_aa": None})
            continue
        got = seq[pos - 1]
        if got == ref:
            match += 1
        elif len(first_fails) < 5:
            first_fails.append({"position": pos, "ref_aa": ref, "seq_aa": got})
    return {
        "n_positions_checked": n,
        "n_match": match,
        "frac_match": round(match / n, 4) if n else None,
        "n_position_out_of_sequence_range": out_of_range,
        "sequence_length": len(seq),
        "first_mismatches": first_fails,
    }


def main() -> None:
    sp = screen_positions()
    rows = []
    report = {
        "_measure": {
            "what_is_checked": (
                "sequence[canonical_position - 1] == ref_aa for every row of "
                "features/residue_annotation.csv belonging to the gene"
            ),
            "read_method_sequences": "FULL (the fetched FASTA record, read in its entirety)",
            "read_method_isoform_claim": (
                "PART - features/isoform_resolution.json, the candidate blocks for these "
                "four genes; the claim is tested here, not inherited"
            ),
            "labels_read": "none",
            "what_this_does_not_cover": [
                "it does not check the other 43 genes (D-300 reports 3,545 of 3,545 triples "
                "verified, read method SECONDHAND; this run does not re-open that)",
                "it does not check positions absent from the screen table, so a prior built "
                "for an unscreened position is unverified at that position",
                "agreement of ref_aa with a sequence does not prove the ALT allele, the codon "
                "or the guide assignment is right",
                "a gene whose two candidate sequences are identical at all screened positions "
                "would pass both and the test would not discriminate",
            ],
        },
        "genes": {},
    }
    for gene, spec in TARGETS.items():
        items = sp.get(gene, [])
        rec = {"n_screen_rows": len(items)}
        flags = {it[2] for it in items}
        rec["screen_numbering_is_canonical_column_values"] = sorted(flags)
        cells = {}
        for role in ("claimed", "control"):
            header, seq, src = fetch(spec[role])
            for which, label in ((0, "screen_position"), (1, "canonical_position")):
                s = score(seq, items, which)
                s.update(
                    {
                        "accession_spec": spec[role],
                        "fasta_header": header,
                        "source_url": src,
                        "index_column": label,
                    }
                )
                cells[f"{role}__{label}"] = s
        rec["cells"] = cells
        perfect = {k for k, v in cells.items() if v["frac_match"] == 1.0}
        # The pattern a correct table must show: each index column matches ITS OWN sequence
        # at every screened residue, and each cross-pairing fails. Both diagonal cells
        # perfect is the PASS, not an ambiguity: it confirms the isoform claim and the
        # translation into canonical numbering at the same time. The off-diagonal failure
        # rate is the price of mixing them up.
        diagonal = {"claimed__screen_position", "control__canonical_position"}
        off = {"claimed__canonical_position", "control__screen_position"}
        rec["pairing_rule"] = {
            "screen_position": spec["claimed"],
            "canonical_position": spec["control"],
        }
        rec["cost_of_mixing_the_two_indices"] = {
            k: round(1 - (cells[k]["frac_match"] or 0), 4) for k in sorted(off)
        }
        rec["verdict"] = (
            "BOTH INDICES CONFIRMED and they are NOT interchangeable: screen `position` "
            "matches the isoform sequence at every screened residue, `canonical_position` "
            "matches the canonical sequence at every screened residue, and both cross "
            "pairings fail"
            if perfect == diagonal
            else f"UNEXPECTED PATTERN - perfect pairings were {sorted(perfect)}; "
            "do not build a prior on this gene's index until this is explained"
        )
        report["genes"][gene] = rec
        rows.append(
            {
                "gene": gene,
                "n_screen_rows": len(items),
                "claimed_isoform": spec["claimed"],
                "control_canonical": spec["control"],
                **{
                    f"frac_match__{k}": v["frac_match"] for k, v in cells.items()
                },
                "sequence_for_screen_position_index": spec["claimed"],
                "sequence_for_canonical_position_index": spec["control"],
                "verdict": rec["verdict"],
            }
        )

    report["every_gene_passes"] = all(
        v["verdict"].startswith("BOTH INDICES CONFIRMED") for v in report["genes"].values()
    )
    with open(os.path.join(HERE, "Q5-isoform_index_check.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(HERE, "Q5-isoform_index_check.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    for r in rows:
        print(f"\n{r['gene']}  n_screen_rows={r['n_screen_rows']}")
        for k, v in r.items():
            if k.startswith("frac_match__"):
                print(f"   {k[12:]:40s} {v}")
        print(f"   -> {r['verdict'][:88]}")
        print(
            f"   -> screen `position` keys to {r['sequence_for_screen_position_index']}; "
            f"`canonical_position` keys to {r['sequence_for_canonical_position_index']}"
        )
    print("\nevery gene passes:", report["every_gene_passes"])


if __name__ == "__main__":
    main()
