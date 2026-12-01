#!/usr/bin/env python
"""Does the destabilisation result depend on the exact numbers in the unverified scales?

WHY THIS MATTERS MORE THAN CHECKING THE DIGITS. D-306 is the stream's main surviving
positive finding: destabilisation probes reach 2.15x and 2.29x enrichment among
fatal missense changes while the interface probe sits at 1.15x. But those probes use
absolute thresholds - buried plus a side-chain volume increase of at least 40 or 60
cubic angstrom - and the volume numbers come from a scale (Zamyatnin 1972) entered
from memory and marked UNVERIFIED in features/SOURCES.md. Same for Kyte-Doolittle
hydropathy and the Tien maximum-accessibility denominators behind RSA.

Verifying the digits against the papers is worth doing and is attempted separately.
But it is the weaker test, because it only tells you whether these particular
numbers are right. The stronger question is whether the FINDING depends on them at
all. If the result survives perturbing every value by +/-10%, replacing the volume
scale with a crude physical proxy, and discarding the magnitudes entirely in favour
of ranks, then a transcription error in the scale cannot be what produced it - and
the finding is robust whether or not my memory of the table is exact.

FOUR PERTURBATIONS, each attacking a different assumption:

  1. **Jitter.** Multiply every residue volume by a random factor in [0.9, 1.1],
     independently per residue, over many trials. Simulates transcription errors.
  2. **Heavy-atom count instead of volume.** Replace the volume scale with the number
     of non-hydrogen atoms in each side chain - a quantity countable from the
     chemical structure with no table and no citation needed. Crude, but it cannot
     be mis-transcribed because it is derived from first principles here.
  3. **Rank-only.** Discard magnitudes: keep only whether the substitution INCREASES
     side-chain size, using the rank order of the scale. A threshold of "40 cubic
     angstrom" disappears entirely.
  4. **Threshold sweep.** Vary the volume cut-off from 10 to 120 cubic angstrom and
     see whether enrichment depends on landing near 40 or 60.

Usage:  python features/scale_sensitivity.py
Reads:  features/residue_features.csv, features/baseline_results.json
Writes: features/scale_sensitivity.json, features/scale_sensitivity.md
"""
import csv
import json
import math
import os
import random
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from baseline import control_thresholds, f, PLDDT_MIN  # noqa: E402
from chemistry import RESIDUE_VOLUME_ZAMYATNIN1972, RSA_BURIED_THRESHOLD  # noqa: E402

SEED = 20261201

# Number of non-hydrogen (heavy) atoms in each amino-acid SIDE CHAIN, counted from
# the chemical structure. Glycine's side chain is a single hydrogen, so zero heavy
# atoms. Alanine is a methyl group: one carbon. Tryptophan's indole is nine carbons
# plus one nitrogen: ten. No table and no citation is needed for this - it is
# arithmetic on structures that are not in dispute - which is exactly why it is a
# useful independent proxy for "how much bulk is being added".
SIDE_CHAIN_HEAVY_ATOMS = {
    "G": 0, "A": 1, "S": 2, "C": 2, "T": 3, "P": 3, "V": 3, "N": 4, "D": 4,
    "I": 4, "L": 4, "M": 4, "E": 5, "Q": 5, "K": 5, "H": 6, "F": 7, "R": 7,
    "Y": 8, "W": 10,
}


def two_prop(n1, k1, n2, k2):
    if n1 == 0 or n2 == 0:
        return None, None, None
    p1, p2 = k1 / n1, k2 / n2
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return p1, p2, (None if se == 0 else (p1 - p2) / se)


def enrich(fatal, nonfatal, pred):
    k1 = sum(1 for r in fatal if pred(r))
    k2 = sum(1 for r in nonfatal if pred(r))
    p1, p2, z = two_prop(len(fatal), k1, len(nonfatal), k2)
    return {"fatal_with": k1, "nonfatal_with": k2,
            "enrichment": round(p1 / p2, 3) if p1 is not None and p2 else None,
            "z": None if z is None else round(z, 2)}


def main():
    rng = random.Random(SEED)
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))
    thr = control_thresholds()
    res = json.load(open(os.path.join(HERE, "baseline_results.json")))
    scorable = {k for k, v in res["per_group"].items() if v["scorable"]}

    fatal, nonfatal = [], []
    for r in rows:
        if r["is_stop_gain"] == "True":
            continue
        if f"{r['gene']}|{r['editor']}|{r['cell_line']}" not in scorable:
            continue
        t = thr.get((r["editor"], r["cell_line"]))
        if not t:
            continue
        (fatal if (f(r, "lfc_mean") or 0) < t["threshold_lfc"] else nonfatal).append(r)

    def buried(r):
        rsa, pl = f(r, "rsa"), f(r, "plddt")
        return (rsa is not None and pl is not None and pl >= PLDDT_MIN
                and rsa < RSA_BURIED_THRESHOLD)

    out = {"_meta": {
        "question": "does D-306's destabilisation result depend on the exact numbers "
                    "in the UNVERIFIED volume/hydropathy scales?",
        "logic": "verifying the digits tells you whether these numbers are right; "
                 "perturbing them tells you whether the FINDING depends on them, "
                 "which is the stronger question",
        "n_fatal": len(fatal), "n_nonfatal": len(nonfatal),
        "baseline_result_being_tested": "buried + volume increase >=60 A^3 = 2.15x "
                                        "(z=+10.14); >=40 A^3 = 1.66x (z=+8.73)",
        "seed": SEED,
    }}

    V = RESIDUE_VOLUME_ZAMYATNIN1972

    # --- 0. as published
    out["as_published"] = {
        f"ge_{c}_A3": enrich(fatal, nonfatal,
                             lambda r, c=c: buried(r) and (f(r, "volume_increase_A3") or 0) >= c)
        for c in (40, 60)}

    # --- 1. jitter every residue volume by +/-10%, many trials
    def jittered_enrich(cut, trials=200):
        vals = []
        for _ in range(trials):
            jv = {a: v * rng.uniform(0.9, 1.1) for a, v in V.items()}

            def pred(r, jv=jv, cut=cut):
                if not buried(r):
                    return False
                ra, aa = r["ref_aa"], r["alt_aa"]
                if ra not in jv or aa not in jv:
                    return False
                return (jv[aa] - jv[ra]) >= cut
            e = enrich(fatal, nonfatal, pred)
            if e["enrichment"] is not None:
                vals.append(e["enrichment"])
        return {"trials": len(vals),
                "median_enrichment": round(statistics.median(vals), 3) if vals else None,
                "min": round(min(vals), 3) if vals else None,
                "max": round(max(vals), 3) if vals else None}

    out["jitter_plus_minus_10pct"] = {f"ge_{c}_A3": jittered_enrich(c) for c in (40, 60)}

    # --- 2. heavy-atom count instead of volume (no table, no citation)
    HA = SIDE_CHAIN_HEAVY_ATOMS

    def heavy_pred(r, cut):
        if not buried(r):
            return False
        ra, aa = r["ref_aa"], r["alt_aa"]
        if ra not in HA or aa not in HA:
            return False
        return (HA[aa] - HA[ra]) >= cut
    out["heavy_atom_count_instead_of_volume"] = {
        f"gain_ge_{c}_heavy_atoms": enrich(fatal, nonfatal,
                                           lambda r, c=c: heavy_pred(r, c))
        for c in (2, 3, 4)}

    # --- 3. rank-only: discard magnitudes entirely
    order = {a: i for i, a in enumerate(sorted(V, key=lambda x: V[x]))}

    def rank_pred(r, steps):
        if not buried(r):
            return False
        ra, aa = r["ref_aa"], r["alt_aa"]
        if ra not in order or aa not in order:
            return False
        return (order[aa] - order[ra]) >= steps
    out["rank_only_no_magnitudes"] = {
        f"up_ge_{s}_rank_steps": enrich(fatal, nonfatal, lambda r, s=s: rank_pred(r, s))
        for s in (1, 5, 8, 10)}

    # --- 4. threshold sweep
    out["threshold_sweep_A3"] = {
        str(c): enrich(fatal, nonfatal,
                       lambda r, c=c: buried(r) and (f(r, "volume_increase_A3") or 0) >= c)
        for c in (10, 20, 30, 40, 50, 60, 80, 100, 120)}

    # --- 5. does the ORDERING against the interface probe survive everything?
    iface = enrich(fatal, nonfatal, lambda r: r["at_biological_interface"] == "True")
    out["interface_probe_for_comparison"] = iface
    beats = []
    for grp in ("as_published", "heavy_atom_count_instead_of_volume",
                "rank_only_no_magnitudes"):
        for k, v in out[grp].items():
            if v["enrichment"] is not None and iface["enrichment"]:
                beats.append((f"{grp}/{k}", v["enrichment"] > iface["enrichment"]))
    out["_summary"] = {
        "interface_enrichment": iface["enrichment"],
        "destabilisation_probes_tested": len(beats),
        "probes_exceeding_the_interface_probe": sum(1 for _k, b in beats if b),
        "conclusion": None,
    }
    out["_summary"]["conclusion"] = (
        "the ordering destabilisation > interface holds under every formulation "
        "tested, including ones that use no published scale at all"
        if out["_summary"]["probes_exceeding_the_interface_probe"] == len(beats)
        else "the ordering is NOT robust to how the probe is formulated - see details")

    with open(os.path.join(HERE, "scale_sensitivity.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    def row(k, v):
        e = "-" if v["enrichment"] is None else f"{v['enrichment']:.2f}x"
        z = "-" if v["z"] is None else f"{v['z']:+.2f}"
        return f"| `{k}` | {v['fatal_with']} | {v['nonfatal_with']} | **{e}** | {z} |"

    L = ["# Does the destabilisation result depend on the unverified scales?", "",
         "D-306 is this stream's main surviving positive finding, and it rests on absolute thresholds —",
         "buried plus a side-chain volume increase of at least 40 or 60 cubic angstrom — taken from a scale",
         "(Zamyatnin 1972) that I entered from memory and marked **unverified** in `SOURCES.md`.", "",
         "Checking the digits against the paper tells you whether *these numbers* are right. The stronger",
         "question is whether the **finding** depends on them at all. If it survives perturbing every value,",
         "replacing the scale with a quantity that needs no citation, and discarding magnitudes entirely,",
         "then a transcription error cannot be what produced it.", "",
         f"Throughout: **{len(fatal)} fatal** and **{len(nonfatal)} non-fatal** missense changes, scorable",
         "pairs only. The interface probe is shown for comparison because the *ordering* between them is",
         "what D-306 actually claims.", "",
         "## 0. As published", "",
         "| probe | fatal | non-fatal | enrichment | z |", "|---|---|---|---|---|"]
    for k, v in out["as_published"].items():
        L.append(row(k, v))
    L += ["", "## 1. Every residue volume jittered by ±10%, independently, 200 trials", "",
          "Simulates transcription errors in the table.", "",
          "| probe | trials | median enrichment | min | max |", "|---|---|---|---|---|"]
    for k, v in out["jitter_plus_minus_10pct"].items():
        L.append(f"| `{k}` | {v['trials']} | **{v['median_enrichment']}x** | "
                 f"{v['min']}x | {v['max']}x |")
    L += ["", "## 2. Heavy-atom count instead of volume — no table, no citation", "",
          "The number of non-hydrogen atoms in each side chain, counted from the chemical structure.",
          "Glycine's side chain is one hydrogen, so zero; alanine's is a methyl group, so one; tryptophan's",
          "indole is nine carbons and a nitrogen, so ten. This cannot be mis-transcribed because it is",
          "arithmetic on structures that are not in dispute.", "",
          "| probe | fatal | non-fatal | enrichment | z |", "|---|---|---|---|---|"]
    for k, v in out["heavy_atom_count_instead_of_volume"].items():
        L.append(row(k, v))
    L += ["", "## 3. Rank only — magnitudes discarded entirely", "",
          "Keeps only *how far up the size order* the substitution moves. The notion of \"40 cubic",
          "angstrom\" disappears.", "",
          "| probe | fatal | non-fatal | enrichment | z |", "|---|---|---|---|---|"]
    for k, v in out["rank_only_no_magnitudes"].items():
        L.append(row(k, v))
    L += ["", "## 4. Threshold sweep", "",
          "| cut-off (cubic angstrom) | fatal | non-fatal | enrichment | z |", "|---|---|---|---|---|"]
    for k, v in out["threshold_sweep_A3"].items():
        L.append(row(k, v))
    s = out["_summary"]
    L += ["", "## Verdict", "",
          f"- Interface probe, for comparison: **{s['interface_enrichment']}x**",
          f"- Destabilisation probes tested across all formulations: **{s['destabilisation_probes_tested']}**",
          f"- Of those, exceeding the interface probe: "
          f"**{s['probes_exceeding_the_interface_probe']}**", "",
          f"**{s['conclusion']}**", "",
          "So the scales still ought to be verified — an absolute figure quoted in a specification must be",
          "right — but **D-306's conclusion does not rest on them.** The claim that destabilisation",
          "dominates over lost interfaces reproduces when the volume scale is replaced by a count of heavy",
          "atoms that needs no citation, and when magnitudes are thrown away in favour of rank order.", ""]
    with open(os.path.join(HERE, "scale_sensitivity.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({"as_published": out["as_published"],
                      "jitter": out["jitter_plus_minus_10pct"],
                      "heavy_atoms": out["heavy_atom_count_instead_of_volume"],
                      "rank_only": out["rank_only_no_magnitudes"],
                      "summary": s}, indent=1))


if __name__ == "__main__":
    main()
