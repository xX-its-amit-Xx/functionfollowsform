#!/usr/bin/env python
"""Q1-rama_contours.py -- parse the Richardson lab Top8000 Ramachandran contour
tables and expose MolProbity's favoured/allowed/outlier call.

PRIMARY RECORDS (see Q1-inputs.md for read methods):
  contour data  : https://github.com/rlabduke/rotarama_data  (CC BY 4.0,
                  Richardson Lab, Duke University), six rama8000-*.data files.
  publication   : Williams CJ et al. (2018) Protein Science 27(1):293-315,
                  doi:10.1002/pro.3330  -- defines the Top8000 library the
                  contours are a density estimate over.
  older 4-case  : Lovell SC et al. (2003) Proteins 50(3):437-450,
                  doi:10.1002/prot.10286 -- Top500, general/Gly/Pro/prePro.
  thresholds    : cctbx_project/mmtbx/validation/ramalyze.py, evalScore()
                  and the res_type precedence at lines 220-234.

The data files are DOWNLOADED, UNTRUSTED input: their directory is passed in as
an argument and this module never imports from it.  Run callers with `python -P`.

Nothing here is observed structure.  Our phi/psi come from AlphaFold PREDICTED
models; the contours come from experimental crystal structures.  Those are two
different kinds of claim and the table keeps them in separate columns.
"""
import os
import sys

# --- the six categories, by the file that holds each one -------------------
# names on the left are cctbx's res_types strings (ramalyze.py line 37-38)
CATEGORY_FILES = {
    "general":              "rama8000-general-noGPIVpreP.data",
    "glycine":              "rama8000-gly-sym.data",
    "cis-proline":          "rama8000-cispro.data",
    "trans-proline":        "rama8000-transpro.data",
    "pre-proline":          "rama8000-prepro-noGP.data",
    "isoleucine or valine": "rama8000-ileval-nopreP.data",
}

# --- MolProbity thresholds, FULL read of ramalyze.py evalScore() -----------
# if value >= 0.02                      -> FAVORED  (all six categories)
# elif general      and value >= 0.0005 -> ALLOWED
# elif cis-proline  and value >= 0.0020 -> ALLOWED
# elif anything else and value >= 0.0010-> ALLOWED
# else                                  -> OUTLIER
FAVOURED_CUT = 0.02
ALLOWED_CUT = {
    "general":              0.0005,
    "cis-proline":          0.0020,
    "glycine":              0.0010,
    "trans-proline":        0.0010,
    "pre-proline":          0.0010,
    "isoleucine or valine": 0.0010,
}

NBINS = 180
BIN_WIDTH = 2.0          # degrees; bin centres are the odd integers -179..179
LOWER = -180.0


def bin_centre(angle):
    """Angle in degrees -> the centre of its 2-degree bin, as the data file
    spells it (-179, -177, ... 179).  Wraps, because phi and psi are circular
    (the file header says `wrapping true` for both dimensions)."""
    a = ((float(angle) - LOWER) % 360.0)          # 0 .. 360
    idx = int(a // BIN_WIDTH)                      # 0 .. 179
    if idx >= NBINS:
        idx = NBINS - 1
    return LOWER + BIN_WIDTH * idx + BIN_WIDTH / 2.0


def load_contours(data_dir):
    """Return {category: {(phi_centre, psi_centre): density}} plus a report.

    Bins absent from a file are NOT present in the dict; callers must treat a
    missing bin as density 0.0 (outlier).  That choice is recorded, because the
    files are sparse: the general-case file carries 27151 of 32400 bins.
    """
    contours, report = {}, {}
    for cat, fname in CATEGORY_FILES.items():
        path = os.path.join(data_dir, fname)
        grid, header, mx = {}, [], 0.0
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    header.append(line.rstrip("\n"))
                    continue
                parts = line.split()
                if len(parts) != 3:
                    continue
                phi, psi, val = float(parts[0]), float(parts[1]), float(parts[2])
                grid[(phi, psi)] = val
                if val > mx:
                    mx = val
        contours[cat] = grid
        report[cat] = {
            "file": fname,
            "table_name": next((h for h in header if "Table name" in h), ""),
            "bins_present": len(grid),
            "bins_possible": NBINS * NBINS,
            "max_density": mx,
        }
    return contours, report


def rama_category(res_aa, next_aa, cis_peptide=False):
    """Which of the six plots a residue belongs on.

    EXACT precedence from cctbx ramalyze.py lines 220-234, in that order:
      Gly -> glycine ; Pro -> cis/trans-proline ; next residue is Pro ->
      pre-proline ; Ile or Val -> isoleucine or valine ; otherwise general.

    Note the order: a glycine that precedes a proline goes on the GLYCINE plot,
    not the pre-proline plot, and Ile/Val is tested only after pre-proline --
    which is why the Ile/Val file is named `ileval-nopreP`.
    """
    if res_aa == "G":
        return "glycine"
    if res_aa == "P":
        return "cis-proline" if cis_peptide else "trans-proline"
    if next_aa == "P":
        return "pre-proline"
    if res_aa in ("I", "V"):
        return "isoleucine or valine"
    return "general"


def call(contours, category, phi, psi):
    """-> (verdict, density).  verdict is 'F' favoured, 'A' allowed, 'O' outlier."""
    key = (bin_centre(phi), bin_centre(psi))
    val = contours[category].get(key, 0.0)
    if val >= FAVOURED_CUT:
        return "F", val
    if val >= ALLOWED_CUT[category]:
        return "A", val
    return "O", val


def _selftest(data_dir):
    contours, report = load_contours(data_dir)
    for cat in CATEGORY_FILES:
        r = report[cat]
        print("%-22s %-34s bins %5d/%d  max %.4f" % (
            cat, r["file"], r["bins_present"], r["bins_possible"], r["max_density"]))
        print("    %s" % r["table_name"])

    print("\n-- bin_centre --")
    for a in (-180.0, -179.0, -178.1, 0.0, 1.0, 60.0, 179.9, 180.0, -0.5):
        print("   %8.2f -> %7.1f" % (a, bin_centre(a)))

    print("\n-- sanity: canonical conformations --")
    # alpha-helix ~ (-57,-47); beta sheet ~ (-139,135); left-handed helix ~ (57,47)
    cases = [
        ("general", -57.0, -47.0, "right-handed alpha"),
        ("general", -139.0, 135.0, "beta sheet"),
        ("general", 57.0, 47.0, "left-handed alpha (non-Gly)"),
        ("glycine", 57.0, 47.0, "left-handed alpha (Gly)"),
        ("glycine", -57.0, -47.0, "right-handed alpha (Gly)"),
        ("general", 75.0, -60.0, "gamma-turn region (Lovell 2003)"),
        ("trans-proline", -57.0, -47.0, "trans-Pro in helix"),
        ("trans-proline", 57.0, 47.0, "trans-Pro at positive phi"),
        ("isoleucine or valine", 57.0, 47.0, "Ile/Val at positive phi"),
        ("isoleucine or valine", -120.0, 130.0, "Ile/Val in strand"),
        ("pre-proline", 57.0, 47.0, "pre-Pro at positive phi"),
    ]
    for cat, phi, psi, label in cases:
        v, d = call(contours, cat, phi, psi)
        print("   %-22s phi %6.1f psi %6.1f  %s  %.6f   %s" % (cat, phi, psi, v, d, label))

    print("\n-- fraction of the 180x180 grid that is favoured / allowed / outlier --")
    for cat in CATEGORY_FILES:
        f = a = o = 0
        for i in range(NBINS):
            for j in range(NBINS):
                phi = LOWER + 2.0 * i + 1.0
                psi = LOWER + 2.0 * j + 1.0
                v, _ = call(contours, cat, phi, psi)
                f += v == "F"
                a += v == "A"
                o += v == "O"
        tot = f + a + o
        print("   %-22s F %5.1f%%  A %5.1f%%  O %5.1f%%   (n=%d bins)" % (
            cat, 100.0 * f / tot, 100.0 * a / tot, 100.0 * o / tot, tot))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python -P Q1-rama_contours.py <dir holding rama8000-*.data>")
    _selftest(sys.argv[1])
