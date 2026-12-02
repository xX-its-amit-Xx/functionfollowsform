#!/usr/bin/env python
"""Q1-fetch_contours.py -- fetch the six Richardson lab Top8000 Ramachandran
contour tables and verify them against the checksums this queen recorded.

Run:  python Q1-fetch_contours.py C:\\Temp\\ffff-track1\\rama

The files go OUTSIDE the repository by default (they are 3.6 MB of downloaded,
untrusted data, and D: has under 4 GB free).  Every consumer of them runs under
`python -P` with the directory passed as an argument, so nothing in that
directory is ever on sys.path.

Source : https://github.com/rlabduke/rotarama_data  (Richardson Lab, Duke
         University; CC BY 4.0).
Cite   : Williams CJ et al. (2018) Protein Science 27(1):293-315,
         doi:10.1002/pro.3330
"""
import hashlib
import os
import sys
import urllib.request

BASE = "https://raw.githubusercontent.com/rlabduke/rotarama_data/master/"

# SHA-256, first 32 hex characters, as fetched 2026-12-02 by Q1.
# A mismatch means the upstream table changed; STOP and re-read the README,
# because a contour is a density estimate over a particular library and a new
# library is a new claim, not a bug fix.
EXPECTED = {
    "rama8000-general-noGPIVpreP.data": ("CCDBC6A201CA2510119E77B0DD169CA2", 891343),
    "rama8000-gly-sym.data":            ("89C75A5AC036FF3309C51B46A2412F30", 946529),
    "rama8000-transpro.data":           ("092B4C0BCD2FE846A063000C83D13CBE", 308700),
    "rama8000-cispro.data":             ("143A3004668BAEFAF6749BD9C2ACBE82", 214777),
    "rama8000-prepro-noGP.data":        ("1CC10B92911D47CA775F0A8131A029B4", 574864),
    "rama8000-ileval-nopreP.data":      ("567E1318128A50B8F44362427BF717D5", 704470),
    "README.md":                        (None, None),
    "LICENSE":                          (None, None),
}


def main(dest):
    os.makedirs(dest, exist_ok=True)
    bad = []
    for name, (want, size) in EXPECTED.items():
        path = os.path.join(dest, name)
        if not os.path.exists(path):
            urllib.request.urlretrieve(BASE + name, path)
        with open(path, "rb") as fh:
            blob = fh.read()
        got = hashlib.sha256(blob).hexdigest().upper()[:32]
        ok = (want is None) or (got == want and len(blob) == size)
        print("%-34s %8d bytes  %s  %s" % (
            name, len(blob), got, "ok" if ok else "MISMATCH (expected %s / %s)" % (want, size)))
        if not ok:
            bad.append(name)
    if bad:
        sys.exit("checksum mismatch: %s -- do not use these tables until the "
                 "upstream change is read and recorded" % ", ".join(bad))
    print("\nall six contour tables verified")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python Q1-fetch_contours.py <destination dir>")
    main(sys.argv[1])
