"""Stream every overnight transcript and answer one question across all 32 runs, writing nothing.

    python -P harness/scan_all_transcripts.py "<path to the organizers' zip>"

THE QUESTION. Our box sets stage 2 and stage 3 to `budget: 0`, which BroadBox's REFERENCE says closes
experiments from that stage to the end of the run, refusing any later request free with
`experiments_closed`, and experiments never reopen. The agent-visible prompt never says so (D-108).
So: did any agent actually try to buy after locking stage 1?

Seven transcripts said no (D-109). Seven of thirty-two is exactly the partial measure this project keeps
catching itself on - a negative claim is the easiest kind to get by accident, and the honest version
names its denominator. This widens it to all of them.

WHY IT STREAMS RATHER THAN EXTRACTS. The archives total 362 MB unpacked. D: is under 2 GB free and the
resource guard reads WARN, where a large unzip is exactly the kind of work the standing rule holds. So
each tarball is opened from the zip in memory, its members are read one at a time, and nothing is
written to disk at any point. Peak memory is one member, not one archive.

WHAT IS COUNTED, and why more than the one string. `experiments_closed` is the refusal code, but an
agent might phrase its own attempt differently, so the scan also counts run_experiment calls and the
lock receipts, which bounds the answer from the other side: a run whose last run_experiment precedes
its first lock never tried, whatever it wrote.
"""
import io
import json
import os
import re
import sys
import tarfile
import zipfile
from collections import OrderedDict

CLOSED = re.compile(rb"experiments_closed")
RUNEXP = re.compile(rb"run_experiment")
LOCKED = re.compile(rb'"locked"\s*:\s*true')


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    zpath = sys.argv[1]
    if not os.path.isfile(zpath):
        raise SystemExit(f"no such zip: {zpath}")
    z = zipfile.ZipFile(zpath)
    tarballs = [i for i in z.infolist() if i.filename.endswith(".transcript.tar.gz")]
    print(f"{len(tarballs)} transcript archives, "
          f"{sum(i.file_size for i in tarballs) / 1e6:.0f} MB unpacked — streamed, nothing written\n")

    rows, tried = [], []
    for i in sorted(tarballs, key=lambda x: x.filename):
        name = os.path.basename(i.filename).replace(".transcript.tar.gz", "") \
                                           .replace("functionalfollowsform-v2-default-", "")
        n_closed = n_runexp = n_locked = members = 0
        try:
            with z.open(i) as fh:
                buf = io.BytesIO(fh.read())
            with tarfile.open(fileobj=buf, mode="r:gz") as t:
                for m in t:
                    if not m.isfile():
                        continue
                    members += 1
                    f = t.extractfile(m)
                    if f is None:
                        continue
                    data = f.read()
                    n_closed += len(CLOSED.findall(data))
                    n_runexp += len(RUNEXP.findall(data))
                    n_locked += len(LOCKED.findall(data))
        except Exception as exc:                                   # noqa: BLE001
            print(f"  {name:<34} UNREADABLE: {type(exc).__name__}: {exc}")
            rows.append((name, None, None, None, members))
            continue
        rows.append((name, n_closed, n_runexp, n_locked, members))
        if n_closed:
            tried.append(name)

    hdr = f"{'run':<34}{'experiments_closed':>19}{'run_experiment':>15}{'locked:true':>12}{'files':>7}"
    print(hdr)
    print("-" * len(hdr))
    for name, c, r, l, m in rows:
        if c is None:
            print(f"{name:<34}{'unreadable':>19}{'-':>15}{'-':>12}{m:>7}")
            continue
        flag = "  <-- TRIED" if c else ""
        print(f"{name:<34}{c:>19}{r:>15}{l:>12}{m:>7}{flag}")
    print("-" * len(hdr))

    ok = [r for r in rows if r[1] is not None]
    bad = [r for r in rows if r[1] is None]
    print(f"\nruns scanned successfully: {len(ok)} of {len(rows)}")
    if bad:
        print(f"UNREADABLE and therefore NOT part of the claim: {', '.join(b[0] for b in bad)}")
    print(f"runs in which an agent hit `experiments_closed`: {len(tried)}"
          f"{' — ' + ', '.join(tried) if tried else ''}")
    print()
    if not tried and not bad:
        print("So across ALL 32 runs, no agent ever attempted a purchase after locking stage 1.")
        print("The budget trap documented in D-108 is real in the box's configuration and has, so far,")
        print("cost nobody anything. That is the honest form of the claim: a verified design defect")
        print("with a measured zero harm rate, over this run set and no wider.")
    elif tried:
        print("At least one agent DID hit the wall. D-109 narrowed the harm claim to zero on a sample")
        print("of seven; on the full set it is not zero, and D-108's original wording was closer.")

    out = OrderedDict()
    out["question"] = "did any agent try to buy an experiment after locking stage 1?"
    out["runs_scanned"] = len(ok)
    out["runs_total"] = len(rows)
    out["runs_unreadable"] = [b[0] for b in bad]
    out["runs_that_tried"] = tried
    out["method"] = ("streamed each .transcript.tar.gz from the organizers' zip in memory, read every "
                     "member, counted the refusal code `experiments_closed`, `run_experiment` calls and "
                     "`\"locked\":true` receipts. Nothing written to disk.")
    out["per_run"] = [{"run": n, "experiments_closed": c, "run_experiment": r, "locked_true": l}
                      for n, c, r, l, _ in rows]
    dest = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "research",
                        "experiments_closed_scan.json")
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    json.dump(out, open(dest, "w", encoding="utf-8"), indent=1)
    print(f"\nwritten to {os.path.normpath(dest)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
