#!/usr/bin/env python
"""Q2 shim: run the Track 2 authentication gate, which lives at its deliverable path.

The real script is aiscientist/track2-evolutionary/authenticate_msa.py.  It is
kept there, not duplicated here, because a gate that exists in two copies is a
gate that will disagree with itself.  This shim exists so the Q2- naming
convention has an entry point.

Exit code is the gate's own: 0 = passed, 2 = failed.
"""
import os
import runpy
import sys

TARGET = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "track2-evolutionary", "authenticate_msa.py")
)

if not os.path.exists(TARGET):
    print(f"FAIL: gate missing at {TARGET}", file=sys.stderr)
    sys.exit(2)

sys.argv[0] = TARGET
runpy.run_path(TARGET, run_name="__main__")
