"""Alias for the track's name for this deliverable: skills/scorable_mask -> skills/scorability.py.

Track 3's king named the deliverable `scorable_mask`; Q1's spec names the file `scorability.py` and
the function `scorability`. One implementation, two names, so neither name leads nowhere. Everything
lives in `scorability.py`; nothing is reimplemented here.

    python -P aiscientist/skills/scorable_mask.py --self-test
"""
import os
import sys

# `python -P` deliberately keeps the script's own directory off sys.path, which is what stops a
# planted module in a data folder from being imported. So put THIS file's directory back, explicitly
# and only this one.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from scorability import (  # noqa: E402,F401
    FORBIDDEN_FEATURES, PROTO5_TARGETS, build_budget_shift, check_features, main, scorability,
    scorable_mask, score_report, self_test,
)

if __name__ == "__main__":
    sys.exit(main())
