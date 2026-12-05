"""Score our skills at the COLLABORATOR'S call rule, so a cross-team claim is like-for-like.

WHY THIS EXISTS. BACKLOG line 37 (D-155) records that metric comparability with
hoang/knowledge-harness is blocked not by the data but by the CALL RULE:

  - theirs (agent/hillclimb.py:131-132): rank by severity descending, call the top
      k = max(1, min(n - 1, round(frac * n)))
    as fatal, with frac SELECTED over FRACS = (0.20, 0.25, 0.30, 0.35, 0.40, 0.45).
  - ours (harness/score_skills_on_val.py): apply the fixed fatal cut to the prediction.

A tuned top-k MCC and a threshold MCC are different statistics, so the two numbers were
never comparable. Both teams already agree on the two things people usually differ on:
`analyse_probe.CUT = -0.8547` equals our fatal_cut, and both filter to missense only
(`rows = [r for r in rows if not r["stop"]]`).

HOW IT GETS THE PAIRS, AND WHY THAT MATTERS. `score_skills_on_val.score_one` already builds
the exact `[(severity, is_fatal)]` list this rule needs - it is what that file hands to
`auroc`. So instead of re-deriving it (a second copy would drift, and the adapter plumbing is
where three of this project's measurement bugs have come from), this wraps `auroc`, records
its argument, and runs the project's own scorer unchanged. The pairs are therefore identical
to the ones behind every AUROC the project publishes, by construction rather than by care.

VALIDATION BOX ONLY. This never touches ffff-proto6. The standing constraint is that no skill
is tuned against the test box; selecting a frac IS tuning, which is why this runs on the
validation box and prints the whole frac curve rather than only its maximum.
"""

import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FRACS = (0.20, 0.25, 0.30, 0.35, 0.40, 0.45)  # agent/hillclimb.py:39, verbatim


def _load_scorer():
    spec = importlib.util.spec_from_file_location(
        "sval", os.path.join(HERE, "score_skills_on_val.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["sval"] = mod
    spec.loader.exec_module(mod)
    return mod


def topk_mcc(pairs, frac, mcc_fn):
    """Their rule: rank by severity desc, call the top round(frac*n) fatal.

    Ties break by the incoming order, matching numpy argsort(kind="stable") in their code.
    """
    n = len(pairs)
    if n < 2:
        return None
    k = max(1, min(n - 1, round(frac * n)))
    order = sorted(range(n), key=lambda i: -pairs[i][0])
    called = set(order[:k])
    tp = sum(1 for i in range(n) if i in called and pairs[i][1])
    fp = sum(1 for i in range(n) if i in called and not pairs[i][1])
    fn = sum(1 for i in range(n) if i not in called and pairs[i][1])
    return mcc_fn(tp, n - tp - fp - fn, fp, fn)


def main():
    s = _load_scorer()
    cases = s.truth()
    print(f"validation box: {os.path.basename(s.VAL)}   labelled changes: {len(cases)}")
    print(f"their rule: top round(frac*n) by severity, frac over {FRACS}"
          f"   (agent/hillclimb.py:131-132)")
    print()

    captured = {}
    real_auroc = s.auroc

    def spy(ranked):
        captured["pairs"] = list(ranked or [])
        return real_auroc(ranked)

    rows = []
    for name, rel in sorted(s.ADAPTERS.items()):
        captured.clear()
        s.auroc = spy
        try:
            res = s.score_one(name, rel, cases)
        except Exception as exc:
            print(f"  {name:<24} scorer raised {type(exc).__name__}: {exc}")
            continue
        finally:
            s.auroc = real_auroc
        pairs = captured.get("pairs") or []
        thr = res.get("mcc") if isinstance(res, dict) else None
        if len(pairs) < 2:
            print(f"  {name:<24} severity on {len(pairs)} changes - no rank-rule score "
                  f"(it abstains or returns no number, which is a refusal, not a failure here)")
            continue
        curve = [(f, topk_mcc(pairs, f, s.mcc)) for f in FRACS]
        ok = [c for c in curve if c[1] is not None]
        best = max(ok, key=lambda c: c[1]) if ok else (None, None)
        rows.append((name, len(pairs), thr, curve, best))

    if not rows:
        print("\nNo skill yielded two or more severities, so no rank-rule score exists at all.")
        print("Before reporting that as a fact about the skills, check this file's plumbing:")
        print("an empty capture here has already once meant a wrong assumption about ADAPTERS.")
        return

    hdr = "  ".join(f"{f:>6.2f}" for f in FRACS)
    print(f"  {'skill':<24} {'n':>4} {'ours':>7}  {hdr}   {'best':>7} {'at':>5} {'delta':>7}")
    for name, n, thr, curve, best in sorted(rows, key=lambda r: -(r[4][1] or -9)):
        cells = "  ".join(("   -  " if m is None else f"{m:>+6.3f}") for _, m in curve)
        t = "    -  " if thr is None or thr != thr else f"{thr:>+7.3f}"
        d = "    -  " if (thr is None or thr != thr or best[1] is None) else f"{best[1] - thr:>+7.3f}"
        print(f"  {name:<24} {n:>4} {t}  {cells}   {best[1]:>+7.3f} {best[0]:>5.2f} {d}")
    print()
    print("READ THIS WITH THE SPREAD, NOT THE MAXIMUM. frac is selected over 6 values, so 'best'")
    print("is the maximum of 6 correlated statistics on one label set, and 'delta' is therefore an")
    print("upper bound on how much the call rule alone can move a number - not a gain in skill.")


if __name__ == "__main__":
    main()
