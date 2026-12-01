"""Collect every ffff-proto2 trial in the team repo's results/ into one comparison table.

The runner prints each run's scores but not the mean Spearman, not the refusal count, and nothing
across runs, so a comparison has to be assembled by hand otherwise. This does it from the saved
artifacts, which is what makes the comparison rerunnable rather than retyped.

Mean Spearman is the mean of the three per-protein values, matching how `mean_missense_mcc` is
built from the three per-protein coefficients.

  python -I agent/collect_scores.py <results dir> [label substring ...]
"""
import json
import os
import re
import statistics as st
import sys

PROTEINS = ("HNRNPU", "KPNB1", "SF3B1")


def refusals(run_dir):
    """How many requests the box refused. It says so itself in the line serve prints at the end."""
    path = os.path.join(run_dir, "serve.log")
    if not os.path.isfile(path):
        return None
    text = open(path, encoding="utf-8", errors="replace").read()
    if m := re.search(r"Refused requests:\s+(none|\d+)", text):
        return 0 if m.group(1) == "none" else int(m.group(1))
    return None


def row(run_dir):
    man = json.load(open(os.path.join(run_dir, "manifest.json"), encoding="utf-8"))
    s = man.get("scores") or {}
    if not s:
        return None
    spearmans = [float(s[f"spearman {p}"]) for p in PROTEINS if f"spearman {p}" in s]
    used = man.get("experiments_used") or "?"
    return {
        "label": man.get("label") or man.get("agent"),
        "model": man.get("model") or "(not recorded)",
        "mcc": float(s["mean missense mcc"]) if "mean missense mcc" in s else None,
        "spearman": st.mean(spearmans) if len(spearmans) == 3 else None,
        "used": int(m.group(1)) if (m := re.match(r"(\d+)", used)) else None,
        "refused": refusals(run_dir),
        "per_protein": {p: (s.get(f"mcc missense {p}"), s.get(f"precision missense {p}"),
                            s.get(f"recall missense {p}"), s.get(f"spearman {p}"))
                        for p in PROTEINS},
        "dir": os.path.basename(run_dir),
    }


def main():
    results = sys.argv[1]
    wanted = sys.argv[2:]
    rows = []
    for name in sorted(os.listdir(results)):
        d = os.path.join(results, name)
        if not os.path.isfile(os.path.join(d, "manifest.json")):
            continue
        if wanted and not any(w in name for w in wanted):
            continue
        if r := row(d):
            rows.append(r)

    print(f"{'run':26s} {'model':8s} {'exp':>5s} {'refused':>8s} {'missense MCC':>13s} "
          f"{'mean Spearman':>14s}")
    print("-" * 80)
    for r in rows:
        print(f"{r['label'][:26]:26s} {r['model'][:8]:8s} {str(r['used']):>5s} "
              f"{str(r['refused']):>8s} {r['mcc']:>13.4f} {r['spearman']:>14.4f}")

    groups = {}
    for r in rows:
        groups.setdefault(re.sub(r"-[a-z]$", "", r["label"]), []).append(r)
    print("\nby configuration (MCC on 26 to 28 cases per protein is noisy; n says how noisy)")
    print(f"{'configuration':26s} {'n':>3s} {'mean MCC':>10s} {'range':>18s} {'mean Spearman':>14s}")
    print("-" * 80)
    for name, rs in groups.items():
        mccs = [r["mcc"] for r in rs]
        sps = [r["spearman"] for r in rs]
        rng = f"{min(mccs):+.3f} to {max(mccs):+.3f}" if len(mccs) > 1 else "single run"
        se = f" se {st.stdev(mccs) / len(mccs) ** 0.5:.3f}" if len(mccs) > 1 else ""
        print(f"{name[:26]:26s} {len(rs):>3d} {st.mean(mccs):>+10.4f} {rng:>18s} "
              f"{st.mean(sps):>+14.4f}{se}")

    # How much of any gap could be run-to-run noise. The only configuration with enough runs to
    # estimate that spread is the repeated one, so its spread stands in for all of them.
    spreads = [st.stdev([r["mcc"] for r in rs]) for rs in groups.values() if len(rs) > 2]
    if spreads:
        sd = max(spreads)
        print(f"\nRun-to-run standard deviation of the headline, from the repeated configuration: "
              f"{sd:.3f}.")
        print(f"A single run therefore carries about +/-{1.96 * sd:.2f} at 95%, which is wider than "
              f"most of the gaps\nbetween the bars below. Read a one-run number as a range, not as "
              f"a value.")

    print("\nper protein, every run")
    print(f"{'run':26s} {'protein':8s} {'MCC':>8s} {'precision':>10s} {'recall':>8s} "
          f"{'Spearman':>9s}")
    print("-" * 80)
    for r in rows:
        for p, (mcc, prec, rec, sp) in r["per_protein"].items():
            print(f"{r['label'][:26]:26s} {p:8s} {mcc or '-':>8s} {prec or '-':>10s} "
                  f"{rec or '-':>8s} {sp or '-':>9s}")

    print("\nReference bars, all measured by the team on this same box, one run each:")
    print("  team reference strategy, 60 experiments  +0.107")
    print("  coin flip                                +0.117")
    print("  BroadBox's 100 random draws              median -0.002, 95th percentile +0.184")
    print("  measured ceiling (same-biology replicate) +0.45")


if __name__ == "__main__":
    main()
