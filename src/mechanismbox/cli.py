"""`dataset`, `split`, `run`, `compare`, `ablate`.

Every number printed here comes from the teammate's evaluator, run as a subprocess:
`evaluation/molecular.py`, `evaluation/credit_curve.py` and `evaluation/validate_trace.py`.
Nothing in this repository computes the primary metric.

    uv run python -m mechanismbox.cli dataset
    uv run python -m mechanismbox.cli split --seed 1
    uv run python -m mechanismbox.cli run --policy priors --seed 1
    uv run python -m mechanismbox.cli compare --seeds 1,2,3,4,5
    uv run python -m mechanismbox.cli ablate --seeds 101-120

`ablate` is the engine's own lever: it prices each channel of the prediction engine on
one set of seeds, scoring every level through the same evaluator. Use it on the
development seeds, never on the reported ones.

The evaluator's location comes from --eval-dir or $SANDBOX_EVAL, and the screen table
from --tsv or $MECHANISMBOX_TSV.
"""

from __future__ import annotations

import argparse
import json
import os
import statistics as st
import subprocess
import sys
from pathlib import Path

from mechanismbox import dataset as ds
from mechanismbox import splits
from mechanismbox.engine import ALL_CHANNELS, CHANNELS, default_config
from mechanismbox.policies import POLICIES
from mechanismbox.run import CHECKPOINTS, run_episode

ROOT = Path(__file__).resolve().parents[2]
TSV = Path(os.environ.get("MECHANISMBOX_TSV") or ROOT / "all_genes_mutation_hits.tsv")
RUNS = ROOT / "runs"
DEFAULT_EVAL = Path(
    "/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/"
    "808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffform/sandbox_eval"
)

# The ablation ladder, each level adding one channel to the one above it, so the table
# reads as what each addition earned. `legacy` is the previous round's engine, the fixed
# 0.6/0.4 blend of the two evidence channels, and is the row the +0.1618 headline came
# from. It is a configuration rather than a quoted number, so the before/after and every
# paired per-seed delta come out of one run of one command.
ABLATION = (
    ("legacy", ("neighbourhood", "class"), {"class": 0.6, "neighbourhood": 0.4}),
    ("neighbourhood", ("neighbourhood",), {}),
    ("+class", ("neighbourhood", "class"), {}),
    ("+chemistry", ("neighbourhood", "class", "chemistry"), {}),
    ("+protein", ("neighbourhood", "class", "chemistry", "protein"), {}),
)

ORDER = ("no_oracle", "random", "diversity", "priors")


def eval_dir(argument: str | None) -> Path:
    path = Path(argument or os.environ.get("SANDBOX_EVAL") or DEFAULT_EVAL)
    if not (path / "evaluation" / "molecular.py").is_file():
        raise SystemExit(f"no evaluator at {path}; pass --eval-dir or set $SANDBOX_EVAL")
    return path


def score(evaluation: Path, script: str, arguments: list[str], output: Path) -> dict:
    """Run one of the teammate's scripts and return the report it wrote."""
    command = [sys.executable, str(evaluation / "evaluation" / script), *arguments,
               "--output", str(output)]
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode != 0 and not output.is_file():
        raise SystemExit(f"{script} failed:\n{done.stdout}\n{done.stderr}")
    report = json.loads(output.read_text())
    report["_exit_code"] = done.returncode
    return report


def cmd_dataset(args: argparse.Namespace) -> None:
    data = ds.load(args.tsv)
    out = RUNS / "dataset"
    written = ds.write_truth(data, out / "molecular_truth.csv")
    summary = ds.summary(data)
    (out / "dataset_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"\nmolecular_truth.csv: {written} rows at {out / 'molecular_truth.csv'}")


def cmd_split(args: argparse.Namespace) -> None:
    data = ds.load(args.tsv)
    split = splits.partition(data, args.seed)
    out = RUNS / f"split-{args.seed}"
    report = splits.write_manifest(split, data, out / "split_manifest.json")
    splits.write_sealed_pairs(split, out / "sealed_pairs.csv")
    print(json.dumps(report, indent=2))


def seed_list(text: str) -> list[int]:
    """`1,2,3` or `101-120`, or both mixed. Keeps the order written, drops repeats."""
    out: list[int] = []
    for piece in text.split(","):
        piece = piece.strip()
        if not piece:
            continue
        if "-" in piece.lstrip("-"):
            low, high = (int(part) for part in piece.split("-", 1))
            out.extend(range(low, high + 1))
        else:
            out.append(int(piece))
    return list(dict.fromkeys(out))


def engine_config(args: argparse.Namespace):
    channels = (
        ALL_CHANNELS
        if not getattr(args, "channels", None)
        else frozenset(channel_list(args.channels))
    )
    return default_config(
        channels=channels, overrides=weight_overrides(getattr(args, "weights", ""))
    )


def channel_list(text: str) -> list[str]:
    names = [piece.strip() for piece in text.split(",") if piece.strip()]
    unknown = sorted(set(names) - set(CHANNELS))
    if unknown:
        raise SystemExit(f"unknown channel(s) {unknown}; have {list(CHANNELS)}")
    return names


def weight_overrides(text: str) -> dict[str, float]:
    """`glycine_out=0.4,blosum=0.3`. The lever for recalibrating on another gene panel."""
    out: dict[str, float] = {}
    for piece in text.split(","):
        if not piece.strip():
            continue
        name, _, value = piece.partition("=")
        if not value:
            raise SystemExit(f"--weights needs name=value; got {piece!r}")
        out[name.strip()] = float(value)
    return out


def cmd_run(args: argparse.Namespace) -> None:
    evaluation = eval_dir(args.eval_dir)
    data = ds.load(args.tsv)
    split = splits.partition(data, args.split_seed if args.split_seed is not None else args.seed)
    splits.audit(split, data)
    run_dir = RUNS / f"{args.policy}-{args.seed}"
    episode = run_episode(data, split, args.policy, args.seed, run_dir, engine_config(args))
    print(json.dumps({k: v for k, v in episode.items() if k != "purchases"}, indent=2))
    reports = _score_run(evaluation, run_dir)
    print(
        f"\n{args.policy}-{args.seed}: "
        + " ".join(
            f"c{c}={_fmt(reports['curve'][str(c)]['macro_assay_spearman'])}"
            for c in CHECKPOINTS
        )
        + f"  trace_valid={reports['trace']['valid']}"
    )


def _score_run(evaluation: Path, run_dir: Path) -> dict:
    truth = run_dir / "molecular_truth.csv"
    curve = _score_curve(evaluation, run_dir)
    trace = score(
        evaluation,
        "validate_trace.py",
        [
            "--ledger", str(run_dir / "ledger.jsonl"),
            "--notebook", str(run_dir / "notebook.jsonl"),
            "--budget", "10",
            "--sealed-pairs", str(run_dir / "sealed_pairs.csv"),
        ],
        run_dir / "report_trace.json",
    )
    final = score(
        evaluation,
        "molecular.py",
        [
            "--truth", str(truth),
            "--predictions", str(run_dir / "molecular_predictions_credits10.csv"),
        ],
        run_dir / "report_molecular.json",
    )
    return {"curve": curve, "trace": trace, "molecular": final}


def cmd_compare(args: argparse.Namespace) -> None:
    evaluation = eval_dir(args.eval_dir)
    data = ds.load(args.tsv)
    seeds = seed_list(args.seeds)
    config = engine_config(args)
    table: dict[int, dict[str, dict]] = {}
    traces: dict[int, dict[str, bool]] = {}
    curves: dict[int, dict] = {}

    for seed in seeds:
        split = splits.partition(data, seed)
        splits.audit(split, data)
        table[seed] = {}
        traces[seed] = {}
        for policy in ORDER:
            run_dir = RUNS / f"{policy}-{seed}"
            episode = run_episode(data, split, policy, seed, run_dir, config)
            reports = _score_run(evaluation, run_dir)
            table[seed][policy] = reports["curve"]
            table[seed][policy]["_spent"] = episode["credits_spent"]
            traces[seed][policy] = bool(reports["trace"]["valid"])
        curves[seed] = score(
            evaluation,
            "credit_curve.py",
            [
                "--truth", str(RUNS / f"random-{seed}" / "molecular_truth.csv"),
                *sum(
                    [
                        [
                            "--run",
                            f"{policy}:"
                            + ",".join(
                                f"{c}={RUNS / f'{policy}-{seed}' / f'molecular_predictions_credits{c}.csv'}"
                                for c in CHECKPOINTS
                            ),
                        ]
                        for policy in ORDER
                    ],
                    [],
                ),
                "--baseline", "random",
            ],
            RUNS / f"credit_curve-{seed}.json",
        )
    _print_table(table, traces, curves, seeds)


def cmd_ablate(args: argparse.Namespace) -> None:
    """Price each engine channel over one set of seeds, paired within seed.

    Pairing is the whole method. The split-to-split spread of the metric's level is an
    order of magnitude larger than any engine gain, so an unpaired mean over seeds
    cannot resolve a channel's contribution. Every level here sees the same split, the
    same anchors and the same sealed set at each seed, and the per-seed difference is
    what is reported.
    """
    evaluation = eval_dir(args.eval_dir)
    data = ds.load(args.tsv)
    seeds = seed_list(args.seeds)
    levels = (
        ABLATION
        if not args.channels
        else (
            (
                args.channels,
                tuple(channel_list(args.channels)),
                weight_overrides(args.weights),
            ),
        )
    )
    scores: dict[str, dict[int, dict[str, float]]] = {name: {} for name, _, _ in levels}
    fits: dict[str, dict[str, float]] = {}
    undefined: dict[str, int] = {name: 0 for name, _, _ in levels}

    for seed in seeds:
        split = splits.partition(data, seed)
        splits.audit(split, data)
        for name, channels, overrides in levels:
            # The directory name reaches the evaluator inside a comma-separated --run
            # specification, so it must not contain a comma of its own.
            label = name.strip("+").replace(",", "-")
            run_dir = RUNS / f"ablate-{label}-{args.policy}-{seed}"
            config = default_config(
                channels=frozenset(channels), overrides=overrides
            )
            episode = run_episode(data, split, args.policy, seed, run_dir, config)
            curve = _score_curve(evaluation, run_dir)
            scores[name][seed] = {
                # A level whose prediction is constant has no defined Spearman. 0.0 is
                # the honest reading of a prediction that orders nothing, and the
                # `undefined` count below says how often it happened.
                str(c): curve[str(c)]["macro_assay_spearman"] or 0.0
                for c in CHECKPOINTS
            }
            undefined[name] += sum(
                1 for c in CHECKPOINTS if curve[str(c)]["macro_assay_spearman"] is None
            )
            fits[name] = episode["engine"]["calibration"]["weights"]

    print(
        f"\nmacro_assay_spearman from the teammate's evaluation/credit_curve.py, "
        f"policy={args.policy}"
        + (f", weights {args.weights}" if args.weights else "")
    )
    print(f"{len(seeds)} seeds: {args.seeds}\n")
    header = f"{'level':<16}" + "".join(f"{f'c{c}':>9}" for c in CHECKPOINTS)
    print(header + f"{'sd c0':>9}{'vs prev c0':>12}{'wins':>7}")
    print("-" * len(header + f"{'sd c0':>9}{'vs prev c0':>12}{'wins':>7}"))
    previous: str | None = None
    for name, _, _ in levels:
        zero = [scores[name][s]["0"] for s in seeds]
        row = f"{name:<16}" + "".join(
            f"{st.mean([scores[name][s][str(c)] for s in seeds]):>+9.4f}" for c in CHECKPOINTS
        )
        row += f"{st.pstdev(zero):>9.4f}"
        if previous is None:
            row += f"{'-':>12}{'-':>7}"
        else:
            delta = [scores[name][s]["0"] - scores[previous][s]["0"] for s in seeds]
            wins = sum(1 for d in delta if d > 0)
            row += f"{st.mean(delta):>+12.4f}{wins:>4}/{len(seeds)}"
        print(row)
        previous = name

    print("\npaired per-seed delta at zero credits, each level against the one above")
    print(f"{'level':<16}{'mean':>9}{'sd':>9}{'mean/sd':>9}{'min':>9}{'max':>9}")
    previous = None
    for name, _, _ in levels:
        if previous is not None:
            delta = [scores[name][s]["0"] - scores[previous][s]["0"] for s in seeds]
            spread = st.pstdev(delta) if len(delta) > 1 else 0.0
            ratio = st.mean(delta) / spread if spread else float("inf")
            print(
                f"{name:<16}{st.mean(delta):>+9.4f}{spread:>9.4f}{ratio:>9.2f}"
                f"{min(delta):>+9.4f}{max(delta):>+9.4f}"
            )
        previous = name

    if len(levels) > 1:
        first, last = levels[0][0], levels[-1][0]
        delta = [scores[last][s]["0"] - scores[first][s]["0"] for s in seeds]
        spread = st.pstdev(delta) if len(delta) > 1 else 0.0
        print(
            f"\nbottom against top, paired per seed: {last} - {first} = "
            f"{st.mean(delta):+.4f}, sd {spread:.4f}, "
            f"{st.mean(delta) / spread if spread else float('inf'):.2f} of its own spread, "
            f"won on {sum(1 for d in delta if d > 0)}/{len(seeds)} seeds"
        )

    print("\nthe weight vector each level used")
    for name, _, _ in levels:
        live = {k: v for k, v in fits[name].items() if abs(v) > 5e-4}
        note = f"  [{undefined[name]} undefined checkpoint(s)]" if undefined[name] else ""
        print(f"  {name:<14} {json.dumps(live, sort_keys=True)}{note}")


def _score_curve(evaluation: Path, run_dir: Path) -> dict:
    curve = score(
        evaluation,
        "credit_curve.py",
        [
            "--truth", str(run_dir / "molecular_truth.csv"),
            "--run",
            "run:" + ",".join(
                f"{c}={run_dir / f'molecular_predictions_credits{c}.csv'}" for c in CHECKPOINTS
            ),
            "--baseline", "",
        ],
        run_dir / "report_credit_curve.json",
    )
    return curve["runs"][0]["checkpoints"]


def _print_table(table, traces, curves, seeds) -> None:
    print("\nmacro_assay_spearman, from the teammate's evaluation/credit_curve.py")
    print("one split per seed; all four policies share that seed's split and engine\n")
    header = f"{'seed':>5} {'policy':<10}" + "".join(f"{f'c{c}':>9}" for c in CHECKPOINTS)
    print(header + f"{'auprc@10':>10}{'spent':>7}{'trace':>7}")
    print("-" * len(header + f"{'auprc@10':>10}{'spent':>7}{'trace':>7}"))
    for seed in seeds:
        for policy in ORDER:
            row = table[seed][policy]
            print(
                f"{seed:>5} {policy:<10}"
                + "".join(f"{_fmt(row[str(c)]['macro_assay_spearman']):>9}" for c in CHECKPOINTS)
                + f"{_fmt(row['10']['macro_assay_auprc']):>10}"
                + f"{row['_spent']:>7}"
                + f"{'ok' if traces[seed][policy] else 'FAIL':>7}"
            )
    print("\nsummary over seeds " + ",".join(str(s) for s in seeds))
    print(f"{'policy':<10}{'mean c0':>10}{'mean c10':>10}{'sd c10':>9}{'credit gain':>13}{'vs random':>11}{'wins':>6}")
    reference = [table[s]["random"]["10"]["macro_assay_spearman"] for s in seeds]
    for policy in ORDER:
        zero = [table[s][policy]["0"]["macro_assay_spearman"] for s in seeds]
        final = [table[s][policy]["10"]["macro_assay_spearman"] for s in seeds]
        delta = [f - r for f, r in zip(final, reference)]
        wins = sum(1 for d in delta if d > 0)
        print(
            f"{policy:<10}{st.mean(zero):>+10.4f}{st.mean(final):>+10.4f}"
            f"{st.pstdev(final):>9.4f}{st.mean([f - z for f, z in zip(final, zero)]):>+13.4f}"
            f"{st.mean(delta):>+11.4f}{wins:>4}/{len(seeds)}"
        )
    print("\nseed-to-seed spread of the random baseline's level at 10 credits: "
          f"sd={st.pstdev(reference):.4f}, range [{min(reference):+.4f}, {max(reference):+.4f}]")
    print("that spread is the split's, not the policy's: every policy at a seed shares "
          "one split,\nso the policies are compared paired, within seed.\n")
    print(f"{'policy - random, per seed':<28}{'mean':>9}{'sd':>9}{'mean/sd':>9}{'wins':>7}")
    for policy in ORDER:
        if policy == "random":
            continue
        delta = [
            table[s][policy]["10"]["macro_assay_spearman"]
            - table[s]["random"]["10"]["macro_assay_spearman"]
            for s in seeds
        ]
        spread = st.pstdev(delta) if len(delta) > 1 else 0.0
        ratio = st.mean(delta) / spread if spread else float("inf")
        print(
            f"{policy:<28}{st.mean(delta):>+9.4f}{spread:>9.4f}{ratio:>9.2f}"
            f"{sum(1 for d in delta if d > 0):>5}/{len(seeds)}"
        )
    print(
        f"\n{len(seeds)} credit_curve.py comparisons in {RUNS}/credit_curve-<seed>.json; "
        f"per-run reports in {RUNS}/<policy>-<seed>/report_*.json"
    )


def _fmt(value) -> str:
    return "n/a" if value is None else f"{float(value):+.4f}"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="mechanismbox")
    parser.add_argument("--tsv", type=Path, default=TSV)
    parser.add_argument("--eval-dir", default=None)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("dataset").set_defaults(func=cmd_dataset)
    split_parser = sub.add_parser("split")
    split_parser.add_argument("--seed", type=int, default=1)
    split_parser.set_defaults(func=cmd_split)
    run_parser = sub.add_parser("run")
    run_parser.add_argument("--policy", choices=sorted(POLICIES), required=True)
    run_parser.add_argument("--seed", type=int, required=True)
    run_parser.add_argument("--split-seed", type=int, default=None)
    _engine_flags(run_parser)
    run_parser.set_defaults(func=cmd_run)
    compare_parser = sub.add_parser("compare")
    compare_parser.add_argument("--seeds", default="1,2,3,4,5")
    _engine_flags(compare_parser)
    compare_parser.set_defaults(func=cmd_compare)
    ablate_parser = sub.add_parser("ablate")
    ablate_parser.add_argument("--seeds", default="101-120")
    ablate_parser.add_argument("--policy", choices=sorted(POLICIES), default="no_oracle")
    _engine_flags(ablate_parser)
    ablate_parser.set_defaults(func=cmd_ablate)
    args = parser.parse_args(argv)
    args.func(args)


def _engine_flags(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--channels",
        default="",
        help=f"comma-separated subset of {list(CHANNELS)}; empty means all of them",
    )
    parser.add_argument(
        "--weights",
        default="",
        help="override engine weights, e.g. glycine_out=0.4,blosum=0.3",
    )


if __name__ == "__main__":
    main()
