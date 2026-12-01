"""Run the whole synthetic evaluation suite on any operating system.

    python sandbox_eval/run_example.py

The fixtures are software tests. They contain no biological results.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXAMPLES = ROOT / "examples"
OUTPUT = ROOT / "outputs" / "example"
EVALUATION = ROOT / "evaluation"


def run(script: str, arguments: list[str]) -> None:
    command = [sys.executable, str(EVALUATION / script), *arguments]
    print(f"\n=== {script} ===", flush=True)
    result = subprocess.run(command)
    if result.returncode != 0:
        raise SystemExit(f"{script} failed with exit code {result.returncode}")


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)

    run(
        "stage1.py",
        [
            "--truth", str(EXAMPLES / "stage1_truth.csv"),
            "--predictions", str(EXAMPLES / "stage1_predictions.csv"),
            "--output", str(OUTPUT / "stage1.json"),
        ],
    )
    run(
        "stage2.py",
        [
            "--truth", str(EXAMPLES / "stage2_truth.csv"),
            "--predictions", str(EXAMPLES / "stage2_predictions.csv"),
            "--output", str(OUTPUT / "stage2.json"),
        ],
    )
    run(
        "stage3.py",
        [
            "--truth", str(EXAMPLES / "stage3_truth.csv"),
            "--predictions", str(EXAMPLES / "stage3_predictions.csv"),
            "--output", str(OUTPUT / "stage3.json"),
        ],
    )
    run(
        "molecular.py",
        [
            "--truth", str(EXAMPLES / "molecular_truth.csv"),
            "--predictions", str(EXAMPLES / "molecular_predictions_credits10.csv"),
            "--output", str(OUTPUT / "molecular.json"),
        ],
    )

    def checkpoints(prefix: str) -> str:
        return ",".join(
            f"{credits}={EXAMPLES / f'{prefix}_credits{credits}.csv'}"
            for credits in (0, 2, 5, 10)
        )

    run(
        "credit_curve.py",
        [
            "--truth", str(EXAMPLES / "molecular_truth.csv"),
            "--run", f"adaptive:{checkpoints('molecular_predictions')}",
            "--run", f"random:{checkpoints('molecular_random')}",
            "--baseline", "random",
            "--output", str(OUTPUT / "credit-curve.json"),
        ],
    )
    run(
        "cell_context.py",
        [
            "--truth", str(EXAMPLES / "cell_context_truth.csv"),
            "--predictions", str(EXAMPLES / "cell_context_predictions.csv"),
            "--expression", str(EXAMPLES / "expression.csv"),
            "--output", str(OUTPUT / "cell-context.json"),
        ],
    )
    run(
        "mechanism_judge.py",
        [
            "--claims", str(EXAMPLES / "mechanism_claims.json"),
            "--dry-run",
            "--output", str(OUTPUT / "mechanism-judge-prompts.json"),
        ],
    )
    run(
        "score_notebook.py",
        [
            "--judgment", str(EXAMPLES / "notebook_judgment.json"),
            "--output", str(OUTPUT / "notebook.json"),
        ],
    )
    run(
        "validate_trace.py",
        [
            "--ledger", str(EXAMPLES / "ledger.jsonl"),
            "--notebook", str(EXAMPLES / "notebook.jsonl"),
            "--budget", "10",
            "--sealed-pairs", str(EXAMPLES / "sealed_pairs.csv"),
            "--output", str(OUTPUT / "trace.json"),
        ],
    )

    print(f"\nSynthetic example passed. Reports: {OUTPUT}")
    print("These fixtures are a software test and contain no biological results.")


if __name__ == "__main__":
    main()
