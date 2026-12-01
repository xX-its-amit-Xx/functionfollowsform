"""Operator and public-agent commands for the landscape sandbox."""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

from .config import load_config
from .common import manifest, write_json


def _session_file(path, session):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w") as stream:
        json.dump(session, stream, indent=2)


def _provision(cfg, url, policy, seed, out=None):
    from .api import admin_secret, request
    if not (cfg.path("oracle_private") / "server_admin_token").exists():
        raise FileNotFoundError("start the landscape lab server first")
    session = request(url, "create_run", admin_secret(cfg.path("oracle_private")), {"policy": policy, "seed": seed})
    path = Path(out) if out else cfg.path("runs") / "sessions" / (session["run_id"] + ".json")
    _session_file(path, session)
    return session, path


def _benchmark(cfg, url, seeds, policies):
    from .evaluate import evaluate
    if seeds < 2:
        raise ValueError("benchmark requires at least two random seeds")
    rows, curve_rows = [], []
    for policy in policies:
        for seed in range(seeds) if policy == "random" else [0]:
            session, path = _provision(cfg, url, policy, seed)
            subprocess.run([sys.executable, "-m", "variantbox", "run", "--public", str(cfg.path("public")),
                "--session", str(path), "--server-url", url, "--policy", policy, "--seed", str(seed)], check=True)
            result = evaluate(cfg, session["run_id"])
            for point in result["checkpoints"]:
                curve_rows.append({"run_id": session["run_id"], "policy": policy, "seed": seed,
                    "credits": point["credits"], "actual_spent": point["actual_spent"],
                    "macro_spearman": point["scores"]["macro_spearman"],
                    "matched_zero_spearman": point["zero_credit_on_same_targets"]["macro_spearman"],
                    "matched_gain": point["delta_macro_spearman"], "n_measurements": point["scores"]["n_measurements"]})
            rows.append({"run_id": session["run_id"], "policy": policy, "seed": seed, "spent": result["credits_spent"],
                "final_spearman": result["final"]["macro_spearman"], "matched_gain": result["delta_final_minus_matched_zero"],
                "auc_matched_delta": result["learning_curve_auc_matched_delta"], "audit_valid": result["audit"]["valid"]})
            print(f"{policy} seed={seed}: {rows[-1]}", flush=True)
    import numpy as np
    summary = {}
    for policy in policies:
        group, stats = [r for r in rows if r["policy"] == policy], {}
        for metric in ("final_spearman", "matched_gain", "auc_matched_delta"):
            vals = [r[metric] for r in group if r[metric] is not None]
            stats[metric] = {"n": len(vals), "mean": float(np.mean(vals)) if vals else None,
                             "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else None}
        summary[policy] = stats
    out = {"dataset_id": cfg.dataset_id, "mode": "authenticated_http_trusted_runner", "runs": rows, "summary": summary,
        "limitations": "Host HTTP verifies the tool boundary, not OS isolation. Policies leave different unbought targets."}
    write_json(cfg.path("runs") / "benchmark.json", out)
    with (cfg.path("runs") / "learning_curves.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(curve_rows[0]))
        writer.writeheader()
        writer.writerows(curve_rows)
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(prog="variantbox")
    parser.add_argument("--config", default="configs/kras_landscape.yaml", help="operator commands only")
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("fetch", "ingest", "audit"):
        commands.add_parser(name)
    serve = commands.add_parser("serve")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8766)
    provision = commands.add_parser("provision")
    provision.add_argument("--server-url", default="http://127.0.0.1:8766")
    provision.add_argument("--policy", default="external")
    provision.add_argument("--seed", type=int, default=0)
    provision.add_argument("--out")
    run = commands.add_parser("run")
    run.add_argument("--public", type=Path, required=True)
    run.add_argument("--session", type=Path, required=True)
    run.add_argument("--server-url", required=True)
    run.add_argument("--policy", choices=["static", "random", "diversity", "adaptive", "llm"], default="adaptive")
    run.add_argument("--seed", type=int, default=0)
    run.add_argument("--usage-out", type=Path)
    evaluation = commands.add_parser("evaluate")
    evaluation.add_argument("--run-id", required=True)
    calibration = commands.add_parser("calibrate")
    calibration.add_argument("--precisions", type=float, nargs="+", default=[0.5, 2.0])
    calibration.add_argument("--noises", type=float, nargs="+", default=[0.25])
    calibration.add_argument("--seeds", type=int, default=3)
    benchmark = commands.add_parser("benchmark")
    benchmark.add_argument("--server-url", default="http://127.0.0.1:8766")
    benchmark.add_argument("--random-seeds", type=int, default=3)
    benchmark.add_argument("--policies", nargs="+", choices=["static", "random", "diversity", "adaptive"], default=["static", "random", "diversity", "adaptive"])
    compare = commands.add_parser("compare", help="evaluate a final agent submission, compare, and plot")
    compare.add_argument("--run-id", required=True)
    compare.add_argument("--usage-file", type=Path)
    plot = commands.add_parser("plot", help="plot completed baseline and agent results")
    plot.add_argument("--run-id", help="include an already evaluated agent run")
    plot.add_argument("--out", type=Path)
    mcp = commands.add_parser("mcp", help="stdio MCP adapter for external agents")
    mcp.add_argument("--public", type=Path, required=True)
    mcp.add_argument("--session", type=Path, required=True)
    mcp.add_argument("--server-url", required=True)
    args = parser.parse_args(argv)
    if args.command == "run" and args.policy == "llm":
        parser.error("Agent execution is disabled. A separate model API will be connected later; use the scoped MCP harness for integration. No subscription or provider API call was made.")
    if args.command in ("run", "mcp"):
        from .api import LabClient
        session = json.loads(args.session.read_text())
        client = LabClient(args.server_url, session)
        if args.command == "mcp":
            from .mcp import run_mcp
            run_mcp(args.public, client)
            return
        from .episode import run_episode
        result = run_episode(args.public, client, args.policy, args.seed, verbose=True)
        if args.usage_out:
            write_json(args.usage_out, result)
        print(json.dumps(result, indent=2))
        return
    cfg = load_config(args.config)
    if cfg.get("task") != "landscape":
        parser.error("a landscape configuration is required")
    if args.command == "fetch":
        from .data import fetch
        result = fetch(cfg)
    elif args.command == "ingest":
        from .data import ingest
        result = ingest(cfg)
    elif args.command == "audit":
        manifest(cfg.path("public"))
        result = json.loads((cfg.path("evaluator_private")/"ingest_audit.json").read_text())
    elif args.command == "serve":
        from .api import http_server
        from .lab import LandscapeLab
        lab = LandscapeLab(cfg.path("public"), cfg.path("oracle_private"))
        server = http_server(lab, args.host, args.port)
        print(f"VariantBox lab: http://{args.host}:{server.server_port}; dataset={cfg.dataset_id}", flush=True)
        try:
            server.serve_forever()
        finally:
            server.server_close()
            lab.close()
        return
    elif args.command == "provision":
        session, path = _provision(cfg, args.server_url, args.policy, args.seed, args.out)
        result = {"run_id": session["run_id"], "session_file": str(path)}
    elif args.command == "evaluate":
        from .evaluate import evaluate
        result = evaluate(cfg, args.run_id)
    elif args.command == "calibrate":
        from .calibrate import calibrate
        result = calibrate(cfg, args.precisions, args.noises, args.seeds)
    elif args.command == "benchmark":
        result = _benchmark(cfg, args.server_url, args.random_seeds, args.policies)
    elif args.command == "compare":
        from .reporting import compare_run
        result = compare_run(cfg, args.run_id, args.usage_file)
    elif args.command == "plot":
        from .plotting import plot_results
        result = plot_results(cfg, args.run_id, args.out)
    print(json.dumps(result, indent=2, allow_nan=False))
