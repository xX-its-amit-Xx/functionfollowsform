"""Run one AI scientist against a FunctionFollowsForm sandbox and save everything the run produced.

    python -P harness/run_agent.py --box ffff-proto2 --agent claude
    python -P harness/run_agent.py --box ffff-proto2 --agent claude --model claude-sonnet-5-5

The API key is read from the environment, never from a file and never from the command line, so it
cannot end up in a log or in git. Set ANTHROPIC_API_KEY (Claude Code) or OPENAI_API_KEY (Codex CLI)
before running. Pass --agent-cmd to drive any other agent program.

What it does, in order:
  1. checks the sandbox has been built (its private/ folder exists) and tells you how to build it if not
  2. starts `broadbox serve --for-helper` and waits for the run's address and credential
  3. starts your agent with the run's opening message as its only prompt, wired to the sandbox's tools
  4. waits for the run to finish (the agent submits, its time runs out, or you press Ctrl-C)
  5. copies everything into results/<timestamp>-<box>-<agent>/ and prints the score

Saved for every run: the agent's notebook, the full reasoning record (notebook entries and every
experiment with the rationale the agent gave before seeing the result, in one timeline), every
tool call with its request and report, refused calls, the run record, the scores, and your agent
program's own output.
"""
import argparse, json, os, re, shutil, subprocess, sys, time, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STARTER = os.path.join(ROOT, "starter")

AGENTS = {
    # {URL}, {CREDENTIAL}, {PROMPT_FILE} and {MODEL} are filled in before the command runs.
    # {MODEL} becomes the program's own model option when --model is given, and nothing when it is
    # not, so leaving --model off runs exactly the command this script ran before it had the option.
    "claude": (
        'claude --print {MODEL}--permission-mode bypassPermissions '
        '--mcp-config \'{"mcpServers":{"lab":{"type":"http","url":"{URL}",'
        '"headers":{"Authorization":"Bearer {CREDENTIAL}"}}}}\' '
        '--allowedTools "mcp__lab__*" --disallowedTools WebSearch WebFetch Bash Read Write Edit '
        '< "{PROMPT_FILE}"'),
    "codex": (
        'codex exec {MODEL}-c \'mcp_servers.lab.url="{URL}"\' '
        '-c \'mcp_servers.lab.http_headers={"Authorization"="Bearer {CREDENTIAL}"}\' '
        '-c mcp_servers.lab.tool_timeout_sec=300 -c \'web_search="disabled"\' '
        '- < "{PROMPT_FILE}"'),
}
KEY_ENV = {"claude": "ANTHROPIC_API_KEY", "codex": "OPENAI_API_KEY"}


def die(msg, code=1):
    print(f"\n{msg}\n", file=sys.stderr)
    sys.exit(code)


def wait_for_serve(log_path, proc, timeout=180):
    """Read serve's output until it has printed the run's address, credential and opening message."""
    want = {"url": re.compile(r"^Address:\s+(\S+)", re.M),
            "credential": re.compile(r"^Credential:\s+(\S+)", re.M),
            "prompt": re.compile(r"^Opening message:\s+(.+)$", re.M),
            "agent_folder": re.compile(r"^Agent's folder:\s+(.+)$", re.M),
            "run_folder": re.compile(r"^Run folder:\s+(.+)$", re.M)}
    deadline = time.time() + timeout
    while time.time() < deadline:
        if proc.poll() is not None:
            die(f"broadbox serve exited early (status {proc.returncode}). Its output:\n"
                f"{open(log_path, encoding='utf-8', errors='replace').read()[-3000:]}")
        text = open(log_path, encoding="utf-8", errors="replace").read()
        found = {k: m.group(1).strip() for k, v in want.items() if (m := v.search(text))}
        if len(found) == len(want):
            return found
        time.sleep(1)
    die("broadbox serve did not print the run's address within the time allowed.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--box", default="ffff-proto2", help="sandbox folder name under starter/sandboxes/")
    ap.add_argument("--variant", help="the sandbox variant to serve, e.g. no_web. Left off, the box's\n                        own default is used, which on ffff-proto5 is `web`, the variant whose\n                        answers are public.")
    ap.add_argument("--agent", default="claude", choices=sorted(AGENTS) + ["custom"],
                    help="which agent program to run; use 'custom' with --agent-cmd")
    ap.add_argument("--agent-cmd", help="command template for any agent program. {URL}, {CREDENTIAL}, "
                                        "{PROMPT_FILE}, {MODEL} and {LAB} (the agent's own lab folder) "
                                        "are substituted.")
    ap.add_argument("--model", help="which model the agent program should run, for example "
                                    "claude-sonnet-5-5. Left off, the agent program picks its own "
                                    "default and the command is unchanged. Worth setting: some models "
                                    "decline this box's framing (base editing and cell death) before "
                                    "the agent acts at all, which ends the run with no experiments.")
    ap.add_argument("--label", default="", help="a short name for this run, used in the results folder")
    ap.add_argument("--timeout-minutes", type=int, default=190,
                    help="give up on the agent after this long (the run's own limit is 180 minutes)")
    a = ap.parse_args()

    box_dir = os.path.join(STARTER, "sandboxes", a.box)
    if not os.path.isdir(box_dir):
        die(f"No sandbox at {box_dir}.\nSee RUNNING.md: clone broadbox-starter into starter/, then\n"
            f"  cp -r sandboxes/{a.box} starter/sandboxes/")
    if not os.path.isdir(os.path.join(box_dir, "private")):
        die(f"The sandbox at {box_dir} has no private/ folder, so it has not been built yet.\n"
            "A clone of this repository deliberately excludes the answers. Build them from the public\n"
            "data, which takes about five minutes and is described in RUNNING.md:\n"
            "  python -P data/curate_zenodo.py <4_HannaClinVarGenes2021.zip> <output dir>\n"
            "  cd starter && uv run --with pandas python -P ../research/u20_build2.py <output dir>/guide_lfc.csv")

    cmd_tpl = a.agent_cmd or AGENTS.get(a.agent)
    if not cmd_tpl:
        die("--agent custom needs --agent-cmd.")
    if a.model and "{MODEL}" not in cmd_tpl:
        die("--agent-cmd has no {MODEL} in it, so --model would be silently ignored and the run would\n"
            "use the agent program's default model. Put {MODEL} in the template, or drop --model.")
    key_env = KEY_ENV.get(a.agent)
    if key_env and not os.environ.get(key_env) and not a.agent_cmd:
        die(f"{key_env} is not set. Export your API key first; this script never reads it from a file\n"
            f"or from the command line, so it cannot leak into a log or into git.")

    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    out = os.path.join(ROOT, "results", f"{stamp}-{a.box}-{a.label or a.agent}")
    os.makedirs(out, exist_ok=True)
    serve_log = os.path.join(out, "serve.log")

    print(f"Sandbox : {box_dir}\nResults : {out}\nStarting broadbox serve ...")
    with open(serve_log, "w", encoding="utf-8") as lf:
        serve_cmd = ["uv", "run", "broadbox", "serve", "--for-helper"]
        if a.variant:
            serve_cmd += ["--variant", a.variant]
        serve = subprocess.Popen(serve_cmd,
                                 cwd=box_dir, stdout=lf, stderr=subprocess.STDOUT, text=True)
    try:
        info = wait_for_serve(serve_log, serve)
        print(f"Run     : {info['url']}\nAgent   : {a.agent}\nRunning the agent; this can take a while ...")
        lab_dir = os.path.join(info.get("agent_folder", ""), "lab")
        cmd = (cmd_tpl.replace("{URL}", info["url"])
                      .replace("{CREDENTIAL}", info["credential"])
                      .replace("{LAB}", lab_dir)
                      .replace("{MODEL}", f"--model {a.model} " if a.model else "")
                      .replace("{PROMPT_FILE}", info["prompt"]))
        agent_log = os.path.join(out, "agent-stdout.txt")
        with open(agent_log, "w", encoding="utf-8") as al:
            al.write(f"# command (credential redacted)\n"
                     f"{cmd.replace(info['credential'], '<credential>')}\n\n")
            al.flush()
            rc = subprocess.call(cmd, shell=True, cwd=ROOT, stdout=al, stderr=subprocess.STDOUT)
        # The agent program has exited. If it submitted, serve closes the run by itself within
        # seconds. If it crashed or gave up, serve would otherwise sit out the run's own 180-minute
        # limit, so wait only a short grace period and then stop it: BroadBox still evaluates
        # whatever answer was last sent.
        grace = 90
        print(f"Agent program finished with status {rc}. Waiting up to {grace}s for the run to close ...")
        try:
            serve.wait(timeout=grace)
        except subprocess.TimeoutExpired:
            print("The agent did not hand in an answer, so stopping the run; it is still evaluated.")
            serve.terminate()
    except KeyboardInterrupt:
        print("\nInterrupted; stopping the run so it still evaluates.")
        serve.terminate()
    finally:
        if serve.poll() is None:
            try:
                serve.wait(timeout=60)
            except subprocess.TimeoutExpired:
                serve.kill()

    # ---- collect everything the run produced ----
    text = open(serve_log, encoding="utf-8", errors="replace").read()
    run_folder = info.get("run_folder") if "info" in dir() else None
    lab = None
    if m := re.search(r"^Lab folder:\s+(.+)$", text, re.M):
        lab = m.group(1).strip()
    elif m := re.search(r"^Agent's folder:\s+(.+)$", text, re.M):
        lab = os.path.join(m.group(1).strip(), "lab")
    # serve holds a lock file open inside the run folder, and on Windows copying it fails, so skip
    # lock and database side files; nothing we want to read is in them.
    def skip(_dir, names):
        return [n for n in names if n.endswith((".lock", ".db-wal", ".db-shm"))]

    saved, copy_errors = [], []
    for src, name in ((run_folder, "run-record"), (lab, "lab")):
        if src and os.path.isdir(src):
            try:
                shutil.copytree(src, os.path.join(out, name), dirs_exist_ok=True, ignore=skip)
                saved.append(name)
            except Exception as e:      # never lose a finished run over a copy problem
                copy_errors.append(f"{name}: {e}")
                print(f"warning: could not fully copy {name}: {e}")
    scores = dict(re.findall(r"^\s{2}([a-z][\w .@]*?):\s+([-\d.]+)\s*$", text, re.M))
    used = m.group(1) if (m := re.search(r"Experiments used:\s+(\d+ of \d+)", text)) else None
    manifest = {"when": stamp, "box": a.box, "agent": a.agent, "model": a.model, "label": a.label,
                "run_url": info.get("url") if "info" in dir() else None,
                "experiments_used": used, "scores": scores, "saved": saved,
                "copy_errors": copy_errors,
                "note": "Scores from a run you started yourself are your own rough look, never an "
                        "official score: an agent started this way can read files on this computer."}
    json.dump(manifest, open(os.path.join(out, "manifest.json"), "w", encoding="utf-8"), indent=1)

    print("\n" + "=" * 60)
    print(f"Saved to {out}")
    for n in saved:
        print(f"  {n}/")
    rr = os.path.join(out, "run-record", "reasoning.md")
    if os.path.isfile(rr):
        print(f"  run-record/reasoning.md   <- the notebook and every experiment, in one timeline")
    print(f"  serve.log, agent-stdout.txt, manifest.json")
    print(f"\nExperiments used: {used or 'unknown'}")
    if scores:
        for k, v in scores.items():
            print(f"  {k}: {v}")
    else:
        print("  no scores in serve's output; read serve.log to see why the run ended")
    print("\nThis is your own trial, not an official score.")


if __name__ == "__main__":
    main()
