"""Measure every measurable change of chosen genes through the box's own oracle, offline.

Why this exists. Three of the four hypotheses about why the harness scores +0.155 are claims about
the DATA, not about the agent: what each target protein's own fatal rate is, whether cutting that
protein short kills these cells, and whether burial and disorder predict log fold change at all.
None of them can be settled by reading a scored run, and settling them by spending scored agent
runs costs real money and burns the run budget. All three are questions about CHANGES THAT ARE NOT
HELD OUT, which the box says any agent may measure at no cost to anyone.

So this script plays the box from a terminal, the way `broadbox call` is meant to be used, against
throwaway runs in a temporary folder. It never asks for a held-out change (it refuses to, in code),
it submits nothing, and its runs are never scored.

A run carries 60 experiments, so a gene set larger than that is measured across several throwaway
runs. Results are appended to a JSONL file and already-measured changes are skipped, so the script
is idempotent: run it again and it only measures what is missing.

  python -I agent/probe_oracle.py agent/out/menu.json agent/out/opening-message.txt \
      <out.jsonl> [GENE ...]

The output is measurements of non-held-out changes. It is the raw material for calibrating the
harness; it is deliberately written outside the repository so it never becomes a preamble that
hands an agent values it was supposed to measure.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

STARTER = ("/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/"
           "808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffmain/starter")
BOX = os.path.join(STARTER, "sandboxes", "ffff-proto2")
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)
PER_RUN = 60


def held_out_ids(path):
    """The box's own published list of its questions, read from the opening message."""
    skeleton = json.loads(SKELETON.search(open(path, encoding="utf-8").read()).group(1))
    out = set()
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        for cid in cases:
            m = re.match(r"^[A-Z0-9]+_[A-Z](\d+)([A-Z*])$", cid)
            out.add((gene, int(m.group(1)), m.group(2)))
    return out


def measurable(menu, genes, held):
    """Every (gene, position, ref, alt) of these genes that is not one of the box's questions."""
    out = []
    for gene in genes:
        g = menu["genes"][gene]
        for pos, r in g["residues"].items():
            for alt in r["alt_aa"]:
                if (gene, int(pos), alt) not in held:
                    out.append((gene, int(pos), r["ref_aa"], alt))
    return sorted(out, key=lambda c: (c[0], c[1], c[3]))


def serve(runs_dir):
    """Start one throwaway run and return its address, credential and the process."""
    log = runs_dir + ".log"
    with open(log, "w", encoding="utf-8") as lf:
        proc = subprocess.Popen(["uv", "run", "broadbox", "serve", "--for-helper",
                                 "--runs-dir", runs_dir],
                                cwd=BOX, stdout=lf, stderr=subprocess.STDOUT, text=True)
    deadline = time.time() + 180
    while time.time() < deadline:
        if proc.poll() is not None:
            sys.exit(f"serve exited early; see {log}")
        text = open(log, encoding="utf-8", errors="replace").read()
        url = re.search(r"^Address:\s+(\S+)", text, re.M)
        cred = re.search(r"^Credential:\s+(\S+)", text, re.M)
        if url and cred:
            return url.group(1), cred.group(1), proc
        time.sleep(1)
    proc.terminate()
    sys.exit(f"serve did not print an address; see {log}")


def call(env, tool, args):
    p = subprocess.run(["uv", "run", "broadbox", "call", tool, json.dumps(args)],
                       cwd=STARTER, capture_output=True, text=True, env=env)
    text = (p.stdout + p.stderr).strip()
    try:
        return json.loads(text[text.index("{"):text.rindex("}") + 1])
    except Exception:
        return {"ok": False, "raw": text[:400]}


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    held = held_out_ids(sys.argv[2])
    out_path = sys.argv[3]
    genes = sys.argv[4:] or ["HNRNPU", "KPNB1", "SF3B1"]

    done = set()
    if os.path.isfile(out_path):
        for line in open(out_path, encoding="utf-8"):
            r = json.loads(line)
            done.add((r["gene"], r["position"], r["alt_aa"]))
    todo = [c for c in measurable(menu, genes, held) if (c[0], c[1], c[3]) not in done]
    print(f"{len(todo)} changes to measure, {len(done)} already in {out_path}")

    work = tempfile.mkdtemp(prefix="probe-runs-")
    try:
        with open(out_path, "a", encoding="utf-8") as sink:
            while todo:
                chunk, todo = todo[:PER_RUN], todo[PER_RUN:]
                url, cred, proc = serve(os.path.join(work, f"r{len(todo)}"))
                env = dict(os.environ, BROADBOX_URL=url, BROADBOX_CREDENTIAL=cred)
                call(env, "write_notebook", {"entry": "Offline calibration probe by the harness "
                                                      "author. Only changes the box leaves "
                                                      "measurable are asked for, and no answer is "
                                                      "submitted from this run."})
                for gene, pos, ref, alt in chunk:
                    r = call(env, "run_experiment",
                             {"gene": gene, "position": pos, "alt_aa": alt,
                              "rationale": "Offline calibration of the harness: measuring a change "
                                           "the box leaves measurable, to estimate this protein's "
                                           "own fatal rate and to test which structural features "
                                           "predict log fold change."})
                    rep = (r.get("report") or {}) if r.get("ok") else {}
                    row = {"gene": gene, "position": pos, "ref_aa": ref, "alt_aa": alt,
                           "lfc": (rep.get("lfc") or [None])[0],
                           "n_guides": (rep.get("n_guides") or [None])[0],
                           "ok": bool(r.get("ok"))}
                    if not r.get("ok"):
                        row["why"] = json.dumps(r)[:200]
                    sink.write(json.dumps(row) + "\n")
                sink.flush()
                proc.terminate()
                try:
                    proc.wait(timeout=60)
                except subprocess.TimeoutExpired:
                    proc.kill()
                print(f"  chunk done, {len(todo)} left")
    finally:
        shutil.rmtree(work, ignore_errors=True)

    rows = [json.loads(l) for l in open(out_path, encoding="utf-8")]
    bad = [r for r in rows if not r["ok"]]
    print(f"\n{len(rows)} rows in {out_path}; {len(bad)} refused")
    for r in bad[:10]:
        print("  refused:", r["gene"], r["position"], r["alt_aa"], r.get("why", "")[:120])


if __name__ == "__main__":
    main()
