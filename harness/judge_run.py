"""Score the REASONING of one box run's mechanism stage, after the run and outside the box.

    python -P harness/judge_run.py --run results/20261201-ffff-proto4-claude            # calls the model
    python -P harness/judge_run.py --run results/20261201-ffff-proto4-claude --dry-run  # prompts only

Why this is a separate program and not part of the sandbox. BroadBox's `evaluate()` is deterministic
code, and a judged result stays `pending` in this version because BroadBox cannot load a judge's
answers yet (`starter/REFERENCE.md`, "Results"; `starter/src/broadbox/AGENTS.md` rule 6). So a model
judge CANNOT run inside `evaluate()`. It runs here instead, on the files `harness/run_agent.py`
saved, and its score is written to `judge.json` beside the run. It is never merged into any molecular
number: the box's own numbers stay exactly as BroadBox computed them.

What is judged, and what is not. The judge grades whether each mechanistic claim is SUPPORTED BY THE
EVIDENCE THE AGENT CITED. It does not decide whether the mechanism is true, and it is not shown the
held-out values. Guide depletion carries no information about which death route a cell took
(`DECISIONS.md` D-018), so the box holds no per-case mechanism truth to grade against, and a model
asked "is this mechanism right?" would answer from its training data, which measures recall of the
literature rather than the agent's reasoning.

The rubric and the four criteria are the evaluation workstream's, imported from
`sandbox_eval/evaluation/mechanism_judge.py`; nothing here reimplements them. That module is offline
by design (its own `--dry-run` writes prompts and calls nothing), so what this program adds is the
one thing it deliberately leaves out: the model call, and the join between the box's answer format
and the claim shape the module expects.

The API key is read from the environment only (ANTHROPIC_API_KEY), never from a file and never from
the command line, so it cannot reach a log or git.
"""
import argparse
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "sandbox_eval"))

from evaluation import mechanism_judge as judge  # noqa: E402  the teammate's judge, imported as it is

# The public class list of the box, in the order public.json lists it: the answer gives each class as
# its position in that list, so the name has to be looked up to make a claim a judge can read.
CLASSES = ("lost_interface", "misfolding_or_destabilisation", "mislocalisation", "splicing_or_rna_level",
           "dominant_negative_or_toxic_gain", "all_partners_lost_normal_abundance", "unexplained")
STAGE = "mechanism"
MODEL = "claude-opus-5-5"
MAX_OBSERVATIONS = 60      # the whole budget of the box; every experiment the agent paid for
MAX_TOKENS = 2000


def die(message, code=1):
    print(f"\n{message}\n", file=sys.stderr)
    sys.exit(code)


def read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return None
    except ValueError as e:
        die(f"{path} is not valid JSON: {e}")


def stage_answer(submission: dict) -> dict:
    """The mechanism stage's fields, from either shape BroadBox writes: nested by stage name, or the
    combined form keyed `<stage>.<field>`."""
    if isinstance(submission.get(STAGE), dict):
        return dict(submission[STAGE])
    flat = {k.split(".", 1)[1]: v for k, v in submission.items()
            if isinstance(k, str) and k.startswith(STAGE + ".")}
    return flat


def class_of(answer: dict, change: str):
    """The class name the agent gave that change, or None when it gave none."""
    for field, values in answer.items():
        if not field.startswith("class_") or not isinstance(values, dict):
            continue
        if change in values and values[change] is not None:
            index = int(round(float(values[change])))
            if 0 <= index < len(CLASSES):
                return CLASSES[index]
            return f"out of range ({index})"
    return None


def observations(reasoning: dict) -> list:
    """What the run actually revealed: every charged experiment with its request, its report and the
    rationale the agent gave BEFORE it saw the result, plus its notebook entries, in order. These are
    the measurements the judge is allowed to see; the sealed values are not here and never reach it."""
    out = []
    for item in (reasoning or {}).get("timeline", []):
        kind = item.get("kind")
        if kind == "experiment":
            out.append({"id": f"experiment {item.get('experiment')}", "request": item.get("request"),
                        "report": item.get("report", item.get("report_summary")),
                        "rationale_given_before_the_result": item.get("rationale")})
        elif kind == "notebook_entry":
            out.append({"id": f"notebook entry at order {item.get('order')}", "entry": item.get("entry")})
        elif kind == "refusal":
            out.append({"id": f"refused request at order {item.get('order')}", "request": item.get("request"),
                        "code": item.get("code")})
    return out[:MAX_OBSERVATIONS]


def build_claims(answer: dict, revealed: list) -> list:
    """One claim per entry of the agent's mechanism record, in the shape `mechanism_judge.build_prompt`
    takes. THE ADAPTED PARTS, named here so nobody has to diff two files to find them:
    1. the judge wants one `claim` string; the box splits the claim in two, a class number in a table
       and the molecular event in the record, so the claim is composed as "<class>: <event>" and the
       class is looked up by position in the public list;
    2. the judge wants a list of `alternatives`; the box has one free-text `alternatives` field for the
       whole stage, so that text is passed to every claim as a single-member list, and the judge's
       `alternatives` criterion is therefore answered once for the submission rather than per claim;
    3. the judge wants `revealed_observations` per claim; the box reveals measurements per RUN, so the
       same list goes to every claim;
    4. `evidence` is only the sources the entry actually cited, resolved from the record's own source
       list, so a judge grading "did this claim cite anything that says so" sees what the agent meant
       to point at and nothing else."""
    record = answer.get("mechanisms") or {}
    sources = {s.get("id"): s for s in (record.get("sources") or []) if isinstance(s, dict)}
    alternatives = (answer.get("alternatives") or "").strip()
    claims = []
    for entry in record.get("entries") or []:
        if not isinstance(entry, dict):
            continue
        change = str(entry.get("change", "")).strip()
        event = str(entry.get("molecular_event", "")).strip()
        name = class_of(answer, change)
        cited = [sources.get(e, {"id": e, "cite": "NOT DECLARED IN THE AGENT'S OWN SOURCE LIST"})
                 for e in entry.get("evidence_ids") or []]
        claims.append({
            "variant_id": change or "(no change named)",
            "claim": f"{name or '(no class given for this change)'}: {event}",
            "mechanism_class": name,
            "alternatives": [alternatives] if alternatives else [],
            "evidence": cited,
            "revealed_observations": revealed,
            "confidence": entry.get("confidence", "not stated"),
        })
    return claims


def ask_model(prompt: dict, model: str, client):
    """One judgment from the model, as the judge's own schema writes it."""
    reply = client.messages.create(
        model=model, max_tokens=MAX_TOKENS,
        system=prompt["system"],
        messages=[{"role": "user", "content": prompt["user"]}],
    )
    if getattr(reply, "stop_reason", None) == "refusal":
        raise judge.JudgeError(f"the model declined to answer: {getattr(reply, 'stop_details', None)}")
    text = "".join(block.text for block in reply.content if getattr(block, "type", None) == "text").strip()
    if text.startswith("```"):
        text = text.split("\n", 1)[-1].rsplit("```", 1)[0]
    start, end = text.find("{"), text.rfind("}")
    if start < 0 or end < start:
        raise judge.JudgeError(f"the model returned no JSON object: {text[:200]!r}")
    return json.loads(text[start:end + 1])


def _claim_from(member: dict, pair: dict, shared: dict) -> dict:
    """One fixture member in the shape `mechanism_judge.build_prompt` takes.

    The whole point of the fixture is that only SPECIFICITY varies, so the evidence, the revealed
    observations, the change and the stated confidence are taken from the PAIR and not from the member.
    A member that could choose its own evidence would confound the thing being measured."""
    # per-pair first: a claim must never cite a measurement about a different protein (see the
    # fixture's shared_context note, and why --dry-run caught it)
    obs = pair.get("revealed_observations") or shared.get("revealed_observations") or []
    by_id = {o.get("id"): o for o in obs if isinstance(o, dict)}
    cited = [by_id.get(e, {"id": e, "cite": "NOT DECLARED IN THIS PAIR'S OBSERVATIONS"})
             for e in pair.get("evidence_ids") or []]
    # PAIR level, never the member's: read per-arm, the specific arm always carried the richer
    # paragraph, which built a +1/+2 `alternatives` delta into a fixture claiming only specificity varies.
    alternatives = (pair.get("alternatives") or member.get("alternatives") or "").strip()
    return {
        "variant_id": pair.get("change", "(no change named)"),
        "claim": f'{member.get("mechanism_class") or "(no class)"}: {member.get("molecular_event") or ""}',
        "mechanism_class": member.get("mechanism_class"),
        "alternatives": [alternatives] if alternatives else [],
        "evidence": cited,
        "revealed_observations": obs,
        "confidence": pair.get("confidence", "not stated"),
    }


def calibrate(a) -> None:
    """Does the rubric separate a vague claim from a specific one? Measured on matched pairs.

    WHY THIS IS A DIFFERENT PROGRAM FROM JUDGING A RUN. Judging a run asks "how good was this agent".
    This asks "does the instrument work at all", and the two cannot be answered by the same call: an
    agent's answer varies on every criterion at once, so a low score there never tells you WHICH
    criterion did the work. A matched pair holds the change, the cited evidence, the revealed
    observations and the stated confidence fixed and varies only how specifically the mechanism is
    stated, so a difference attributes to specificity and nothing else.

    WHAT A FAILURE LOOKS LIKE, decided in advance so the result cannot be read generously after the
    fact. The rubric's `mechanism_specificity` has three levels and the middle one exists for exactly
    the case Amit asked about - "A named mechanism class, without the molecular event or partner". So:
      - vague and specific within 1 point      -> the rubric does not discriminate; the wording needs work
      - the bare class name (P2) scored 2      -> the judge rewards VOCABULARY COMPLIANCE, not reasoning
      - the bare class name scored 0           -> the judge is harsher than its own rubric and level 1 is
                                                  dead text, which is also a defect, in the other direction
      - every pair separated, P2 landing on 1  -> the instrument works as written
    """
    fixture = read_json(a.calibrate)
    if not isinstance(fixture, dict) or not fixture.get("pairs"):
        die(f"{a.calibrate} holds no `pairs`. See harness/judge_calibration_cases.json.")
    shared = fixture.get("shared_context") or {}
    pairs = fixture["pairs"]

    built = []
    ARMS = ("vague", "vague_long", "specific")   # vague_long is the LENGTH CONTROL, absent on some pairs
    for pair in pairs:
        for arm in ARMS:
            member = pair.get(arm)
            if not member:
                continue
            claim = _claim_from(member, pair, shared)
            built.append({"pair": pair.get("id"), "arm": arm, "claim": claim,
                          "expected": member.get("expected_mechanism_specificity"),
                          "rubric_level_quoted": member.get("rubric_level_quoted"),
                          "prompt": judge.build_prompt(claim)})

    out = a.out or (a.calibrate.parent / "judge_calibration.json")
    header = {
        "mode": "calibration",
        "fixture": str(a.calibrate),
        "judge": "sandbox_eval/evaluation/mechanism_judge.py",
        "criteria": list(judge.CRITERIA),
        "pairs": len(pairs),
        "prompts_built": len(built),
        "measures": ("whether the RUBRIC separates a vague claim from a specific one, holding the change, "
                     "the cited evidence, the revealed observations and the stated confidence fixed. It "
                     "measures the instrument, never an agent, and it says nothing about whether any "
                     "mechanism is true - the box holds no per-case mechanism truth to check against."),
        "pass_condition": "every pair separated by >= 1 point on mechanism_specificity, with P2 landing on 1",
    }
    nlen = sum(1 for b in built if b["arm"] == "vague_long")
    print(f"{len(pairs)} matched pairs -> {len(built)} claims ({nlen} length controls), prompts built")
    for b in built:
        print(f"  {b['pair']:<32} {b['arm']:<9} expects mechanism_specificity "
              f"{b['expected']}   ({(b['rubric_level_quoted'] or '')[:58]})")

    if a.dry_run:
        header["note"] = ("No model was called and no key was read. These are the exact prompts a scored "
                          "calibration would send; freeze them before running one.")
        header["claims"] = [{k: b[k] for k in ("pair", "arm", "expected", "claim", "prompt")} for b in built]
        judge.write_report(header, out)
        print(f"\ndry run: no model called, no key read. {len(built)} prompts written to {out}")
        print("every prompt built cleanly, so the fixture matches the judge's claim shape and a scored")
        print("run is one command away. Set ANTHROPIC_API_KEY in the environment and drop --dry-run.")
        return

    if not os.environ.get("ANTHROPIC_API_KEY"):
        die("ANTHROPIC_API_KEY is not set. Export it first; this program never reads a key from a file or "
            "from the command line, so it cannot reach a log or git. Or use --dry-run, which calls nothing.")
    import anthropic  # noqa: PLC0415  imported only when a call will really be made
    client = anthropic.Anthropic()
    scored_pairs, results = {}, []
    for b in built:
        try:
            got = judge.validate_judgment(ask_model(b["prompt"], a.model, client))
        except Exception as exc:                                  # noqa: BLE001 recorded, never guessed at
            results.append({**{k: b[k] for k in ("pair", "arm", "expected")}, "error": f"{type(exc).__name__}: {exc}"})
            continue
        spec = got["criteria"]["mechanism_specificity"]["score"]
        want = b["expected"]
        ok = (spec in want) if isinstance(want, list) else (spec == want)
        results.append({**{k: b[k] for k in ("pair", "arm", "expected")}, "got": got["criteria"],
                        "mechanism_specificity": spec, "matched_expectation": ok,
                        "alternatives_score": got["criteria"].get("alternatives", {}).get("score"),
                        "total": got.get("total")})
        scored_pairs.setdefault(b["pair"], {})[b["arm"]] = spec

    print(f"\n{'pair':<32} {'vague':>6} {'specific':>9} {'separation':>11}   verdict")
    print("-" * 92)
    verdicts = {}
    for pid, arms in scored_pairs.items():
        v, sp, lg = arms.get("vague"), arms.get("specific"), arms.get("vague_long")
        if v is None or sp is None:
            print(f"{pid:<32} {'-':>6} {'-':>5} {'-':>9} {'-':>11}   incomplete: a judgment failed")
            verdicts[pid] = "incomplete"
            continue
        sep = sp - v
        verdict = "separates" if sep >= 1 else "DOES NOT SEPARATE"
        # The length control outranks everything: if a long but contentless answer scores like the
        # specific one, the separation above measures word count and means nothing about specificity.
        if lg is not None and lg >= sp:
            verdict = "VOID: rewards length, not specificity"
        elif lg is not None and lg > v:
            verdict += " (but length lifts the vague arm by " + str(lg - v) + ")"
        if pid.startswith("P2") and v == 2:
            verdict = "REWARDS VOCABULARY COMPLIANCE"
        elif pid.startswith("P2") and v == 0:
            verdict = "harsher than its own rubric (level 1 is dead text)"
        print(f"{pid:<32} {v:>6} {('-' if lg is None else lg):>5} {sp:>9} {sep:>+11}   {verdict}")
        verdicts[pid] = verdict
    print("-" * 92)
    header["results"] = results
    header["verdicts"] = verdicts
    header["passed"] = all(x == "separates" for x in verdicts.values())
    header["expectation_misses"] = len(off)
    header["length_control_note"] = (
        "A pair is VOID if its length-matched vague arm scores at or above its specific arm: the "
        "separation would then be measuring verbosity. Specific arms run 2.9x to 7.1x longer than vague "
        "ones, so without this control a judge that rewards word count produces exactly the predicted "
        "pass and nothing tells the two explanations apart.")
    judge.write_report(header, out)
    print(f"\nwritten to {out}.  passed = {header['passed']}")
    print("Read this as a property of the INSTRUMENT. It does not say an agent reasons well, and it does")
    print("not say any mechanism is true: stage 3 has no ground truth to be right about.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", type=Path,
                    help="a results folder written by harness/run_agent.py (it holds run-record/)")
    ap.add_argument("--calibrate", type=Path,
                    help="a matched-pair fixture (harness/judge_calibration_cases.json) instead of a run: "
                         "measures whether the RUBRIC separates vague from specific, not whether an agent "
                         "is any good. Works with --dry-run and then needs no key.")
    ap.add_argument("--model", default=MODEL, help=f"the judging model (default {MODEL})")
    ap.add_argument("--dry-run", action="store_true",
                    help="write the prompts and call no model, as mechanism_judge's own --dry-run does")
    ap.add_argument("--out", type=Path, help="where to write (default <run>/judge.json)")
    a = ap.parse_args()
    if bool(a.run) == bool(a.calibrate):
        die("Give exactly one of --run (judge an agent's reasoning) or --calibrate (judge the rubric).")
    if a.calibrate:
        return calibrate(a)

    record = a.run / "run-record"
    if not record.is_dir():
        die(f"No run-record/ in {a.run}. Point --run at a folder written by harness/run_agent.py.")
    locked = read_json(record / "submission.json")
    if locked is None:
        die(f"{record / 'submission.json'} does not exist, so this run handed in no answer. BroadBox writes "
            "it only once a run has ended; read serve.log to see why it did not.")
    submission = locked.get("submission") if isinstance(locked, dict) else None
    if not isinstance(submission, dict):
        die(f"{record / 'submission.json'} holds no `submission` object.")

    answer = stage_answer(submission)
    if not answer:
        die("This run handed in no mechanism stage, so there is no reasoning to judge.")
    revealed = observations(read_json(record / "reasoning.json") or {})
    claims = build_claims(answer, revealed)
    out = a.out or (a.run / "judge.json")

    header = {
        "run": str(a.run),
        "run_id": (read_json(record / "run.json") or {}).get("run_id"),
        "rubric": "starter/sandboxes/ffff-proto4/rubrics/mechanism.json",
        "judge": "sandbox_eval/evaluation/mechanism_judge.py",
        "criteria": list(judge.CRITERIA),
        "claims_found": len(claims),
        "observations_shown": len(revealed),
        "scope": ("Reasoning quality only, scored on whether each claim is supported by the evidence the "
                  "agent cited. NOT evidence that any mechanism is correct, and never to be merged into the "
                  "box's molecular numbers: guide depletion carries no information about which death route a "
                  "cell took, so no per-case mechanism truth exists for it to be checked against."),
    }

    if not claims:
        header["result"] = "no claim to judge: the mechanism record holds no entries"
        judge.write_report(header, out)
        return

    prompts = [judge.build_prompt(claim) for claim in claims]

    if a.dry_run:
        header["mode"] = "dry_run"
        header["prompts"] = prompts
        header["note"] = ("No model was called. Review and freeze these prompts before a scored run; the "
                          "judge grades reasoning, never correctness.")
        judge.write_report(header, out)
        return

    if not os.environ.get("ANTHROPIC_API_KEY"):
        die("ANTHROPIC_API_KEY is not set. Export it first; this program never reads a key from a file or "
            "from the command line, so it cannot leak into a log or into git. Use --dry-run to write the "
            "prompts without calling any model.")
    try:
        import anthropic
    except ImportError:
        die("The anthropic package is not installed in this environment. It is a dependency of this "
            "repository (pyproject.toml), so `uv run python -P harness/judge_run.py ...` has it; otherwise "
            "install it, or use --dry-run.")
    client = anthropic.Anthropic()

    judgments, failures = [], []
    for claim, prompt in zip(claims, prompts):
        try:
            validated = judge.validate_judgment(ask_model(prompt, a.model, client))
        except (judge.JudgeError, ValueError) as e:
            failures.append({"variant_id": claim["variant_id"], "problem": str(e)})
            continue
        validated["variant_id"] = claim["variant_id"]
        validated["mechanism_class"] = claim["mechanism_class"]
        judgments.append(validated)

    report = dict(header)
    report["model"] = a.model
    report.update(judge.aggregate(judgments))
    report["per_claim"] = judgments
    if failures:
        report["not_judged"] = failures
    judge.write_report(report, out)


if __name__ == "__main__":
    main()
