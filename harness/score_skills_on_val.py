"""Score every AI-scientist skill on ffff-val, the VALIDATION box. Never on the test box.

    python -P harness/score_skills_on_val.py
    python -P harness/score_skills_on_val.py --skill physics_verdict

Why this file exists, and what it is NOT. The three tracks produced ten skill adapters. Until now
nobody had measured any of them against held-out truth, so "we have eight skills" was a statement
about files rather than about prediction. This runs each one over the 108 held-out changes of
ffff-val and reports whether it beats answering without looking.

It scores on the VALIDATION box by construction - the path is hardcoded - because aiscientist/LOOP.md
forbids tuning against the test box and a number measured on the test box cannot be unlearned.

THE ADAPTERS DO NOT SHARE A CONTRACT, which is the first thing this file had to deal with and a
finding in its own right. HIERARCHY.md asked each track for "an adapter the harness can call" and did
not say what calling one looks like, so ten adapters arrived with five different entry points:

    call(changes)                                   physics_verdict, evo_coupling, evo_witness,
                                                    scorability, route_bank, sidechain_environment
    handle(request, store=None)                     backbone_geometry
    handle(payload) / handle_batch(payloads)        evo_substitution_prior
    handler(gene, position, ref_aa, alt_aa, ...)    propagate
    tool_call(arguments)                            evo_conservation

So the shim below tries each convention in turn. That is not a virtue: a single contract should
replace it, and until one does, every consumer of these skills pays this cost again.

HOW A VERDICT BECOMES A PREDICTION. Each skill speaks its own vocabulary (FATAL_BY_PHYSICS,
TOLERATED_BY_PHYSICS, UNDETERMINED, UNFALSIFIABLE_REGION, and others). The mapping is deliberately
blunt: anything whose name contains FATAL or DAMAGING counts as a fatal call, anything containing
TOLERATED or BENIGN as a tolerated call, and everything else - including every refusal, every
"cannot evaluate" and every crash - as no call at all. A skill is never credited with a lucky guess
it did not make, and never punished for declining.

WHAT IS REPORTED, and why each number is there:
  coverage   the share of labelled held-out changes the skill was willing to call. A skill that calls
             three changes and gets them right has not beaten anything.
  MCC        Matthews correlation on the changes it DID call, missense only, per protein and averaged.
             Missense only because stop-gains are a different problem (D-023) and pooling them rewards
             recognising essential genes rather than reading a residue.
  vs base    the same MCC an uninformed answer gets on exactly the changes that skill chose to call -
             the honest comparison, because a skill that only calls easy changes faces an easier
             baseline and must beat THAT, not the baseline on the whole set.
"""
import argparse
import csv
import collections
import json
import os
import sys
import math
import importlib.util
import io
import contextlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL = os.path.join(ROOT, "starter", "sandboxes", "ffff-val")
SKILLS = os.path.join(ROOT, "aiscientist", "skills")
FATAL, TOLERATED, UNDETERMINED = 1, 0, 2
# The only cell line in the validation box's tables (D-205). Not a default to be inherited
# blindly if a box ever holds more than one: then it must come from the box, not from here.
DEFAULT_CELL_LINE = "HAP1"

ADAPTERS = {
    "physics_verdict": "physics_verdict_adapter.py",
    "evo_conservation": "evo_conservation_adapter.py",
    "evo_substitution_prior": "evo_substitution_prior_adapter.py",
    "evo_coupling": os.path.join("adapters", "evo_coupling_adapter.py"),
    "evo_witness": os.path.join("adapters", "evo_witness_adapter.py"),
    "backbone_geometry": os.path.join("adapters", "backbone_geometry_adapter.py"),
    "sidechain_environment": "sidechain_environment_adapter.py",
    "route_bank": "route_bank_adapter.py",
    "scorability": os.path.join("adapters", "scorability_adapter.py"),
    "propagate": os.path.join("adapters", "propagate_adapter.py"),
}


def mcc(tp, tn, fp, fn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d > 0 else float("nan")


# The box's own eligibility floor for a headline coefficient, quoted from ffff-val/instructions.md,
# "Stage 1: what is the outcome? Three answers, not two" (read FULL, tick 232, D-293):
#   "a coefficient needs at least six changes you committed to, with at least two of each true
#    label, so an answer that abstains its way out of trouble has no headline score at all"
# WHY THIS IS HERE. Until tick 232 this harness applied no floor and relied on mcc() returning nan
# when a denominator collapsed. That let `backbone_geometry` - which committed to 3 of 50 changes -
# print an MCC of "+nan" in the results table. The box would withhold that coefficient outright, and
# "+nan" is worse than withholding: it reads as a degenerate computation rather than an ineligible
# one, and it propagates through any mean that includes it. Report ineligibility as ineligibility.
FLOOR_N = 6          # committed changes
FLOOR_PER_LABEL = 2  # of each true label, among those committed


def meets_floor(pairs):
    """(ok, why) for one protein's committed (prediction, truth) pairs, by the box's rule."""
    n = len(pairs)
    n_fatal = sum(1 for _p, t in pairs if t == FATAL)
    n_tol = sum(1 for _p, t in pairs if t == TOLERATED)
    if n < FLOOR_N:
        return False, f"committed to {n}, the box needs {FLOOR_N}"
    if n_fatal < FLOOR_PER_LABEL or n_tol < FLOOR_PER_LABEL:
        return False, (f"committed to {n} but only {n_fatal} truly fatal and {n_tol} truly "
                       f"tolerated; the box needs {FLOOR_PER_LABEL} of each")
    return True, ""


def truth():
    """The labelled, missense, held-out changes of ffff-val, per protein."""
    m = json.load(open(os.path.join(VAL, "private", "case_meta.json"), encoding="utf-8"))
    out = {}
    for cid, c in m["cases"].items():
        if c["outcome"] not in (FATAL, TOLERATED):
            continue                                  # undetermined is not scored against (D-045)
        if c["alt_aa"] == "*":
            continue                                  # stop-gains are a different problem (D-023)
        out[cid] = c
    return out


def load(path):
    spec = importlib.util.spec_from_file_location(f"skill_{os.path.basename(path)[:-3]}", path)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, os.path.dirname(path))
    sys.path.insert(0, SKILLS)
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
        sys.path.pop(0)
    return mod


def as_call(mod):
    """Return [(label, f)] of ways to call this adapter, each f(changes) -> list one per change.

    The signatures were READ, not inferred, after a round of signature-guessing produced nine
    unscorable skills and broke the one that had worked. There are exactly two families:

      keyword style   call(gene, position, ref_aa, alt_aa, ...)      evo_coupling, evo_witness,
                                                                    scorability, propagate
      one argument    call(payload) / tool_call(arguments) /         physics_verdict,
                      handle(payload) / handle(request)              evo_conservation,
                                                                    evo_substitution_prior,
                                                                    route_bank, sidechain_environment,
                                                                    backbone_geometry

    For the one-argument family the SHAPE of that argument is undocumented and differs - a list of
    changes, one change, or {"changes": [...]} - so each shape is tried and the one the adapter
    actually answers is used and named in the output. Trying is legitimate here: a wrong shape raises
    or returns nothing, and nothing is scored from it.
    """
    import inspect
    out = []
    for nm in ("call", "tool_call", "handle", "handle_batch", "handler"):
        f = getattr(mod, nm, None)
        if not callable(f):
            continue
        try:
            ps = list(inspect.signature(f).parameters.values())
        except (TypeError, ValueError):
            continue
        names = [p.name.lower() for p in ps]
        if "gene" in names:
            def kw(chs, f=f, names=names):
                res = []
                for c in chs:
                    kwargs = {"gene": c["gene"], "position": c["position"]}
                    if "ref_aa" in names:
                        kwargs["ref_aa"] = c.get("ref_aa")
                    if "alt_aa" in names:
                        kwargs["alt_aa"] = c["alt_aa"]
                    if "cell_line" in names:
                        kwargs["cell_line"] = "HAP1"
                    res.append(_try(f, kwargs=kwargs))
                return res
            out.append((f"{nm}(gene=...)", kw))
            continue
        out.append((f"{nm}(list)", lambda chs, f=f: _batch(f, chs)))
        out.append((f"{nm}(one change)", lambda chs, f=f: [_try(f, args=(c,)) for c in chs]))
        out.append((f"{nm}(changes=...)",
                    lambda chs, f=f: _batch(f, chs, wrap=lambda l: {"changes": l})))
    return out


def _try(f, args=(), kwargs=None):
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return f(*args, **(kwargs or {}))
    except Exception:
        return None


def _flatten(got, n):
    if isinstance(got, dict):
        for k in ("results", "verdicts", "entries", "answers"):
            if isinstance(got.get(k), list):
                got = got[k]
                break
        else:
            got = [got]
    return got if isinstance(got, list) and len(got) == n else None


def _batch(f, chs, wrap=lambda l: l):
    got = _flatten(_try(f, args=(wrap(chs),)), len(chs))
    if got is not None:
        return got
    return [_flatten(_try(f, args=(wrap([c]),)), 1) for c in chs] and \
           [(_flatten(_try(f, args=(wrap([c]),)), 1) or [None])[0] for c in chs]


# Field names that are the skill's OWN severity estimate, in the order we prefer them. A name is
# matched at any nesting depth. The list was built by reading what the ten adapters actually return
# (tick 12), not guessed: an earlier version looked only at top-level keys called "score" and
# concluded that one adapter of ten emitted a number, when six do and most of them nest it.
SEVERITY_KEYS = (
    "score", "severity", "penalty", "damage",
    # `damage_order_score` added 2026-12-02 (D-148). sidechain_environment publishes it next to
    # `damage_order_score_is_not_a_probability`, so it is explicitly an ORDERING and nothing more,
    # which is what a Spearman measure needs. It was ignored only because the key was absent here.
    # Reading it changes NO number on the validation box: that skill reports `fires: false` on 343 of
    # the 346 validation changes, so there are 3 points to be had and none to be reported.
    "damage_order_score",
    "subst_logodds_bits", "prior_log2_odds", "jsd_bits", "llr",
)
# Fields that must never be used as a severity: they are metadata, or the skill's own validation
# metrics reported alongside its answer, which say nothing about THIS change.
NOT_SEVERITY = ("position", "canonical_position", "n_", "cut", "validation", "panel_rows",
                "confidence_detail", "_count", "fatal_rate", "auroc", "deg", "plddt")


def flat_numbers(obj, pre="", depth=0, out=None):
    """Every numeric field in a returned result, flattened to dotted names."""
    if out is None:
        out = {}
    if depth > 3:
        return out
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, bool):
                out[pre + k] = 1.0 if v else 0.0
            elif isinstance(v, (int, float)):
                out[pre + k] = float(v)
            elif isinstance(v, (dict, list)):
                flat_numbers(v, pre + k + ".", depth + 1, out)
    elif isinstance(obj, list) and obj:
        flat_numbers(obj[0], pre + "0.", depth + 1, out)
    return out


# The forms a skill uses to say "I am not answering this one". Surveyed across all ten adapters on
# 2026-12-02: physics_verdict writes verdict UNDETERMINED, propagate writes abstain true with an
# abstain_reason, scorability writes verdict unknown_row, and two reason codes (abstain_plddt,
# abstain_no_call) appear beside them. A skill that declines is doing the right thing; what is wrong
# is scoring its declining as if it were a prediction, which is exactly what this project did to
# physics_verdict for every continuous number it reported before D-119.
ABSTAIN_VERDICTS = ("undetermined", "unknown_row", "no_call", "insufficient", "abstain")


def committed(obj):
    """Did the skill actually commit to an answer for this change?

    False when it declined, by any of the forms above. This is NOT the same as `is_error`: an error is
    the skill failing, an abstention is the skill working correctly and saying it does not know. Both
    must be excluded from a correlation, for different reasons, and only the second should be counted
    as coverage the skill chose to give up.
    """
    if not isinstance(obj, dict) or is_error(obj):
        return False
    if obj.get("abstain") is True or obj.get("abstained") is True:
        return False
    for key in ("verdict", "call", "status", "answer"):
        v = obj.get(key)
        if isinstance(v, str) and any(a in v.lower() for a in ABSTAIN_VERDICTS):
            return False
    return True


BOOTSTRAP_RESAMPLES = 10000
"""Why 10,000 and not 300 (D-161, measured, not chosen by habit).

Every interval reported in this session used 300 resamples, inline in whichever script needed one.
Measured on physics_verdict's 146 validation points, across five seeds, the spread of each endpoint -
max minus min, i.e. how much the interval depends on a number nobody chose deliberately:

    resamples      lo spread   hi spread   seconds
          300         0.0278      0.0143       0.3
         1000         0.0143      0.0146       0.9
         3000         0.0104      0.0067       2.9
        10000         0.0036      0.0024       9.6     (five seeds, so ~2s per interval)

At 300 the lower endpoint moves by nearly THREE HUNDREDTHS between seeds, so quoting it to three
decimals - as "[+0.203, +0.501]" did - asserts precision the method does not have. At 10,000 the
spread is under half a hundredth and two decimals are safe. Two seconds is not a reason to publish a
digit that is noise.
"""


def spearman(xs, ys):
    """Spearman's rank correlation, with tied values sharing their average rank.

    Average ranks are what make a tie block merely DILUTE a correlation rather than corrupt it, which
    is the property D-157 leaned on when 127 of 346 severities turned out to be the same number.
    """
    n = len(xs)
    if n < 8:
        return None

    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    sy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if sx == 0 or sy == 0:
        return 0.0
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / (sx * sy)


def spearman_ci(pairs, resamples=None, seed=0, lo_q=0.025, hi_q=0.975):
    """A percentile bootstrap interval for Spearman, at the measured-stable resample count."""
    import random as _random
    if len(pairs) < 8:
        return (float("nan"), float("nan"))
    n = resamples or BOOTSTRAP_RESAMPLES
    r = _random.Random(seed)
    out = []
    for _ in range(n):
        q = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        v = spearman([a for a, _b in q], [b for _a, b in q])
        if v is not None and v == v:
            out.append(v)
    if not out:
        return (float("nan"), float("nan"))
    out.sort()
    return (out[int(lo_q * len(out))], out[int(hi_q * len(out)) - 1])


def enough_variation(values, min_distinct=5, min_share=0.02):
    """Is this predictor varied enough for a correlation to mean anything?

    WHY THIS GUARD EXISTS (D-148). `sidechain_environment` publishes `damage_order_score` on every
    change, but reports `fires: false` on 343 of the 346 validation changes - and on those 343 the
    score is a SINGLE CONSTANT (SD 0.0000, one distinct value in each non-firing group). Scoring it
    over the full set would report a 3-point signal diluted by 343 ties, which is worse than not
    reading the key at all: it would look like a measured near-zero rather than like no measurement.

    A rank correlation is undefined on a constant and meaningless on something close to one. So a
    predictor qualifies only if it takes at least `min_distinct` distinct values AND they are at least
    `min_share` of its length. Returns (ok, n_distinct) so the caller can say WHY it was skipped.
    """
    vals = [v for v in values if v is not None]
    if not vals:
        return False, 0
    d = len(set(vals))
    ok = d >= min_distinct and d >= min_share * len(vals)
    # A DOMINANT TIE BLOCK defeats the distinct-value test (D-157). physics_verdict scores exactly
    # 0.000 on 77 of NF1's 175 changes - 44 per cent, one value - yet reports 21 distinct values
    # overall, so the count-based test above passes it. Inside a tie that size the ordering is
    # arbitrary, and 15 of NF1's 26 FATAL changes live in that block: the skill is silent on 58 per
    # cent of the lethal changes while recording a number for them. A severity of exactly zero on
    # half a gene is an abstention wearing a number's clothes, and it is why NF1's top-k MCC is
    # NEGATIVE (-0.0482) while its Spearman is POSITIVE (+0.2461).
    biggest = max(collections.Counter(vals).values())
    if biggest > 0.33 * len(vals):
        ok = False
    return ok, d


def as_dict(obj):
    """An adapter's answer as a dict, parsing a JSON STRING return if that is what it gave.

    WHY (D-150). Two skills were recorded in D-149 as abstaining SILENTLY, returning bare `None`. That
    was wrong, and the error was this function's absence. `evo_conservation.tool_call` and
    `route_bank.call` both return a JSON **string** - their own docstring says "the JSON string the
    harness hands back to the agent" - and the harness only ever looked at dicts, so everything in them
    was discarded, including a working prediction.

    Called with one change, evo_conservation returns `score: 0.41064` with `verdict:
    "tolerated_by_evolution"`, a `reason`, and a `confidence.basis` naming 140 vertebrate species. It is
    not silent and it is not abstaining; it was unreadable. route_bank returns an `error` saying it
    needs a `cell_line` argument the harness never passes, plus `why_no_ranking_is_returned` - an
    articulate refusal, also discarded.

    A skill that answers in text is still answering. Parsing it here costs one call and recovers both.
    """
    if isinstance(obj, dict):
        return obj
    if isinstance(obj, str):
        t = obj.strip()
        if t.startswith("{") and t.endswith("}"):
            try:
                got = json.loads(t)
            except ValueError:
                return None
            return got if isinstance(got, dict) else None
    return None


def ordered_number_of(obj):
    """The skill's ordering for this change, for a THRESHOLD-FREE measure, or None.

    WHY THIS EXISTS SEPARATELY FROM `committed_number_of`. D-120 added the abstention filter so that a
    skill declining to answer was not scored as if it had predicted. That was right for LABEL metrics.
    Applied to a correlation it is wrong, and it was silently discarding a real predictor:
    `evo_substitution_prior` returns `score: -2.3387` AND `verdict: "NO_CALL_BY_EVOLUTIONARY_PRIOR"`,
    and says in its own output why - "this skill declines to call fatal or tolerated. Its ordering is
    reported as `score` for a threshold-free measure ... a binary call would assert more than has been
    measured." Declining a THRESHOLD is not declining an ORDERING, and Spearman needs only the latter.

    So: a skill is orderable here unless it errored or set `abstain`/`abstained` true - a positive claim
    of no information. A verdict of `no_call` alone does not disqualify it, because that verdict is
    about the binary label this function does not use.
    """
    if not isinstance(obj, dict) or is_error(obj):
        return None
    if obj.get("abstain") is True or obj.get("abstained") is True:
        return None
    # A SELF-DECLARED NON-CALL IS NOT AN ORDERING (D-159). This function was added for
    # evo_substitution_prior, which declines a THRESHOLD while publishing a genuine ordering and says
    # so: "Its ordering is reported as `score` for a threshold-free measure." physics_verdict is the
    # opposite case and also says so, in its own abstained rows: "The score 0.00 is reported but NOT
    # used as a call; abstained rows are predicted negative." Including those rows pulled 146 of NF1's
    # 175 changes into a correlation as non-calls - which is why ordered gave +0.2180 against
    # committed's +0.3513 on that box. So: a row carrying an explicit `abstained` reason, or
    # confidence "none", is not orderable, whatever number it prints beside it.
    if str(obj.get("confidence")).lower() == "none":
        return None
    for r in (obj.get("reasons") or ()):
        if isinstance(r, dict) and str(r.get("term")).lower() == "abstained":
            return None
    return number_of(obj)


def committed_number_of(obj):
    """`number_of`, but None when the skill declined rather than answered.

    USE IT ALONGSIDE `number_of`, NEVER INSTEAD OF IT, and this is not a style preference. Declining a
    VERDICT is not the same as declining a RANKING, and the two skills that abstain most do it for
    opposite reasons:

      physics_verdict writes verdict UNDETERMINED when it has no structural input at all - no pLDDT,
      no RSA. Its `score` there is computed without the thing it reasons from, and on the validation
      genes those changes correlate at -0.03 against +0.41 for the ones it answered (D-119). Excluding
      them is right: the number is not about the residue.

      evo_substitution_prior writes verdict NO_CALL_BY_EVOLUTIONARY_PRIOR on every change, while
      supplying a `score` with an explicit `score_direction` naming this module's own convention. It is
      declining to call a change fatal or tolerated, not declining to order it. For a Spearman the
      ordering is the whole of what is wanted, so excluding it discards a real measurement - and its
      honest result, no signal, is the same either way.

    So a caller that reports only the committed number will understate the second skill and a caller
    that reports only the raw number will overstate the first. Report both with their coverage, which
    is what D-093 settled for the binary case and D-119 extended to the continuous one.
    """
    return number_of(obj) if committed(obj) else None


def number_of(obj):
    """The skill's own severity for this change, higher meaning more damaging, or None.

    Why a threshold-free measure is the one that matters here: ffff-val's held-out set is stratified
    2:1 towards fatal (D-061) while these proteins' MEASURABLE fatal rates are 11.6 to 24.4 per cent,
    so a skill whose cut is calibrated to the real prior must call most changes tolerated and its
    binary coefficient understates it. AUROC asks only whether the skill ORDERS fatal above tolerated.
    A box can fix a threshold afterwards; it cannot fix an ordering.
    """
    if not isinstance(obj, dict) or is_error(obj):
        return None
    nums = flat_numbers(obj)
    for want in SEVERITY_KEYS:
        for k, v in nums.items():
            leaf = k.split(".")[-1].lower()
            if leaf != want:
                continue
            if any(bad in k.lower() for bad in NOT_SEVERITY):
                continue
            # log-odds of TOLERANCE run the other way; a prior in favour of a substitution being
            # ordinary is evidence AGAINST it being fatal, so the sign is flipped.
            return -v if leaf in ("prior_log2_odds", "subst_logodds_bits") else v
    return None


def auroc(scored):
    """scored: [(number, is_fatal)]. The share of fatal/tolerated pairs the skill orders correctly."""
    pos = [x for x, y in scored if y]
    neg = [x for x, y in scored if not y]
    if not pos or not neg:
        return float("nan")
    wins = ties = 0
    for a in pos:
        for b in neg:
            if a > b:
                wins += 1
            elif a == b:
                ties += 1
    return (wins + 0.5 * ties) / (len(pos) * len(neg))


def is_error(obj):
    """An adapter's refusal-to-parse, which must never be counted as an answer.

    This cost three wrong readings. An adapter handed the wrong argument shape returns something like
    {"error": "the request must be a JSON object with a 'changes' list"}, and a scorer that counts
    "did a dict come back" counts that as a response. backbone_geometry was reported at 4% coverage
    and then at "severity on 0 of 760" on exactly this basis, when the truth was that I was calling it
    wrongly and tallying its complaints.
    """
    if not isinstance(obj, dict):
        return False
    if "error" in obj and obj.get("error"):
        return True
    keys = {k.lower() for k in obj}
    return keys and keys <= {"error", "errors", "message", "detail", "problem", "problems"}


def verdict_of(obj):
    """Pull a call out of whatever shape came back; None means the skill made no call.

    PARSE A JSON STRING BEFORE SCANNING IT (D-203). `as_dict` was added in tick 87 because some skills
    return their result as a JSON *string* rather than a dict - and it was wired into number_of and
    ordered_number_of but NOT into this function, its sibling. The consequence was not a missing value
    but a WRONG one: a JSON string falls through to the bare-string branch below, which searches the
    WHOLE serialised blob for "FATAL", including the free-text `reason`. evo_conservation's reason ends
    "this skill cannot tell a tolerated change from an edit that never happened" and its measure text
    mentions fatal rates, so all 125 of its results - 94 of them saying `tolerated_by_evolution` and 15
    saying `no_evolutionary_evidence` - were scored as FATAL calls. That produced a prediction with no
    variance, an undefined MCC, and a conclusion in D-200 that the skill emitted a degenerate output.
    The skill was fine. The scorer read prose as a verdict.
    """
    if obj is None or is_error(obj):
        return None
    if isinstance(obj, str):
        parsed = as_dict(obj)
        if isinstance(parsed, dict):
            return verdict_of(parsed)       # a structured answer, read structurally
    if isinstance(obj, dict):
        for k in ("verdict", "call", "prediction", "label", "outcome", "classification"):
            if k in obj and obj[k] is not None:
                t = str(obj[k]).upper()
                if "FATAL" in t or "DAMAG" in t or "DELETER" in t:
                    return FATAL
                if "TOLERAT" in t or "BENIGN" in t or "NEUTRAL" in t:
                    return TOLERATED
                return None
        for k in ("results", "verdicts", "entries", "answer", "result", "report"):
            v = obj.get(k)
            if isinstance(v, list) and v:
                return verdict_of(v[0])
            if isinstance(v, dict):
                got = verdict_of(v)
                if got is not None:
                    return got
        # last resort: a bare string anywhere obvious
        for k in ("summary", "status", "decision"):
            t = str(obj.get(k, "")).upper()
            if "FATAL" in t or "DAMAG" in t:
                return FATAL
            if "TOLERAT" in t or "BENIGN" in t:
                return TOLERATED
    if isinstance(obj, str):
        t = obj.upper()
        if "FATAL" in t or "DAMAG" in t:
            return FATAL
        if "TOLERAT" in t or "BENIGN" in t:
            return TOLERATED
    return None


def score_one(name, rel, cases, verbose=False):
    path = os.path.join(SKILLS, rel)
    if not os.path.isfile(path):
        # adapters live in two places; try the other one before declaring it missing
        alt = (os.path.join(SKILLS, "adapters", os.path.basename(rel))
               if os.sep not in rel else os.path.join(SKILLS, os.path.basename(rel)))
        if os.path.isfile(alt):
            path = alt
        else:
            return {"skill": name, "status": "no adapter file at either location"}
    try:
        mod = load(path)
    except Exception as e:
        return {"skill": name, "status": f"import failed: {type(e).__name__}: {str(e)[:90]}"}
    ways = as_call(mod)
    if not ways:
        return {"skill": name, "status": "no recognised entry point "
                                        "(call/handle/handle_batch/handler/tool_call)"}
    # PASS cell_line (D-205). route_bank requires it - "bad arguments: 'cell_line'. Required: gene,
    # position, ref_aa, alt_aa, cell_line" - and this function never sent it, so that skill returned an
    # error for all 125 changes and was reported as "returned a result for every change but committed
    # to neither label". It was never called correctly. With cell_line it returns candidate_routes,
    # vetoed_routes, lookalikes and a disclosure; it still emits no label and no number, deliberately,
    # because "the lethality oracle in this box is a log fold change table, which carries no
    # information about which death route was taken... a number here would be read as evidence and
    # would be invention". So this changes no score - measured: no skill gains or loses a call or a
    # number - but it changes the reported REASON from our error to their abstention, which is the
    # difference between a skill that cannot answer and a skill we failed to ask.
    # HAP1 is not a guess: the validation box's tables name exactly one cell line, and `scorability`
    # independently reports cell_lines_in_table = ['HAP1'] with cell_line_used = 'HAP1'.
    changes = [{"gene": c["gene"], "position": c["position"], "ref_aa": c["ref_aa"],
                "alt_aa": c["alt_aa"], "cell_line": DEFAULT_CELL_LINE} for c in cases.values()]
    ids = list(cases)
    best, how = None, ""
    for label, fn in ways:
        got = fn(changes)
        if not isinstance(got, list) or len(got) != len(changes):
            continue
        if all(is_error(r) for r in got):
            continue                      # the adapter rejected this argument shape outright
        n = sum(1 for r in got if verdict_of(r) is not None)
        if best is None or n > best[0]:
            best, how = (n, got), label
        if n == len(changes):
            break
    if best is None:
        return {"skill": name, "status": f"no calling convention returned one result per change "
                                         f"(tried: {', '.join(l for l, _ in ways)})"}
    got = best[1]

    per_gene, called, ranked = {}, 0, []
    for cid, res in zip(ids, got):
        num = number_of(res)
        if num is not None:
            ranked.append((num, cases[cid]["outcome"] == FATAL))
        v = verdict_of(res)
        if v is None:
            continue
        called += 1
        g = cases[cid]["gene"]
        per_gene.setdefault(g, []).append((v, cases[cid]["outcome"]))
    if not called:
        return {"skill": name, "coverage": 0.0, "auroc": auroc(ranked) if ranked else float("nan"),
                "n_ranked": len(ranked),
                "status": f"ran via {how} and returned a result for every change, but committed to "
                          f"neither fatal nor tolerated on any of them"}
    mccs, bases, below_floor = [], [], []
    for g, pairs in sorted(per_gene.items()):
        tp = sum(1 for p, t in pairs if p == FATAL and t == FATAL)
        fp = sum(1 for p, t in pairs if p == FATAL and t == TOLERATED)
        fn_ = sum(1 for p, t in pairs if p == TOLERATED and t == FATAL)
        tn = sum(1 for p, t in pairs if p == TOLERATED and t == TOLERATED)
        ok, why = meets_floor(pairs)
        if not ok:
            below_floor.append(f"{g}: {why}")
            continue                     # the box withholds this coefficient; so do we (D-293)
        m = mcc(tp, tn, fp, fn_)
        if m == m:
            mccs.append(m)
        # the uninformed answer ON THE SAME CHANGES: call everything fatal
        n_f = sum(1 for _p, t in pairs if t == FATAL)
        b = mcc(n_f, 0, len(pairs) - n_f, 0)
        bases.append(b if b == b else 0.0)
    return {"skill": name, "status": "scored", "how": how, "coverage": called / len(changes),
            "n_called": called, "n_total": len(changes),
            "auroc": auroc(ranked) if ranked else float("nan"), "n_ranked": len(ranked),
            "mcc": sum(mccs) / len(mccs) if mccs else float("nan"),
            "below_floor": below_floor,
            "base": sum(bases) / len(bases) if bases else float("nan"),
            "genes": len(per_gene)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skill", default="", help="score one skill by name")
    a = ap.parse_args()
    if not os.path.isdir(VAL):
        raise SystemExit("ffff-val does not exist; build it with harness/build_val_box.py")
    cases = truth()
    genes = sorted({c["gene"] for c in cases.values()})
    print(f"Scoring on ffff-val (the VALIDATION box), never the test box.")
    print(f"{len(cases)} labelled missense held-out changes over {len(genes)} proteins: "
          f"{', '.join(genes)}")
    nf = sum(1 for c in cases.values() if c['outcome'] == FATAL)
    print(f"of them {nf} fatal and {len(cases) - nf} tolerated\n")
    items = [(a.skill, ADAPTERS[a.skill])] if a.skill else sorted(ADAPTERS.items())
    rows = [score_one(n, r, cases) for n, r in items]
    w = max(len(r["skill"]) for r in rows) + 1
    print(f"{'skill':<{w}} {'coverage':>9} {'called':>7} {'MCC':>8} {'uninformed':>11} "
          f"{'margin':>8} {'AUROC':>7} {'ranked':>7}")
    print("-" * (w + 64))
    scored = [r for r in rows if r.get("status") == "scored"]
    def rank(r):
        m = r.get("mcc")
        return -m if isinstance(m, float) and m == m else 9.0      # unscored and NaN sort last
    for r in sorted(rows, key=rank):
        au = r.get("auroc"); nr = r.get("n_ranked") or 0
        aus = f"{au:>+7.3f}" if isinstance(au, float) and au == au else f"{'-':>7}"
        if r.get("status") != "scored":
            print(f"{r['skill']:<{w}} {'-':>9} {'-':>7} {'-':>8} {'-':>11} {'-':>8} {aus} {nr:>7}"
                  f"   {r['status'][:70]}")
            continue
        if r["mcc"] != r["mcc"] and r.get("below_floor"):
            # ineligible under the box's floor, not a degenerate number (D-293)
            print(f"{r['skill']:<{w}} {100 * r['coverage']:>8.1f}% {r['n_called']:>7} "
                  f"{'withheld':>8} {'-':>11} {'-':>8} {aus} {nr:>7}")
            for reason in r["below_floor"]:
                print(f"{'':<{w}} {'':>8}  below the box's floor - {reason}")
            continue
        print(f"{r['skill']:<{w}} {100 * r['coverage']:>8.1f}% {r['n_called']:>7} "
              f"{r['mcc']:>+8.3f} {r['base']:>+11.3f} {r['mcc'] - r['base']:>+8.3f} {aus} {nr:>7}")
    print("-" * (w + 64))
    print(f"\n{len(scored)} of {len(rows)} adapters produced a score.")
    print("`uninformed` is call-everything-fatal ON THE CHANGES THAT SKILL CHOSE TO CALL, so a skill")
    print("that only answers where the answer is easy is compared against an equally easy baseline.")
    print("AUROC is the threshold-free reading and the fairer one: 0.500 is chance, and it asks only")
    print("whether the skill ORDERS fatal changes above tolerated ones. It matters here because this")
    print("box's held-out set is stratified 2:1 towards fatal while these proteins' measurable fatal")
    print("rates are 11.6 to 24.4 per cent, so a skill calibrated to the real prior is forced to call")
    print("most changes tolerated and its binary MCC understates it. A box can fix a threshold; it")
    print("cannot fix an ordering.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
