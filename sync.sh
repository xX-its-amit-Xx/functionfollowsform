#!/usr/bin/env bash
# Regenerate the dashboard from every folder, deploy it, and commit whatever changed.
# Run from the repository root:  bash sync.sh ["commit message"]
set -euo pipefail
cd "$(dirname "$0")"
python -P groundtruth/validate.py
# Never publish or commit while any box leaks its answers. The audit prints what it cannot prove
# as well as what it can; read that section, do not just trust the exit status.
for box_dir in starter/sandboxes/ffff-*; do
  [ -d "$box_dir" ] || continue
  box="$(basename "$box_dir")"
  case "$box" in *backup*|*bak*) continue ;; esac
  if [ -d "starter/sandboxes/$box/private" ]; then
    # `|| true` is load-bearing under `set -euo pipefail` (line 4): pipefail propagates a non-zero
    # from ANY component, so once leak_audit.py gained a non-zero "could not audit" exit, THIS
    # pipeline became fatal and killed the script two lines before the handling below. That is the
    # third layer of one mistake (D-476): the guard's exit code, then the capture form, then every
    # pipeline that already contained it. A change to an exit code reaches every caller, including
    # the ones that only pipe its output.
    python -P harness/leak_audit.py --box "$box" | tail -3 || true
    # THREE OUTCOMES, not two (D-476). This line used to treat ANY non-zero exit as a leak. On
    # 2026-12-08 the audit gained a guard that refuses to scan a box whose label key it cannot find,
    # and that BLOCKED THE FIRST BUILD IN 240 TICKS on ffff-proto, which legitimately has no
    # per-change labels. 4 of the 11 boxes here are in that state (ffff-proto, ffff-skeleton and two
    # stage3-test fixtures), so "could not audit" is normal for some and must stop nothing - while
    # never being silently read as "clean", which is exactly what it was before the guard existed.
    # `cmd; _la=$?` does NOT work here: this file runs under `set -euo pipefail` (line 4), so a
    # non-zero exit kills the script before the assignment. The original `cmd || { ... }` worked for
    # exactly that reason - `||` suspends set -e. So capture through `||`, which keeps that property.
    # This cost a second failed build after the first fix looked right (D-476).
    _la=0; python -P harness/leak_audit.py --box "$box" > /dev/null || _la=$?
    case "$_la" in
      0) : ;;
      2) echo "  NOT AUDITED: $box has no label key this audit understands - see its output above." ;;
      *) echo "LEAK in $box: stopping"; exit 1 ;;
    esac
  fi
done
# The glob is ffff-* and NOT ffff-proto*. After the proto4 incident - the organizers received our
# private archive and could not find the sandbox, because the mirror listed boxes by name - this was
# changed from a hardcoded list to a glob. The glob was then written to the names that happened to
# exist, so ffff-val, the validation box, was invisible to our own repo for a day. A glob fitted to
# today's names is the same bug as a list. Boxes live in starter/, which is an embedded clone of the
# ORGANIZERS' repository: our commits cannot carry anything inside it, so this mirror is the only copy
# of a box that exists in our own history.
python -P - <<'PY'
import glob, shutil, os
skip={"private","local",".broadbox","__pycache__","runs"}
for s in sorted(glob.glob("starter/sandboxes/ffff-*")):
    if not os.path.isdir(s):
        continue
    box = os.path.basename(s)
    if "backup" in box or "bak" in box:
        continue
    d = os.path.join("sandboxes", box)
    if os.path.isdir(d):
        shutil.rmtree(d)
    shutil.copytree(s, d, ignore=lambda p, n: [x for x in n if x in skip or x.endswith((".tar.gz", ".pyc"))])
print("sandboxes mirrored without private/")
PY
python -P dashboard/build_status.py

# DEPLOY, THEN PROVE IT IS LIVE, THEN RETRY ONCE. (D-185.)
# Twice - ticks 114 and 122 - `wrangler deploy` reported "No updated asset files to upload" and the
# worker went on serving the previous page; a second deploy fixed it both times. Every tick before
# that verified by hand, which means earlier ticks may simply have been lucky. So: stamp the page with
# a hash of its own content, deploy, fetch the live page, and look for that stamp. One retry, then a
# loud failure - a silent stale deploy is the failure mode this exists to catch.
python -P - <<'STAMP'
import hashlib, re, pathlib
p = pathlib.Path("dashboard/public/slider.html")
s = re.sub(r"<!--build:[0-9a-f]{12}-->\s*$", "", p.read_text(encoding="utf-8"))
h = hashlib.md5(s.encode("utf-8")).hexdigest()[:12]
p.write_text(s.rstrip() + f"\n<!--build:{h}-->\n", encoding="utf-8")
pathlib.Path(".git/LAST_BUILD_ID").write_text(h, encoding="utf-8")
print(f"stamped slider.html build:{h}")
STAMP
BUILD_ID="$(cat .git/LAST_BUILD_ID)"
deploy_and_check() {
  ( cd dashboard && npx wrangler deploy | tail -2 )
  sleep 6
  curl -s --max-time 25 "https://ffff-dev-dashboard.ashenoy000.workers.dev/slider?cb=$$$RANDOM" \
    | grep -q "build:${BUILD_ID}"
}
if deploy_and_check; then
  echo "deploy verified live (build:${BUILD_ID})"
elif deploy_and_check; then
  echo "deploy verified live on the SECOND attempt (build:${BUILD_ID}) - the known stale-asset case"
else
  echo "DEPLOY NOT VERIFIED: the live page does not carry build:${BUILD_ID} after two attempts." >&2
  echo "The commit below still records what was attempted; the page may be stale." >&2
fi
# ---------------------------------------------------------------- what the stamp cannot tell you
# ADDED 2026-12-08 (D-469). The check above fetches /slider ONLY and looks for a stamp. Two gaps, both
# of which have actually bitten:
#   - index.html has NEVER been verified by this script (D-331). It is the page a reader lands on, and
#     on 2026-12-08 it was the page carrying a misleading claim about the headline figure.
#   - the stamp is a CONTENT HASH written at build time, so between builds a repo file carries the hash
#     of its own older content. At tick 449 the live and repo stamps were identical while the files
#     differed by 4,820 bytes and one entire panel, and I nearly reported that as "in sync" (D-449).
# So compare CONTENT, for both pages, which is what the question actually is. This WARNS and never
# blocks, like every other guard in this file: a mismatch is information, and refusing to finish a
# deploy over it would make the guard more dangerous than the gap. The checker is run standalone and
# has been exercised independently (ticks 450, 460, 469), which is why adding it here is not the
# untested-guard-in-the-deploy-path risk that D-322 warns about.
if [ -f harness/check_live_matches_repo.py ]; then
  echo "  content check (the stamp cannot answer this):"
  python -P harness/check_live_matches_repo.py 2>&1 | sed 's/^/  /' || true
fi
# ---------------------------------------------------------------- validation-box drift guard
# ffff-val exists so a skill can be tuned without touching the test box. That only works while it
# MIRRORS the test box's structure. On 2026-12-02 it had silently fallen six changes behind: it was
# missing `silent_control` and `mechanism_prior` entirely and had no guide_edits.csv, so the bystander
# fields did not exist there either - three of the box's most informative purchases, absent from the
# only box a skill is allowed to be tuned on. Nothing failed; it just quietly validated against a
# different box. So every sync now says so.
python -P - <<'PYDRIFT'
import json, os, sys
test = "starter/sandboxes/ffff-proto6"
val = "starter/sandboxes/ffff-val"
if not (os.path.isdir(test) and os.path.isdir(val)):
    sys.exit(0)
def ev(p):
    d = json.load(open(os.path.join(p, "sandbox.json"), encoding="utf-8"))
    return set(d["experiment"]["request_schema"]["properties"]["evidence"]["enum"])
def files(p):
    d = os.path.join(p, "private")
    return set(os.listdir(d)) if os.path.isdir(d) else set()
missing_ev = ev(test) - ev(val)
# the test box's own target case lists are SUPPOSED to be absent from the validation box
own = {f for f in files(test) if f.endswith("_cases.json")}
missing_f = (files(test) - files(val)) - own
if missing_ev or missing_f:
    print("  DRIFT: ffff-val is behind ffff-proto6 and must be rebuilt before any tuning.")
    if missing_ev:
        print(f"    evidence types the validation box does NOT sell: {sorted(missing_ev)}")
    if missing_f:
        print(f"    private tables it does not have: {sorted(missing_f)}")
    print("    fix: python -P harness/build_val_box.py")
else:
    print("  ffff-val mirrors ffff-proto6's purchases and tables.")

# THE GENERAL VERSION OF THE SAME CHECK (D-217). The two tests above were each written for a drift we
# had already found - a missing purchase, a missing private table - so neither saw the next one: on
# 2026-12-03 ffff-val's examples/submission.json was missing `mechanism.mechanisms` and
# `mechanism.alternatives`, the ONLY two fields `mechanism_reasoning` declares it `reads`. An agent
# following the validation box's own worked example would produce an answer the judged result cannot
# grade, and the example would not tell it so. A guard fitted to the instance it was written for is the
# same bug as a glob fitted to today's filenames, which this file warns about sixty lines above. So
# this asks the general question: does each box's example answer carry every field its own results say
# they read? It needs no list of fields, and it will catch the next one of these too.
def _reads_fields(bp):
    d = json.load(open(os.path.join(bp, "sandbox.json"), encoding="utf-8"))
    want = {}
    for r in (d.get("results") or []):
        for ref in (r.get("reads") or []):
            if "." in ref:
                blk, field = ref.split(".", 1)
                want.setdefault(blk, {}).setdefault(field, []).append(r.get("name") or "?")
    return want
for _bp, _label in ((test, "ffff-proto6"), (val, "ffff-val")):
    _f = os.path.join(_bp, "examples", "submission.json")
    if not os.path.isfile(_f):
        print(f"  {_label}: no examples/submission.json to check")
        continue
    _ex = json.load(open(_f, encoding="utf-8"))
    _missing = []
    for _blk, _fields in _reads_fields(_bp).items():
        _have = _ex.get(_blk)
        if not isinstance(_have, dict):
            _missing.append((_blk, "<the whole block>",
                             sorted({n for ns in _fields.values() for n in ns})))
            continue
        for _field, _res in sorted(_fields.items()):
            if _field not in _have:
                _missing.append((_blk, _field, sorted(set(_res))))
    if _missing:
        print(f"  EXAMPLE-ANSWER DRIFT in {_label}: its examples/submission.json omits "
              f"{len(_missing)} field(s) that its own results declare they read.")
        for _blk, _field, _res in _missing:
            print(f"    {_blk}.{_field} - read by {', '.join(_res)}")
        print("    An agent following this example produces an answer those results cannot score.")
    else:
        print(f"  {_label}: its example answer carries every field its results read.")
PYDRIFT

# ---------------------------------------------------------------- retracted-claim guard
# WHY (D-327). At tick 243 the dashboard was found asserting a claim retracted two ticks earlier: that
# the box's stated labelling rule was wrong, when our own builder's threshold was. The correction had
# gone into every record EXCEPT the artifact a reader opens, and stood published for three ticks. The
# content-change guard below could not catch it - it counts commits since the page changed, and the
# page had not changed, which was the problem rather than the signal. This is the mechanical half of
# the rule I wrote in response, because this session has twice shown that an intention I must remember
# is not a fix. It cannot judge whether a claim is true; it enforces that a claim explicitly retracted
# in aiscientist/RETRACTED-CLAIMS.tsv stays out of every published artifact. Warns, never blocks.
if [ -f aiscientist/RETRACTED-CLAIMS.tsv ]; then
  _rc_hits=0
  while IFS=$(printf "	") read -r _d _phrase _rest; do
    case "$_d" in ""|"#"*) continue;; esac
    [ -z "$_phrase" ] && continue
    # SCOPE support (D-509): a sentinel row may carry `SCOPE:<substring>` in a later column, which
    # limits it to paths containing that substring. D-501's retraction holds for the validation box's
    # genes only, and without this the guard cries wolf on every test box - which is how D-328
    # happened: a guard that fires on correct content trains its author to ignore it.
    case "$_rest" in
      *SCOPE:*) _scope=$(printf '%s' "$_rest" | sed 's/.*SCOPE:\([^ 	]*\).*/\1/');;
      *) _scope="";;
    esac
    for _pub in dashboard/public/*.html; do
      [ -f "$_pub" ] || continue
      case "$_pub" in *"$_scope"*) ;; *) continue;; esac
      # FLATTEN BEFORE MATCHING (D-509). This was `grep -qF "$_phrase" "$_pub"`, a LITERAL match
      # against a file whose prose is hard-wrapped, so any sentinel longer than a few words straddled
      # a line break and was invisible. Proved, not suspected: at HEAD~16 the D-501 sentinel sat in
      # the committed validation-box instructions and a literal match found nothing while a
      # whitespace-normalised match found it. Every "none appear in any published artifact" this
      # guard printed was weaker than it read as.
      if tr -s '[:space:]' ' ' < "$_pub" 2>/dev/null | grep -qF "$_phrase"; then
        echo "  RETRACTED CLAIM REPUBLISHED in $_pub ($_d): \"$_phrase\""
        _rc_hits=$((_rc_hits + 1))
      fi
    done
  done < aiscientist/RETRACTED-CLAIMS.tsv
  if [ "$_rc_hits" -eq 0 ]; then
    _rc_n=$(grep -cv "^#\|^$" aiscientist/RETRACTED-CLAIMS.tsv 2>/dev/null)
    echo "  retracted claims: none of the $_rc_n sentinels appear in any published artifact."
  fi
  # ADDED 2026-12-08 (D-471). The loop above covers PUBLISHED artifacts only. At tick 471 the backlog
  # was found asserting a retracted claim as a LIVE open item, 147 ticks after the archive corrected
  # it. A retracted claim on the dashboard misinforms a reader; one in the records MISDIRECTS WORK.
  # The records must still be able to QUOTE a dead claim - that is how a correction records what was
  # once believed - so this cannot be a wider glob, which would fire on the correction itself. That bug
  # has already shipped here once (D-328). The helper distinguishes a live claim from one inside a [x]
  # item or behind a RETRACTED marker; it was run standalone AND against a synthetic live instance in a
  # temp copy before being wired here, because "0 hits" proves nothing on its own.
  if [ -f harness/check_retracted_in_records.py ]; then
    python -P harness/check_retracted_in_records.py 2>&1 | sed 's/^/  /' || true
  fi
  # ADDED 2026-12-08 (D-473). The unreviewed-retraction half used to live further down THIS FILE, and
  # that was the bug: sync.sh runs only on a deploy, D: has been full since 2026-12-06, so it had not
  # run for 226 ticks. Its watermark sat 144 decisions behind while the sentinel list quietly went
  # under-specified. A guard that can only run when a deploy succeeds is not a guard against anything
  # that blocks deploys. It is now harness/check_retraction_review.py, run every tick independently of
  # this file; the call here is belt-and-braces for when a deploy does happen.
  if [ -f harness/check_retraction_review.py ]; then
    python -P harness/check_retraction_review.py 2>&1 | sed 's/^/  /' || true
  fi
  # And the other half: a retraction with no sentinel and no exemption, newer than the watermark.
  _wm=$(grep -oE "REVIEWED-THROUGH.D-[0-9]+" aiscientist/RETRACTED-CLAIMS.tsv 2>/dev/null | grep -oE "[0-9]+$")
  if [ -n "$_wm" ]; then
    _unrev=""
    for _id in $(grep -oE "^## D-[0-9]+[^|]*" DECISIONS.md 2>/dev/null                  | grep -iE "retract|corrected|overstated|was wrong|backwards|too strong|wrong by"                  | grep -oE "D-[0-9]+" | sort -u); do
      _n=${_id#D-}
      [ "$_n" -le "$_wm" ] && continue
      grep -qE "^(EXEMPT.)?$_id	|^# EXEMPT	$_id	" aiscientist/RETRACTED-CLAIMS.tsv && continue
      grep -qE "^$_id	" aiscientist/RETRACTED-CLAIMS.tsv && continue
      _unrev="$_unrev $_id"
    done
    if [ -n "$_unrev" ]; then
      echo "  RETRACTIONS WITH NO SENTINEL AND NO EXEMPTION (newer than D-$_wm):$_unrev"
      echo "             add a row to aiscientist/RETRACTED-CLAIMS.tsv, or an EXEMPT line saying why not."
    fi
  fi
fi

# ---------------------------------------------------------------- dashboard content-change guard
# WHY (D-322). The dashboard went 21 ticks without a content change while this script reported
# "deploy verified live" on every one of them. That line is true - the deploy did succeed - but it
# says nothing about whether anything NEW was published; the build stamp was identical in all 21
# reports and was read as confirmation rather than as a constant. D-279 had recorded the same failure
# at tick 218, when the gap was 5 ticks, so a convention to remember was not enough. This compares
# the working tree against the last commit that touched dashboard/ and counts how long it has been.
# Warns, never blocks - the same contract as the two guards below it.
if [ -d dashboard ]; then
  if ! git diff --quiet HEAD -- dashboard/ 2>/dev/null; then
    echo "  dashboard: content CHANGES this tick (staged against HEAD)."
  else
    _last=$(git log -1 --format=%H -- dashboard/ 2>/dev/null)
    if [ -n "$_last" ]; then
      _ago=$(git rev-list --count "$_last"..HEAD 2>/dev/null)
      if [ "${_ago:-0}" -ge 4 ]; then
        echo "  dashboard: content UNCHANGED for $_ago commits - findings since then are in DECISIONS.md"
        echo "             and commit footers only, which D-257 and D-279 establish is not delivery."
      else
        echo "  dashboard: content unchanged for $_ago commits (under the 4-commit warn threshold)."
      fi
    fi
  fi
fi

# ---------------------------------------------------------------- DECISIONS.md id guard
# WHY (D-318). Tick 235 found DECISIONS.md carries 337 entries under only 313 unique ids: 24 ids are
# used twice (D-008, D-015, D-100-105, D-200-215), from numbering streams that were merged without
# being reconciled. The file is also NOT in numerical order - D-300 sits near the top while the tail
# ends in the 280s - so the natural habit of "append at tail+1" produces an id that may already exist
# higher up. This session appended D-286..D-296 that way and they happened to be free; that was luck.
# Renumbering would break cross-references in 60+ files, so this does NOT renumber anything. It keeps
# the collision visible and catches a NEW one on the tick that creates it, which is the only moment
# it is cheap to fix. Warns, never blocks - the same contract as the STATE.md guard beside it.
if [ -f DECISIONS.md ]; then
  # The suffix is part of the id (D-481). `^## D-[0-9]+` stripped it, so `D-476b` - written at tick 490
  # specifically TO resolve a collision without renumbering and dangling the references that already
  # cited D-476 - still counted as a second D-476. The guard therefore reported "NEW COLLISION" for two
  # consecutive ticks on a collision that had been fixed, and I went looking for a non-existent third
  # one. A checker that cannot see the approved fix for the thing it checks will keep reporting it.
  _dups=$(grep -oE "^## D-[0-9]+[a-z]?" DECISIONS.md | sort | uniq -d | wc -l | tr -d " ")
  _hi=$(grep -oE "^## D-[0-9]+" DECISIONS.md | grep -oE "[0-9]+" | sort -n | tail -1)
  _next=$((_hi + 1))
  if [ "$_dups" -gt 24 ]; then
    echo "  DECISIONS.md: $_dups duplicated ids - NEW COLLISION this tick (24 are known and pre-existing)."
    echo "                the next free id is D-$_next; number new entries from there, not from the tail."
  else
    echo "  DECISIONS.md: $_dups duplicated ids (all pre-existing, D-318); next free id is D-$_next."
  fi
fi

# ---------------------------------------------------------------- STATE.md staleness guard
# WHY (D-281). On 2026-12-05 STATE.md was found 83 ticks stale: it still said "nothing committed yet"
# and "Phase 1 research swarm running", four days after both stopped being true. The standing rules
# name it the file a successor reads FIRST, so a stale one does not leave them uninformed - it sends
# them confidently wrong.
# The diagnosis was structural, not a lapse of care. BRAIN.md and DECISIONS.md stayed current because
# something WRITES them every tick; STATE.md had no such coupling, so it decayed silently while every
# other record stayed accurate. This is that coupling. It WARNS and never blocks: refusing to deploy
# over documentation would strand real work, and the failure this catches is silence, not error.
# ---------------------------------------------------------------- script-style check runner
# WHY (D-284). `pytest tests/` collects 24 tests. The directory also holds THREE files that are
# standalone check scripts, not pytest modules: they define `check()` / `ok()` and run from a main(),
# so pytest imports them, finds no `test_` functions, and collects NOTHING from them. Between them
# they carry 187 assertions - boxaudit 39, harness_integrity 98, knowledge 50 - so the runner everyone
# calls "the test suite" was exercising 24 of 211 checks, about 11%. All 187 pass today; the risk is
# that a future failure would be invisible to the only command anyone runs. So the tick runs them.
for _f in tests/test_boxaudit.py tests/test_harness_integrity.py tests/test_knowledge.py; do
  if [ -f "$_f" ]; then
    _out=$(timeout 300 python -P "$_f" 2>&1); _rc=$?
    _tail=$(printf '%s' "$_out" | tail -2 | tr '
' ' ')
    if [ $_rc -ne 0 ]; then
      echo "  SCRIPT CHECKS FAILED in $_f (exit $_rc): $_tail"
    else
      echo "  $_f: $_tail"
    fi
  fi
done

python -P - <<'PYSTATE'
import datetime
import io
import os
import re
import subprocess
import sys

if not os.path.exists("STATE.md"):
    print("  STATE.md: MISSING - the rules require one; a successor has nothing to read first.")
    sys.exit(0)
lines = io.open("STATE.md", encoding="utf-8").read().splitlines()
head = " ".join(lines[:5])
m = re.search("(20[0-9][0-9])-([0-9][0-9])-([0-9][0-9])", head)
if not m:
    print("  STATE.md: no date in its first 5 lines - cannot tell whether it is current.")
    sys.exit(0)
stated = datetime.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
try:
    out = subprocess.run(["git", "log", "-1", "--format=%ad", "--date=short"],
                         capture_output=True, text=True, timeout=20).stdout.strip()
    newest = datetime.date(*(int(x) for x in out.split("-")))
except Exception:
    sys.exit(0)
lag = (newest - stated).days

# TICK LAG, not only day lag (D-515). This check compared DATES and nothing else, so on 2026-12-09 it
# printed "STATE.md is current" while the file's header said tick 491 and TICKS.md had reached 545 -
# FIFTY-FOUR TICKS BEHIND, missing the whole terms page, the closure crawler and a correction shipped
# into the validation box. One day of lag is "current" by the day test and a full working day's work by
# any honest reading, because this project runs dozens of ticks a day. The clean verdict was narrower
# than it read as, which is D-509's shape exactly.
stated_tick = None
mt = re.search("tick ([0-9]+)", head)
if mt:
    stated_tick = int(mt.group(1))
newest_tick = None
try:
    tl = io.open(os.path.join("aiscientist", "TICKS.md"), encoding="utf-8").read()
    ticks = [int(x) for x in re.findall(r"tick ([0-9]+):", tl)]
    newest_tick = max(ticks) if ticks else None
except Exception:
    pass
if stated_tick is not None and newest_tick is not None and newest_tick - stated_tick > 15:
    print("  STATE.md IS %d TICKS BEHIND (header says tick %d; TICKS.md has reached %d). The day test "
          "below can call this current - a day is dozens of ticks here - so a successor reading it "
          "first would be confidently out of date. Update it."
          % (newest_tick - stated_tick, stated_tick, newest_tick))
elif lag > 2:
    print("  STATE.md IS %d DAYS BEHIND the newest commit (%s vs %s). It is the file a successor "
          "reads first, so a stale one sends them confidently wrong. Update it."
          % (lag, stated, newest))
elif len(lines) > 90:
    print("  STATE.md is current but %d lines - the rule asks for about 80; it is becoming a log."
          % len(lines))
else:
    print("  STATE.md: current (%s), %d lines." % (stated, len(lines)))
PYSTATE

git add -A
if git diff --cached --quiet; then echo "nothing to commit"; else
  # A message FILE wins over an argument, for two reasons found the hard way.
  # 1. A message passed through the shell loses anything inside backticks: bash evaluates it. That has
  #    silently eaten a code expression, the word "unexplained", and "measured" twice.
  # 2. On 2026-12-02 this script ran BEFORE the loop's own `git commit -F`, staged everything, committed
  #    it under the default message above, and left the real tick record - what was attempted and what is
  #    still open - with nothing to commit. The content was safe; the record was lost.
  # So: export SYNC_COMMIT_MSG_FILE=<path> and the tick's own message is what lands.
  if [ -n "${SYNC_COMMIT_MSG_FILE:-}" ] && [ -f "${SYNC_COMMIT_MSG_FILE}" ]; then
    git -c core.safecrlf=false commit -q -F "${SYNC_COMMIT_MSG_FILE}"
  else
    git commit -q -m "${1:-sync: dashboard, decisions and ground truth}"
  fi
  git push -q origin HEAD && echo "pushed"
fi

