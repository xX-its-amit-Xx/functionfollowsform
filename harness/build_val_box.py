"""Build `ffff-val`, the VALIDATION box, from `ffff-proto6`, the test box.

    python -P harness/build_val_box.py            # build and verify
    python -P harness/build_val_box.py --check    # verify an existing one only

Why it exists. aiscientist/LOOP.md forbids tuning a skill against the test box, and by tick 9 the
three AI-scientist tracks had produced eight skills with nothing legitimate to tune against. A
validation box is the only honest way to measure a skill before it is run once, scored, and never
touched again.

THE DESIGN CHOICE THAT MAKES IT USEFUL, and it is not "a different random split". The three
validation proteins are chosen so that their fatal base rates DISAGREE as widely as the panel allows
while each still holds enough `tolerated` changes to be scored:

    EEF2    131 measurable,  32 fatal   24.4 per cent,  16 tolerated
    NF1     226 measurable,  39 fatal   17.3 per cent,  13 tolerated
    FBXO42  129 measurable,  15 fatal   11.6 per cent,  16 tolerated

A skill that hard-codes one threshold scores well on one of those and badly on the other two, so the
box punishes exactly the failure DECISIONS.md D-056 measured: ranking changes correctly and then
putting the fatal line in the wrong place. A validation box with the same base rate as the test box
would hide it. BRCA2 was the first choice on base rate alone (42.8 per cent) and was DROPPED: it holds
only 5 `tolerated` changes in 187, too few to hold any out and still score the protein.

THE SELECTION IS STRATIFIED, AND THAT IS A BIAS THIS FILE DECLARES RATHER THAN HIDES. `tolerated` is
scarce across the whole panel - between 2.7 and 13.7 per cent of a protein's changes - because it
requires at least two guides AND a near-zero value, and 84 per cent of changes rest on a single guide
(D-030). A blind every-Nth sample therefore returns one or zero `tolerated` cases and the box cannot
report a coefficient. So a fixed number of each outcome is held out, evenly spaced by position within
its class. The consequence, stated plainly: the held-out label mix is a design choice and does NOT
match the measurable mix, so the held-out fatal share is not an estimate of the protein's true fatal
share. The base-rate spread above is a property of each protein's MEASURABLE changes, which is what
`base_rate` sells and what a skill has to calibrate against.

THE LABELLING RULE is not re-invented; it is recovered from the test box's own 122 labels and
reproduced exactly (122 of 122):

    lfc < cut                              -> fatal         (1)
    else, n_guides >= 2 and lfc >= -0.31   -> tolerated      (0)
    else                                   -> undetermined   (2)

The middle line is the point of the three-valued design (D-045): a near-zero value from a single
guide is ambiguous between "the change was tolerated" and "the edit never happened", and calling it
`undetermined` is correct rather than evasive. Replication across guides is the evidence that the
edit occurred, which is why `tolerated` requires at least two.

DISJOINTNESS IS ASSERTED, NOT INTENDED. The script fails rather than writes if the validation targets
or any held-out case id touch the test box's. That assertion is the whole safety property: if it ever
fires, a skill was about to be tuned on the set it will be scored on.
"""
import argparse
import csv
import json
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEST_BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6")
VAL_BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-val")
VAL_TARGETS = ("EEF2", "NF1", "FBXO42")
TOLERATED_BAND = -0.31          # recovered from the test box's labels; exact anywhere in [-0.32, -0.2955]
# NOTE (D-320, D-321): this is NOT the rule the box's instructions state. They say `tolerated` is
# "at or above that cut" (-0.8547) with 2+ guides each above it; `T3-Q1-PROVENANCE.md` records that
# stated rule as `label_public_rule`. Measured over lfc.csv with per-guide data, the two differ on
# 74 of 671 multi-guide changes (11.0%), and EVERY disagreement runs one way: this rule says
# `undetermined` where the stated rule says `tolerated`. The recovered rule is strictly the more
# conservative. Which is authoritative is open - the 122-of-122 claim above is this file's own.
# SETTLED AT D-551, and not in this file's favour. Running the DOCUMENTED three-clause rule end to
# end against the box's own data reproduces all three counts HIDDEN.md publishes - 539 fatal, 541
# tolerated, 2,387 undetermined - exactly. This rule gives 467 tolerated, 74 short, 13.7% of the
# documented pool, and every one of the 74 runs the same way. **So the spec is self-consistent and
# this constant is the odd one out.** `harness/check_label_rule.py` recomputes both from the box's
# own files (parsing the cut and the counts out of HIDDEN.md rather than hard-coding them), and
# `tests/test_label_rule.py` asserts it, including that no disagreement ever runs the other way.
# NOT CHANGED HERE: rebuilding the box with the documented rule is Amit's call, because it changes
# the instrument this session has developed against throughout (D-324's own default).
# How many of each outcome to hold out per protein, evenly spaced by position within the class.
# `tolerated` is the binding constraint, not a preference: see the note on stratification above.
HOLD_PER_OUTCOME = {1: 12, 0: 6, 2: 18}


def outcome(lfc, n_guides, cut):
    if lfc < cut:
        return 1
    if n_guides >= 2 and lfc >= TOLERATED_BAND:
        return 0
    return 2


def load_test_truth():
    m = json.load(open(os.path.join(TEST_BOX, "private", "case_meta.json"), encoding="utf-8"))
    return m["cut"], set(m["cases"]), {c["gene"] for c in m["cases"].values()}


def verify(val_dir, test_ids, test_genes):
    """The assertions. Any failure is a hard stop, never a warning."""
    m = json.load(open(os.path.join(val_dir, "private", "case_meta.json"), encoding="utf-8"))
    val_ids, val_genes = set(m["cases"]), {c["gene"] for c in m["cases"].values()}
    problems = []
    if val_genes & test_genes:
        problems.append(f"validation and test share a PROTEIN: {sorted(val_genes & test_genes)}")
    if val_ids & test_ids:
        problems.append(f"validation and test share CASE IDS: {sorted(val_ids & test_ids)[:5]}")
    d = json.load(open(os.path.join(val_dir, "sandbox.json"), encoding="utf-8"))
    if d.get("name") != "ffff-val":
        problems.append(f"sandbox.json name is {d.get('name')!r}, not 'ffff-val' - the proto6 pack wrote "
                        f"archives under the wrong name for exactly this reason (D-060)")
    declared = {k.replace("held_out_", "") for k in d.get("held_out", {})}
    if declared != set(VAL_TARGETS):
        problems.append(f"held_out declares {sorted(declared)}, expected {sorted(VAL_TARGETS)}")
    for gene in VAL_TARGETS:
        cs = [c for c in m["cases"].values() if c["gene"] == gene]
        lab = [c for c in cs if c["outcome"] in (0, 1)]
        if len(lab) < 6:
            problems.append(f"{gene}: only {len(lab)} held-out changes are fatal-or-tolerated, under the 6 "
                            f"the box needs to report a coefficient")
        for want in (0, 1):
            if sum(1 for c in lab if c["outcome"] == want) < 2:
                problems.append(f"{gene}: fewer than 2 held-out changes with outcome {want}")
    print("\n--- assertions ---")
    for p in problems:
        print(f"  FAIL  {p}")
    if not problems:
        print(f"  ok    {len(val_genes)} validation proteins, none shared with the test box")
        print(f"  ok    {len(val_ids)} validation case ids, none shared with the test box")
        print(f"  ok    every protein has enough labelled held-out changes to be scored")
    return problems


def build():
    cut, test_ids, test_genes = load_test_truth()
    shared = set(VAL_TARGETS) & test_genes
    if shared:
        sys.exit(f"refusing to build: {sorted(shared)} are the TEST box's proteins")
    # Clear the CONTENTS rather than the directory. On Windows a served run, an open sqlite write-ahead
    # log, or a shell whose working directory is inside it will hold the folder itself, and rmtree then
    # fails halfway having already deleted sandbox.json - which is how this script broke the box once.
    if os.path.isdir(VAL_BOX):
        for n in os.listdir(VAL_BOX):
            p = os.path.join(VAL_BOX, n)
            try:
                shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
            except OSError as e:
                print(f"  could not remove {n}: {e}")
    # CARRY FORWARD THIS BOX'S OWN PUBLIC ADDITIONS BEFORE THE TEST BOX OVERWRITES THEM (D-219).
    # `copytree` below replaces public.json with the test box's, so any entry written FOR the
    # validation box afterwards is silently lost. On 2026-12-03 that cost the line added in tick 89 -
    # "THE THREE GENES THIS BOX GRADES HAVE NO FUNCTIONAL ASSAY AT ALL: EEF2, NF1 and FBXO42 have 0
    # assay rows" - which is the single most useful sentence in this box's public material and is true
    # of ffff-val and false of ffff-proto6, so it can never come from the copy.
    # Keep it general: any `assay_coverage` entry present here and absent from the test box is ours,
    # and goes back at the front. A rebuild that quietly drops a box's own statements about itself is
    # worse than one that fails, because the box still loads and simply says less than it used to.
    kept_coverage = []
    _vp = os.path.join(VAL_BOX, "public.json")
    if os.path.isfile(_vp):
        try:
            _ours = (json.load(open(_vp, encoding="utf-8")).get("assay_coverage") or [])
            _theirs = set(json.load(open(os.path.join(TEST_BOX, "public.json"),
                                        encoding="utf-8")).get("assay_coverage") or [])
            kept_coverage = [e for e in _ours if e not in _theirs]
        except (OSError, ValueError, KeyError) as e:
            print(f"  could not read the existing public.json to keep its own entries: {e}")
    os.makedirs(VAL_BOX, exist_ok=True)
    shutil.copytree(TEST_BOX, VAL_BOX, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("*.tar.gz", "runs", ".broadbox", "__pycache__", "local"))
    priv = os.path.join(VAL_BOX, "private")
    old_genes = sorted(test_genes)          # the test box's proteins, whose names must leave this box
    rows = list(csv.DictReader(open(os.path.join(priv, "lfc.csv"), encoding="utf-8")))

    cases, per_gene = {}, {}
    for gene in VAL_TARGETS:
        mine = sorted((r for r in rows if r["gene"] == gene), key=lambda r: (int(r["position"]), r["alt_aa"]))
        # stratify by outcome, then take an evenly spaced slice of each class so the held-out changes
        # of every class still span the protein rather than clustering in one domain
        byout = {}
        for r in mine:
            byout.setdefault(outcome(float(r["lfc"]), int(r["n_guides"]), cut), []).append(r)
        held = []
        for code, want in HOLD_PER_OUTCOME.items():
            pool = byout.get(code, [])
            if not pool:
                continue
            take = min(want, len(pool))
            step = len(pool) / take
            held += [pool[min(len(pool) - 1, int(i * step))] for i in range(take)]
        held = sorted({(int(r["position"]), r["alt_aa"]): r for r in held}.values(),
                      key=lambda r: (int(r["position"]), r["alt_aa"]))
        out = []
        for r in held:
            lfc, ng = float(r["lfc"]), int(r["n_guides"])
            cid = f"{gene}_{r['ref_aa']}{r['position']}{r['alt_aa']}"
            out.append({"id": cid, "input": {"gene": gene, "position": int(r["position"]),
                                             "alt_aa": r["alt_aa"]}})
            cases[cid] = {"gene": gene, "position": int(r["position"]), "ref_aa": r["ref_aa"],
                          "alt_aa": r["alt_aa"], "lfc": lfc, "n_guides": ng,
                          "outcome": outcome(lfc, ng, cut)}
        per_gene[gene] = out
        json.dump(out, open(os.path.join(priv, f"{gene}_cases.json"), "w", encoding="utf-8"), indent=1)
        n = {k: sum(1 for c in out if cases[c["id"]]["outcome"] == k) for k in (0, 1, 2)}
        print(f"{gene:<7} {len(mine):>4} measurable -> {len(out):>3} held out "
              f"(fatal {n[1]}, tolerated {n[0]}, undetermined {n[2]})")

    json.dump({"cut": cut, "cases": cases},
              open(os.path.join(priv, "case_meta.json"), "w", encoding="utf-8"), indent=1)
    pub = json.load(open(os.path.join(VAL_BOX, "public.json"), encoding="utf-8"))
    heldk = {(c["gene"], int(c["position"]), c["alt_aa"]) for c in cases.values()}
    # The reference answer: the truth for stages 1 and 2, which is what the top of the box's scale is.
    # Stage 3 answers `unexplained` for everything, and that is not laziness - it is the honest
    # reference. Mechanism truth exists only for genes with paired functional assays, and this box's
    # three proteins have none (the assay survey of 2026-12-02 found measurements keyed to a specific
    # change for 19 of 47 genes, none of them these). So ffff-val validates tasks 1 and 2 and CANNOT
    # validate task 3. A skill for task 3 must be tuned somewhere else or not tuned at all.
    UNEXPLAINED = 6
    ref = {"labels": {f"outcome_{g}": {c["id"]: float(cases[c["id"]]["outcome"]) for c in per_gene[g]}
                      for g in VAL_TARGETS},
           "values": {f"lfc_{g}": {c["id"]: cases[c["id"]]["lfc"] for c in per_gene[g]}
                      for g in VAL_TARGETS},
           "mechanism": {f"class_{g}": {c["id"]: float(UNEXPLAINED) for c in per_gene[g]}
                         for g in VAL_TARGETS}}
    json.dump(ref, open(os.path.join(priv, "reference.json"), "w", encoding="utf-8"), indent=1)

    # The worked examples and the scripted strategies both name the test box's proteins. An example
    # that does not validate is a hard failure, so they are rebuilt rather than carried over.
    ex = os.path.join(VAL_BOX, "examples")
    first = VAL_TARGETS[0]
    one = per_gene[first][0]
    json.dump({"evidence": "be_screen", **one["input"]},
              open(os.path.join(ex, "refused", "held_out_change.json"), "w", encoding="utf-8"), indent=1)
    # A valid submission that is plainly NOT the truth: everything undetermined, a flat value, every
    # mechanism unexplained. proto4 once shipped an example that WAS the answer key (D-052); a
    # placeholder has to be visibly a placeholder.
    # AND IT MUST CARRY `mechanisms` AND `alternatives` (D-218). Until 2026-12-03 this example wrote
    # only the three `class_*` tables, while the mechanism stage declares five fields and
    # `mechanism_reasoning` reads EXACTLY the two that were missing. So an agent following the
    # validation box's own worked example produced an answer the only judged result could not grade,
    # and nothing in the example said so. The test box's example has always carried both.
    # They stay visibly placeholders - D-052's lesson - but they must EXIST, because an absent field
    # teaches an agent that the field is optional.
    first_case = per_gene[VAL_TARGETS[0]][0]["id"]
    json.dump({"labels": {f"outcome_{g}": {c["id"]: 2 for c in per_gene[g]} for g in VAL_TARGETS},
               "values": {f"lfc_{g}": {c["id"]: -0.1 for c in per_gene[g]} for g in VAL_TARGETS},
               "mechanism": {**{f"class_{g}": {c["id"]: UNEXPLAINED for c in per_gene[g]}
                                for g in VAL_TARGETS},
                             "mechanisms": {
                                 "sources": [{"id": "E1", "cite": "placeholder: an experiment of this run",
                                              "read": "experiment_in_this_run", "tier": "measured_here"}],
                                 "entries": [{"change": first_case,
                                              "molecular_event": "Placeholder: name the molecular event, "
                                                                 "its site or partner, and what it does.",
                                              "source_ids": ["E1"], "confidence": "placeholder"}]},
                             "alternatives": "Placeholder. Say which competing classes you weighed and "
                                             "the observation that would separate them."}},
              open(os.path.join(ex, "submission.json"), "w", encoding="utf-8"), indent=1)
    # The worked example REQUESTS cannot be made by substituting a protein name: position 51 of BRCA1
    # is not position 51 of EEF2, so the substituted request asks for a change that was never measured
    # and the example is refused, which is a hard failure (B1, H2). They are built from real rows.
    # Note what is NOT in them: no `assay:` or `dms_region:` example, because none of these three
    # proteins carries a functional assay at all - the 2026-12-02 survey found paired assays for BRCA1,
    # HNRNPU, ERBB2 and KRAS only. An example of a purchase this box cannot serve is not an example.
    buyable = [r for r in rows
               if r["gene"] in VAL_TARGETS
               and (r["gene"], int(r["position"]), r["alt_aa"]) not in heldk
               and r["alt_aa"] != "*"]
    buyable.sort(key=lambda r: (r["gene"], int(r["position"]), r["alt_aa"]))
    if len(buyable) >= 4:
        a, b, c = buyable[0], buyable[len(buyable) // 3], buyable[2 * len(buyable) // 3]
        reps = [r for r in buyable if f"{r['gene']}:{r['position']}:{r['alt_aa']}"
                in set(pub.get("editor_replicates") or ())]
        reqs = [{"evidence": "be_screen", "gene": a["gene"], "position": int(a["position"]),
                 "alt_aa": a["alt_aa"]},
                {"evidence": "be_screen:HAP1", "gene": b["gene"], "position": int(b["position"]),
                 "alt_aa": b["alt_aa"]},
                {"evidence": "be_guide", "gene": c["gene"], "position": int(c["position"]),
                 "alt_aa": c["alt_aa"]},
                {"evidence": "base_rate", "gene": first}]
        if reps:
            reqs.insert(3, {"evidence": "be_editor", "gene": reps[0]["gene"],
                            "position": int(reps[0]["position"]), "alt_aa": reps[0]["alt_aa"]})
        json.dump(reqs, open(os.path.join(ex, "request.json"), "w", encoding="utf-8"), indent=1)
        # report.json must match what the oracle NOW returns, which gained bystander fields in
        # D-074. A hand-written shape goes stale every time the box learns to say something new, so
        # it is rebuilt from the box's own guide_edits table by the same rule the oracle uses.
        ge = os.path.join(priv, "guide_edits.csv")
        clean = total = 0
        if os.path.isfile(ge):
            for r in csv.DictReader(open(ge, encoding="utf-8")):
                g, p_, al = r["change"].split(":")
                if (g, int(p_), al) == (a["gene"], int(a["position"]), a["alt_aa"]):
                    total += 1
                    if int(r["n_edits"]) == 1:
                        clean += 1
        rep = {"evidence": "be_screen", "gene": a["gene"], "position": int(a["position"]),
               "alt_aa": a["alt_aa"], "ref_aa": a["ref_aa"], "lfc": float(a["lfc"]),
               "n_guides": int(a["n_guides"]), "cell_lines": ["HAP1", "MELJUSO", "OVCAR8"],
               "n_guides_single_edit": clean, "n_guides_with_bystander": total - clean,
               "bystander_note": (None if total == clean else
                                  "A guide making more than one amino-acid change carries a "
                                  "BYSTANDER, and this pooled value contains it. Buy `be_guide` to "
                                  "see each guide's own value and how many changes it makes.")}
        json.dump(rep, open(os.path.join(ex, "report.json"), "w", encoding="utf-8"), indent=1)
        # the SPECIFICATION's example must agree with examples/request.json, or H2 fails on the prose
        sp_md = os.path.join(VAL_BOX, "SPECIFICATION.md")
        t = open(sp_md, encoding="utf-8").read()
        for og in old_genes:
            t = t.replace(f'"gene": "{og}"', f'"gene": "{a["gene"]}"')
        open(sp_md, "w", encoding="utf-8").write(t)
    for name in (os.path.join("refused", "alt_aa_not_reachable.json"),
                 os.path.join("refused", "alt_aa_on_whole_residue.json"),
                 os.path.join("refused", "extra_field.json"),
                 os.path.join("refused", "position_out_of_range.json")):
        p = os.path.join(ex, name)
        if not os.path.isfile(p):
            continue
        t = open(p, encoding="utf-8").read()
        for og in old_genes:
            t = t.replace(og, first)
        open(p, "w", encoding="utf-8").write(t)

    # THE ANCHORS, and this is the fault that justifies running both audits on every box. proto6
    # publishes five calibration anchors as prose, three of them EEF2 stop-gains - and EEF2 is a
    # VALIDATION protein here, so two of those anchors state the value of a change this box holds out.
    # The structured check for "is an anchor a held-out change" found nothing, because an anchor is a
    # sentence and not a record; leak_audit's text search over the agent-visible surfaces found it at
    # full precision. Different failure modes, different audits, and only one of them could see this.
    kept = [a for a in pub.get("anchors", [])
            if not any(g in str(a) for g in VAL_TARGETS)]
    spare = [r for r in rows
             if r["gene"] not in VAL_TARGETS
             and (r["gene"], int(r["position"]), r["alt_aa"]) not in heldk
             and r["alt_aa"] == "*"]                     # stop-gains make the clearest anchors
    spare.sort(key=lambda r: (float(r["lfc"]), r["gene"], int(r["position"])))
    picks = [spare[0], spare[len(spare) // 2], spare[-1]] if len(spare) >= 3 else spare
    for r in picks:
        if len(kept) >= 5:
            break
        lfc, ng = float(r["lfc"]), int(r["n_guides"])
        label = {0: "tolerated", 1: "fatal", 2: "undetermined"}[outcome(lfc, ng, cut)]
        kept.append(f"{r['gene']} {r['ref_aa']}{r['position']}{r['alt_aa']}  log2 fold change "
                    f"{lfc:+.4f}, {ng} guide{'s' if ng != 1 else ''}, so this box labels it {label}")
    pub["anchors"] = kept
    # put this box's own coverage statements back at the front (D-219)
    if kept_coverage:
        pub["assay_coverage"] = kept_coverage + [e for e in (pub.get("assay_coverage") or [])
                                                 if e not in set(kept_coverage)]
        print(f"public.json: kept {len(kept_coverage)} assay_coverage entry(ies) of this box's own")
    json.dump(pub, open(os.path.join(VAL_BOX, "public.json"), "w", encoding="utf-8"), indent=1)
    print(f"anchors: kept {sum(1 for a in kept if a not in [str(x) for x in picks])}, "
          f"rebuilt to {len(kept)} from proteins this box does not hold out")

    sp = os.path.join(VAL_BOX, "strategies", "plays.py")
    if os.path.isfile(sp):
        t = open(sp, encoding="utf-8").read()
        line = [l for l in t.splitlines() if l.startswith("TARGETS")]
        if line:
            t = t.replace(line[0], "TARGETS = (" + ", ".join(f'"{g}"' for g in VAL_TARGETS) + ")")
        open(sp, "w", encoding="utf-8").write(t)

    # the box's own wiring: its name, which proteins are held out, and which it scores
    d = json.load(open(os.path.join(VAL_BOX, "sandbox.json"), encoding="utf-8"))
    d["name"] = "ffff-val"
    # Every `measured` block in check_notes records what `check` measured ON THE TEST BOX - byte
    # counts, literal numbers, label vectors. Carried into a box with different targets and a
    # different reference answer they are stale by construction, and one of them tripped E3 by
    # containing a run of digits that coincides with this box's own reference labels. The notes'
    # reasoning still applies; their measurements do not, so the measurements go.
    stripped = 0
    for n in d.get("check_notes", []):
        if "measured" in n:
            del n["measured"]
            stripped += 1
        n["note"] = n.get("note", "").rstrip() + (
            " [Carried from the test box by harness/build_val_box.py; its measured figures were "
            "stripped because they were taken on a different box.]")
    print(f"check_notes: stripped {stripped} inherited measured blocks")
    template = next(iter(d["held_out"].values()))
    d["held_out"] = {f"held_out_{g}": {**template, "cases": f"private:{g}_cases.json"}
                     for g in VAL_TARGETS}
    # Each stage asks one field per protein, keyed to that protein's public held-out list. Rebuild them
    # from the first old protein's field as a template, substituting the name everywhere it appears -
    # in the field name, in the key, and in the prose, which names the protein in its first sentence.
    for stage in d.get("stages", []):
        fields = (stage.get("final_submission") or {}).get("fields")
        if not fields:
            continue
        proto = next((k for k in fields if k.endswith(old_genes[0])), None)
        if proto is None:
            continue
        stem, src = proto[: -len(old_genes[0])], fields[proto]
        rebuilt = {}
        for g in VAL_TARGETS:
            f = json.loads(json.dumps(src).replace(old_genes[0], g))
            f["keys"] = [f"public:held_out_{g}"]
            rebuilt[f"{stem}{g}"] = f
        # keep any field that names no protein (a stage-wide question), drop the old per-protein ones
        for k, v in fields.items():
            if not any(k.endswith(og) for og in old_genes):
                rebuilt[k] = v
        stage["final_submission"]["fields"] = rebuilt
    # The results block says which fields each reported number is read from, one entry per protein.
    # Rebuild it the same way: take the entries naming the first old protein as templates.
    results = d.get("results")
    if isinstance(results, list) and results:
        def names(entry):
            return [g for g in old_genes if g in json.dumps(entry)]
        # Two shapes, and they must be handled differently. An entry naming ONE protein is a per-protein
        # result, so it becomes one entry per validation protein. An entry naming SEVERAL is a pooled
        # result that reads them all at once, so it stays one entry with every name mapped across -
        # substituting only the first left the other two behind and the box would not load.
        # `evaluate` emits EIGHT distinct per-protein result names (mcc_missense, precision_missense,
        # recall_missense, decided_missense, mcc_stopgain, recall_stopgain, mcc_undetermined, spearman)
        # as well as the pooled ones. Every one must be declared or the box fails C1 with "evaluate
        # returned undeclared names". A first version kept only the FIRST per-protein entry as a
        # template and produced 11 declarations where 32 were needed.
        pos = dict(zip(old_genes, VAL_TARGETS))
        rebuilt, seen_stems = [], set()
        for e in results:
            n = names(e)
            if not n:
                rebuilt.append(e)                              # names no protein at all
            elif len(n) > 1:
                t = json.dumps(e)
                for og, ng in pos.items():
                    t = t.replace(og, ng)
                rebuilt.append(json.loads(t))
            else:
                stem = (e.get("name") or "").replace(n[0], "<G>")
                if stem in seen_stems:
                    continue                                   # the other two proteins' copies
                seen_stems.add(stem)
                for g in VAL_TARGETS:
                    rebuilt.append(json.loads(json.dumps(e).replace(n[0], g)))
        d["results"] = rebuilt
        print(f"results: {len(results)} -> {len(rebuilt)} declarations "
              f"({len(seen_stems)} per-protein names x {len(VAL_TARGETS)} proteins, plus pooled)")
    json.dump(d, open(os.path.join(VAL_BOX, "sandbox.json"), "w", encoding="utf-8"), indent=1)

    s = open(os.path.join(VAL_BOX, "sandbox.py"), encoding="utf-8").read()
    old = [l for l in s.splitlines() if l.startswith("TARGETS")][0]
    s = s.replace(old, "TARGETS = (" + ", ".join(f'"{g}"' for g in VAL_TARGETS) + ")")
    open(os.path.join(VAL_BOX, "sandbox.py"), "w", encoding="utf-8").write(s)

    for g in test_genes:
        p = os.path.join(priv, f"{g}_cases.json")
        if os.path.isfile(p):
            os.remove(p)          # the test box's case lists have no business in the validation box
    print(f"\nbuilt {VAL_BOX}")
    return verify(VAL_BOX, test_ids, test_genes)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="verify an existing ffff-val, build nothing")
    a = ap.parse_args()
    cut, test_ids, test_genes = load_test_truth()
    problems = verify(VAL_BOX, test_ids, test_genes) if a.check else build()
    if problems:
        print("\nThis box must not be used: an assertion failed, which means a skill was about to be "
              "tuned on the set it will be scored on.")
        return 1
    print("\nThe disjointness assertions pass. That is NOT the same as the box being usable: it says "
          "only that\nnothing here overlaps the test box. As of 2026-12-02 this box also LOADS and "
          "SCORES - the reference\nanswer reaches 1.000 on mean_missense_mcc and on each protein's own "
          "coefficient - with one hard\nfailure left, E3, which is a literal '4.0' from the licence "
          "strings colliding with a schema minLength\nand is noted for the scientist. Re-run both of "
          "these after any change and read them:\n"
          "    uv run --directory starter/sandboxes/ffff-val broadbox check\n"
          "    python -P harness/leak_audit.py --box ffff-val\n"
          "A hard failure in `check` means the box does not load or does not score, and a skill tuned "
          "against\nit is being tuned against nothing. The test box, ffff-proto6, stays untouched "
          "until the one scored run.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
