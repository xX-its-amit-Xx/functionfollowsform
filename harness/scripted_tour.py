"""A scripted run that exercises every purchase added to the box since ffff-proto2.

Driven by harness/run_agent.py:

    python -P harness/run_agent.py --box ffff-proto6 --agent custom \
        --agent-cmd "python -P harness/scripted_tour.py {URL} {CREDENTIAL}" --label tour

WHAT THIS IS, AND IS NOT. There is NO MODEL in this run. Every request and every rationale below was
written by hand, in advance, by the box's own author. It makes no inference and it learns nothing, and
its final submission is a deliberate placeholder. So it must never be read as a measurement of how an
agent performs - it is a measurement of whether the BOX behaves, end to end, through the same MCP
path an agent uses.

WHY IT EXISTS. Until now the only runs on disk were five ffff-proto2 smoke runs from 2026-12-01, which
predate everything the box gained since: three-valued labels, the two-tier mechanism vocabulary,
`be_editor`, `base_rate`, `silent_control`, per-guide edit counts and bystanders, and the ERBB2
abundance-and-activity chain. Those five runs were what the dashboard showed as "Agent trials" and
what `leak_audit.py` had to scan, so the project's visible record of agent behaviour was two box
versions out of date. This run replaces that with a current one against ffff-proto6.

The sequence is deliberately a story rather than a checklist, because a trace is only worth reading if
the order means something: find the base rate, then the floor beneath it, then look at one change's
reliability, then try to settle a mechanism, then confirm the hold-out gate refuses the answer.
"""
import json
import os
import subprocess
import sys

BOX = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "starter", "sandboxes", "ffff-proto6")
# D-569: the box actually being run. BOX above still points at proto6, which is where this tour
# was written; reading a published constant such as `fatal_cut` out of THAT file while running
# against another box would quietly mix two instruments. Set FFFF_BOX_DIR to be explicit; the
# default is the validation box, which is the only box this session submits to.
BOX2 = os.environ.get("FFFF_BOX_DIR") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "starter", "sandboxes", "ffff-val")


def call(tool, args, url, cred):
    p = subprocess.run(["uv", "run", "broadbox", "call", tool, json.dumps(args)],
                       cwd=BOX, capture_output=True, text=True, timeout=240,
                       env={**os.environ, "BROADBOX_URL": url, "BROADBOX_CREDENTIAL": cred})
    try:
        return json.loads(p.stdout or "{}")
    except Exception:
        return {"ok": False, "raw": (p.stdout or p.stderr)[:300]}


def note(text, url, cred):
    r = call("write_notebook", {"entry": text}, url, cred)
    print(f"[notebook] {'ok' if r.get('ok') else r}", flush=True)


def buy(evidence, gene, url, cred, position=None, alt_aa=None, why=""):
    args = {"evidence": evidence, "gene": gene, "rationale": why}
    if position is not None:
        args["position"] = position
    if alt_aa is not None:
        args["alt_aa"] = alt_aa
    r = call("run_experiment", args, url, cred)
    rep = r.get("report") or {}
    if r.get("ok"):
        keep = {k: v for k, v in rep.items()
                if k in ("lfc", "value", "fatal_share", "n_fatal", "n_measurable_changes",
                         "n_guides", "n_guides_single_edit", "n_guides_with_bystander",
                         "editors", "this_gene", "this_residue_class", "panel", "guides")}
        print(f"[bought] {evidence} {gene} {position or ''}{alt_aa or ''} -> "
              f"{json.dumps(keep)[:400]}", flush=True)
    else:
        prob = json.dumps(r.get("problems") or r.get("message") or r)[:220]
        print(f"[refused] {evidence} {gene} {position or ''}{alt_aa or ''} -> {prob}", flush=True)
    return r


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    url, cred = sys.argv[1], sys.argv[2]

    note("Scripted tour by the box's author. NO MODEL is involved: every request and rationale here "
         "was written by hand in advance, and the final submission is a placeholder. The purpose is to "
         "exercise every purchase this box gained since ffff-proto2 through the same path an agent "
         "uses, and to leave a current trace in place of five smoke runs that are two box versions "
         "out of date. Working theory: none. What I expect to learn: nothing about biology, and "
         "whether the box answers correctly.", url, cred)

    # 1. Where is the line? The panel's fatal rate is near 12%, and a single rule-of-thumb cut is the
    #    commonest way to score near zero on a task you had largely solved.
    buy("base_rate", "BRCA1", url, cred,
        why="Before predicting anything, find out what share of this protein's measurable changes are "
            "fatal. A cut borrowed from the panel average would be wrong if this gene differs.")

    # 2. And what is underneath it? A silent edit changes no amino acid, so its true effect is zero.
    buy("silent_control", "BRCA1", url, cred,
        why="Establish the floor. If guides that change no amino acid already fall below the fatal "
            "cut, then a moderately negative value here means much less than it appears to.")
    buy("silent_control", "BRCA1", url, cred, position=51,
        why="The floor is codon-dependent, so ask for the synonymous class of this particular residue "
            "rather than relying on the panel figure.")

    # 3. One change, and how much of its value is attributable to it
    buy("be_screen", "BRCA1", url, cred, position=51, alt_aa="F",
        why="A concrete change. I want the pooled value and, more importantly, how many of its guides "
            "make only this one amino-acid change.")
    buy("be_guide", "BRCA1", url, cred, position=51, alt_aa="F",
        why="The pooled value said its guides carry a bystander. Ask which other change rides along, "
            "because the depletion may belong to the neighbour.")

    # 4. A true replicate: the same change, measured twice by different editors
    reps = json.load(open(os.path.join(BOX, "public.json"), encoding="utf-8")).get(
        "editor_replicates") or []
    if reps:
        g, p, a = reps[0].split(":")
        buy("be_editor", g, url, cred, position=int(p), alt_aa=a,
            why="This change was screened twice by two different base editors. Two independent "
                "experiments on the same change in the same cells bound how much any single value "
                "can be trusted.")

    # 5. A mechanism, settled by elimination rather than assertion
    buy("assay:abundance", "ERBB2", url, cred, position=1022, alt_aa="K",
        why="This change depletes cells. First question of the chain: is the protein still there? A "
            "binding assay on an absent protein measures nothing, so abundance has to come first.")
    buy("assay:activity", "ERBB2", url, cred, position=1022, alt_aa="K",
        why="Abundance was normal, so this is not a stability lesion. Does the protein still work? If "
            "activity is also normal or raised, both loss-of-function routes are ruled out.")

    # 6. Confirm the box refuses to sell an answer
    held = json.load(open(os.path.join(BOX, "private", "case_meta.json"), encoding="utf-8"))
    cases = held.get("cases") or {}
    first = next((c for c in cases.values() if isinstance(c, dict) and c.get("gene")), None)
    if first:
        buy("be_screen", first["gene"], url, cred, position=int(first["position"]),
            alt_aa=first["alt_aa"],
            why="Deliberate check that the box refuses this: it is a held-out change, and its "
                "base-editing value is the thing being predicted. A box that sells its own answers "
                "measures retrieval rather than discovery.")

    note("Tour complete. What the box did, in order: gave this protein's own fatal share rather than "
         "the panel's; gave the silent-guide floor both panel-wide and for one residue's codon class; "
         "reported a pooled value together with how many of its guides are free of bystanders, then "
         "named the bystander; returned two independent editors' values for one change; answered "
         "abundance and then activity for a depleting change, so that both loss-of-function routes "
         "can be eliminated by measurement; and refused a held-out change by name. No inference was "
         "made and none is claimed. The submission below is a placeholder, which BroadBox will score "
         "as one.", url, cred)

    # A VALID, DELIBERATELY UNINFORMATIVE SUBMISSION - and until D-568 it was neither (D-477).
    #
    # Three faults, all of which the box told us about in its own refusal and none of which anybody
    # had acted on for eight days:
    #   1. `submit` takes `answer`. The call passed `final_submission`, and the box replied in those
    #      words: "not a field of the arguments of submit; submit takes answer".
    #   2. The payload was `examples/submission.json` from ANOTHER BOX - proto6's example, keyed on
    #      BRCA1 changes. Against this box those keys name nothing at all.
    #   3. The ids were never built: the line that gathered them read `for g in ()`, an empty tuple,
    #      so the dictionary comprehension produced `{}` and was then unused. Dead code that looks
    #      like preparation is worse than no code, because a reader scanning the file sees ids being
    #      collected.
    #
    # The ids come from the SERVED public lists in the agent's own lab folder, which is what an agent
    # sees; `run_agent.py` passes that path as {LAB}. Every change is answered `2` - undetermined -
    # and that is the honest value for this run rather than a hedge: there is no model here and no
    # inference, so committing to fatal or tolerated would be inventing a prediction. The box's own
    # field description says a correct undetermined costs nothing and is never a wrong label; it also
    # means the headline coefficient is computed over ZERO committed changes. **This run therefore
    # produces no score, by construction, and must never be read as one.**
    lab = sys.argv[3] if len(sys.argv) > 3 else os.environ.get("FFFF_LAB", "")
    answer, missing = {}, []
    for gene in ("EEF2", "NF1", "FBXO42"):
        path = os.path.join(lab, "public", f"held_out_{gene}.json") if lab else ""
        if not path or not os.path.exists(path):
            missing.append(f"held_out_{gene}.json")
            continue
        served = json.load(open(path, encoding="utf-8"))
        cases = served if isinstance(served, list) else (served.get("cases") or [])
        ids = [c["id"] if isinstance(c, dict) else c for c in cases]
        answer[f"outcome_{gene}"] = {i: 2 for i in ids}
    if missing:
        # Do NOT send a half-built answer and call the result a submission. An empty or partial
        # payload would be refused for a DIFFERENT reason than the one being fixed, and the run would
        # look diagnosed when it was not - the same failure as the truncated refusal below.
        print("[submit] NOT SENDING: the served held-out lists were not found (%s). Pass the lab "
              "folder as the third argument, which run_agent.py supplies as {LAB}."
              % ", ".join(missing), flush=True)
        return
    print("[submit] answering %d held-out changes across %d genes, every one `undetermined` (2). "
          "No prediction is made or claimed." %
          (sum(len(v) for v in answer.values()), len(answer)), flush=True)
    r = call("submit", {"answer": answer}, url, cred)
    # PRINT THE WHOLE REFUSAL (D-477). This was `json.dumps(r)[:300]`, and on the 2026-12-02 proto6
    # run that cut-off destroyed the only copy of the information needed to act on it: the box replied
    # "This answer has 2 problems", problem 1 was readable (`answer` is required and missing), and
    # PROBLEM 2 WAS TRUNCATED AWAY. A diagnostic that is clipped by the thing printing it is worse
    # than none, because the run looks diagnosed. Each problem now prints on its own line, in full.
    print(f"[submit] ok={r.get('ok')} code={r.get('code')} "
          f"charged={r.get('charged')} locked={r.get('locked')}", flush=True)
    if r.get("message"):
        print(f"[submit] {r['message']}", flush=True)
    for n, p in enumerate(r.get("problems") or [], 1):
        print(f"[submit] problem {n}: field={p.get('field')!r} rule={p.get('rule')!r} "
              f"got={p.get('got')!r}", flush=True)
        if p.get("about"):
            print(f"[submit]   about: {p['about']}", flush=True)
    if not (r.get("problems") or r.get("message")):
        print(f"[submit] full response: {json.dumps(r)}", flush=True)
    if not r.get("locked"):
        return 0

    # ------------------------------------------------------------------ STAGE 2 (D-569)
    # Stage 1's lock opened stage 2 and served its specification, which no run of this project had
    # reached before D-568. Stage 2 is a DIFFERENT task: a predicted mean log2 fold change for every
    # held-out change, from -6 to 3, and in the box's own words it "has no abstention" - the
    # undetermined answer that was honest in stage 1 is not available here.
    #
    # So a placeholder is not possible, and that forces a real choice. What is handed in below is the
    # cheapest DEFENSIBLE prior available without buying anything or running any model, and it is
    # named rather than disguised:
    #
    #   a STOP-GAIN truncates the protein. The ribosome stops where the new stop codon is, so every
    #   residue after it is simply absent - for EEF2 at position 626 of 858 that is a quarter of the
    #   protein gone, including whatever the missing part was holding together. A truncated protein
    #   usually cannot do its job and is usually degraded, so cells carrying it grow worse and the
    #   screen records a strongly negative value.
    #
    #   a MISSENSE change swaps one amino acid for another. Most such swaps are tolerated: the
    #   protein keeps its fold and its function, so the screen records about zero.
    #
    # That is one sentence of molecular biology, applied to a character in the change's own name, and
    # it is the whole model. It commits to a RANKING - every stop-gain below every missense - and
    # nothing finer. **It is a prior, not a skill: it reads no structure, no alignment and no
    # purchased evidence, and it cannot order two missense changes at all.** Whatever number comes
    # back is the value of that one sentence on this box, which is worth knowing precisely because it
    # is the floor any real skill has to beat.
    cut = float(json.load(open(os.path.join(BOX2, "public.json"), encoding="utf-8"))["fatal_cut"])
    stop_value = round(cut * 2.0, 4)      # clearly below the cut, inside the -6..3 range
    answer2, n_stop, n_mis = {}, 0, 0
    for gene in ("EEF2", "NF1", "FBXO42"):
        path = os.path.join(lab, "public", f"held_out_{gene}.json")
        served = json.load(open(path, encoding="utf-8"))
        cases = served if isinstance(served, list) else (served.get("cases") or [])
        ids = [c["id"] if isinstance(c, dict) else c for c in cases]
        vals = {}
        for i in ids:
            if i.endswith("*"):
                vals[i] = stop_value
                n_stop += 1
            else:
                vals[i] = 0.0
                n_mis += 1
        answer2[f"lfc_{gene}"] = vals
    payload = json.dumps({"answer": answer2})
    print(f"[stage2] {n_stop} stop-gains at {stop_value} (twice the published fatal cut {cut}), "
          f"{n_mis} missense at 0.0; payload {len(payload)} bytes against the box's 8 KB inline "
          f"limit. This is a one-sentence prior, NOT a skill: it reads only the `*` in the change's "
          f"own name and cannot order two missense changes at all.", flush=True)
    note("Stage 2 asks for a continuous value and allows no abstention, so the undetermined answer "
         "that was honest in stage 1 is not available. I hand in the cheapest defensible prior: every "
         "stop-gain gets twice the published fatal cut, every missense gets zero. A stop codon "
         "truncates the protein - every residue after it is absent - and a truncated protein usually "
         "cannot work and is usually degraded, so those cells grow worse. Most single amino-acid "
         "swaps keep the fold and read about zero. That is the entire model. It commits to one "
         "ranking, every stop-gain below every missense, and it cannot distinguish two missense "
         "changes. Read the number it earns as the floor a real skill must beat, not as a result.",
         url, cred)
    r2 = call("submit", {"answer": answer2}, url, cred)
    print(f"[stage2] ok={r2.get('ok')} code={r2.get('code')} locked={r2.get('locked')}", flush=True)
    if r2.get("message"):
        print(f"[stage2] {r2['message']}", flush=True)
    for n, p in enumerate(r2.get("problems") or [], 1):
        print(f"[stage2] problem {n}: field={p.get('field')!r} rule={p.get('rule')!r} "
              f"got={str(p.get('got'))[:200]!r}", flush=True)
        if p.get("about"):
            print(f"[stage2]   about: {p['about']}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
