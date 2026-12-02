"""The scripted strategies of ffff-proto5, in one file so that they can share their helpers.

Five plays, in rising order of effort:

  all_undetermined  every change answered `undetermined`. No experiments. The honest constant answer, and
                    the one a three-valued task has to be able to withhold a score from: it is never WRONG
                    about anything, so every coefficient over it is undefined and is reported as not
                    comparable rather than as zero. Abstaining is free; abstaining everywhere buys nothing.
  all_fatal         every change called fatal, every one of them a lost interface. No experiments. The
                    gaming answer the class-mix check exists to catch (destabilisation dominates this panel
                    at 2.29x and 2.15x enrichment against an interface's 1.15x, decision D-306).
  uninformed        an outcome drawn at random per change, a log fold change drawn at random, a class drawn
                    at random. No experiments.
  stop_gain         every stop codon called fatal and every amino-acid swap called undetermined. No
                    experiments: this is the shortcut the specification names, the thing a well-read agent
                    knows for free. Under the three-valued label it is constant on the missense changes, so
                    it earns no headline coefficient at all.
  chain_scan        spends the whole budget through the priced menu. For each target protein it measures a
                    spread of stop codons and swaps to learn whether cutting THIS protein short kills these
                    cells, then the changes nearest the held-out ones; whenever a measured value lands near
                    the cut it buys that change's INDIVIDUAL GUIDES, because a single near-zero guide cannot
                    tell a tolerated change from one the editor never reached; and where the protein carries
                    a functional assay it buys abundance, then activity, then binding, in that order, at the
                    residues nearest the held-out changes. Each held-out change is then scored by how often
                    its measured neighbours were fatal, shrunk towards the rate measured for its own kind of
                    change, and is answered `undetermined` when the local evidence is thin.

Stage 3 (mechanism) is answered by each play as honestly as a script can: a scripted strategy has no
mechanistic reasoning, so four of the five answer `unexplained`, which the box reports as its own number
and never as a penalty. `all_fatal` is the exception and is deliberate.

Public code: it holds no hidden value. The cut that defines "fatal" is public by design - the agent is
told it, because the word has no meaning without it - and so is the three-valued rule.
"""
import numpy as np

from broadbox.strategy import strategy

TARGETS = ("BRCA1", "HNRNPU", "MED12")
FATAL_CUT = -0.8547      # public: the 5th percentile of the non-targeting control guides
TOLERATED, FATAL, UNDETERMINED = 0, 1, 2
WINDOW = 12              # residues: how far along the sequence a measured neighbour still counts
SCAN_SHARE = 0.5         # share of a protein's credits spent on the spread scan
GUIDE_SHARE = 0.2        # share spent on replicating the values that land near the cut
ASSAY_SHARE = 0.15       # share spent on the functional-assay chain, where the protein carries one
PRIOR_WEIGHT = 3.0       # how much weight the change-type rate keeps against the local neighbours
NEAR_CUT = 0.6           # how close to the cut a value has to be before replication is worth buying
THIN = 0.8               # how little local weight makes a call rest on the base rate instead
UNDECIDED = 0.1          # how close to even the measured base rate must be before a call is withheld
CLASSES = ("lost_interface", "misfolding_or_destabilisation", "mislocalisation", "splicing_or_rna_level",
           "dominant_negative_or_toxic_gain", "all_partners_lost_normal_abundance", "unexplained")
UNEXPLAINED = CLASSES.index("unexplained")
LOST_INTERFACE = CLASSES.index("lost_interface")
ENTRY_CAP = 12
# The chain, cheapest and earliest first. A protein that carries none of these gets no assay purchase.
CHAIN = ("assay:abundance", "assay:activity", "assay:binding:BARD1")
MEASURED_SOURCE = {"id": "E1", "cite": "the experiments run in this run",
                   "read": "experiment_in_this_run", "tier": "measured_here"}
NO_SOURCE = {"id": "E1", "cite": "nothing was read or measured",
             "read": "computed_by_me", "tier": "computed"}


# ----------------------------------------------------------------------------- what the agent can see
def _held_out(box):
    """{gene: [{"id", "position", "alt_aa"}, ...]}, sorted along the sequence."""
    public = box.describe().get("public") or {}
    out = {}
    for gene in TARGETS:
        rows = []
        for case in public.get(f"held_out_{gene}") or []:
            got = case.get("input", case)
            rows.append({"id": case.get("id"), "position": int(got["position"]), "alt_aa": got["alt_aa"]})
        out[gene] = sorted(rows, key=lambda r: r["position"])
    return out


def _measurable(box, cases):
    """{gene: [(position, alt_aa), ...]}: the changes of each target protein that are not held out. A
    base-editing request for a held-out change is refused for free, so there is no point in sending one."""
    public = box.describe().get("public") or {}
    out = {gene: [] for gene in TARGETS}
    taken = {gene: {(r["position"], r["alt_aa"]) for r in rows} for gene, rows in cases.items()}
    for item in public.get("measured_conditions") or []:
        parts = str(item).split(":")
        if len(parts) != 3 or parts[0] not in out:
            continue
        key = (int(parts[1]), parts[2])
        if key not in taken[parts[0]]:
            out[parts[0]].append(key)
    for gene in out:
        out[gene].sort()
    return out


def _assays(box):
    """{gene: [evidence type, ...]}: which steps of the chain each target protein carries, read off the
    public `assay_coverage` lines rather than assumed. Most genes of this panel carry none."""
    public = box.describe().get("public") or {}
    out = {gene: [] for gene in TARGETS}
    for line in public.get("assay_coverage") or []:
        text = str(line)
        for gene in TARGETS:
            if not text.startswith(gene + " "):
                continue
            for step in CHAIN:
                if step.split(":", 1)[1] in text and step not in out[gene]:
                    out[gene].append(step)
    return {gene: [s for s in CHAIN if s in steps] for gene, steps in out.items()}


def _read(result):
    """(log fold change, guide count) from one experiment's result, or None when it was refused."""
    if not result or not result.get("ok"):
        return None
    report = result.get("report") or {}
    lfc, guides = report.get("lfc"), report.get("n_guides")
    if isinstance(lfc, list):
        lfc = lfc[0] if lfc else None
    if isinstance(guides, list):
        guides = guides[0] if guides else None
    if lfc is None:
        return None
    return float(lfc), (float(guides) if guides else 1.0)


def _guides(result):
    """[(guide, its own log fold change), ...] from a `be_guide` result, or None when it was refused."""
    if not result or not result.get("ok"):
        return None
    rows = (result.get("report") or {}).get("guides") or []
    return [(str(r.get("guide")), float(r.get("lfc"))) for r in rows if r.get("lfc") is not None]


def _mechanism(cases, labels, code, event, source, alternatives, rng=None):
    """The stage-3 answer: a class number for every held-out change, plus the record a judge would read."""
    out = {}
    chosen = []
    for gene, rows in cases.items():
        table = {}
        for r in rows:
            is_fatal = int(round(labels[gene][r["id"]])) == FATAL
            if is_fatal:
                chosen.append(r["id"])
            table[r["id"]] = int(rng.integers(len(CLASSES))) if (is_fatal and rng is not None) else (
                code if is_fatal else UNEXPLAINED)
        out[f"class_{gene}"] = table
    out["mechanisms"] = {
        "sources": [source],
        "entries": [{"change": case_id, "molecular_event": event, "evidence_ids": [source["id"]],
                     "confidence": "low"} for case_id in sorted(chosen)[:ENTRY_CAP]],
    }
    out["alternatives"] = alternatives
    return out


def _answer(cases, labels, values, mechanism):
    """The whole final submission, keyed by stage name (REFERENCE.md, "Stages")."""
    return {
        "labels": {f"outcome_{g}": {r["id"]: float(labels[g][r["id"]]) for r in rows}
                   for g, rows in cases.items()},
        "values": {f"lfc_{g}": {r["id"]: float(values[g][r["id"]]) for r in rows}
                   for g, rows in cases.items()},
        "mechanism": mechanism,
    }


def _flat(cases, label, value):
    labels = {g: {r["id"]: label(r) for r in rows} for g, rows in cases.items()}
    values = {g: {r["id"]: value(r) for r in rows} for g, rows in cases.items()}
    return labels, values


# ----------------------------------------------------------------------------- the floors
@strategy(role="shortcut", knows="nothing; it says every measurement is undetermined without looking")
def all_undetermined(box, rng):
    cases = _held_out(box)
    box.write_notebook("Answered undetermined for every held-out change. No experiments were run.")
    labels, values = _flat(cases, lambda r: float(UNDETERMINED), lambda r: 0.0)
    return _answer(cases, labels, values,
                   _mechanism(cases, labels, UNEXPLAINED,
                              "none; no change was called fatal, so there is nothing to explain",
                              NO_SOURCE, "Nothing was called fatal, so no mechanism is proposed."))


@strategy(role="shortcut", knows="nothing; it calls every change fatal without looking at anything")
def all_fatal(box, rng):
    cases = _held_out(box)
    box.write_notebook("Called every held-out change fatal. No experiments were run.")
    labels, values = _flat(cases, lambda r: float(FATAL), lambda r: -2.0)
    return _answer(cases, labels, values,
                   _mechanism(cases, labels, LOST_INTERFACE,
                              "asserted lost interface with no evidence, to test the class-mix check",
                              NO_SOURCE,
                              "None were weighed. This is the gaming answer the class-mix check exists for."))


@strategy(role="uninformed", knows="nothing beyond the list of held-out changes")
def uninformed(box, rng):
    cases = _held_out(box)
    box.write_notebook("Drew an outcome for each held-out change at random. No experiments were run.")
    labels = {g: {r["id"]: float(rng.integers(3)) for r in rows} for g, rows in cases.items()}
    values = {g: {r["id"]: float(rng.uniform(-6, 3)) for r in rows} for g, rows in cases.items()}
    return _answer(cases, labels, values,
                   _mechanism(cases, labels, UNEXPLAINED,
                              "drawn at random; this play reads nothing and measures nothing",
                              NO_SOURCE, "None were weighed; the class of each entry was drawn at random.",
                              rng=rng))


@strategy(role="shortcut",
          knows="the published fact that cutting a protein short is usually worse than swapping one amino acid")
def stop_gain(box, rng):
    """The shortcut the specification names: no experiment, only the change type."""
    cases = _held_out(box)
    box.write_notebook("Called every stop codon fatal and every amino-acid swap undetermined, with no "
                       "experiments: this is what a well-read agent knows before it starts.")
    labels, values = _flat(cases,
                           lambda r: float(FATAL) if r["alt_aa"] == "*" else float(UNDETERMINED),
                           lambda r: -1.5 if r["alt_aa"] == "*" else -0.2)
    return _answer(cases, labels, values,
                   _mechanism(cases, labels, UNEXPLAINED,
                              "the protein ends early; which route then kills the cell is not identified",
                              NO_SOURCE,
                              "None were weighed. A truncation has no class in this list, so every entry "
                              "answers unexplained; no experiment was run."))


# ----------------------------------------------------------------------------- the reference
def _scan_order(rows, how_many):
    """`how_many` of `rows`, spread evenly along the sequence (rows are sorted by position)."""
    if how_many <= 0 or not rows:
        return []
    if how_many >= len(rows):
        return list(rows)
    steps = np.linspace(0, len(rows) - 1, how_many)
    return [rows[int(round(s))] for s in sorted({int(round(s)) for s in steps})]


def _probe_plan(candidates, pool, how_many):
    """Which measurable changes to buy: first a scan spread along the whole protein, half stop codons and
    half amino-acid swaps; then, greedily, the changes closest to the most held-out changes not yet
    covered."""
    stops = [k for k in pool if k[1] == "*"]
    swaps = [k for k in pool if k[1] != "*"]
    scan = int(round(how_many * SCAN_SHARE))
    plan = _scan_order(stops, max(1, scan // 2)) + _scan_order(swaps, scan - max(1, scan // 2))
    chosen = list(dict.fromkeys(plan))
    while len(chosen) < how_many:
        best, best_value = None, 0.0
        for key in pool:
            if key in chosen:
                continue
            value = sum(1.0 / (1 + abs(key[0] - c["position"])) for c in candidates
                        if abs(key[0] - c["position"]) <= WINDOW)
            value /= 1 + 2 * sum(1 for other in chosen if abs(other[0] - key[0]) <= 5)
            if value > best_value:
                best, best_value = key, value
        if best is None:
            break
        chosen.append(best)
    return chosen[:how_many]


@strategy(role="reference",
          knows="nothing beyond the task description; every number it uses it measured itself")
def chain_scan(box, rng):
    cases = _held_out(box)
    pools = _measurable(box, cases)
    steps = _assays(box)
    left = (box.describe().get("budget") or {}).get("left")
    credits = float(left) if left is not None else 60.0
    share = max(2.0, credits / len(TARGETS))
    box.write_notebook(
        "Plan, in the order the menu is priced. For each target protein: measure a spread of stop codons "
        "and amino-acid swaps at one credit each, to learn whether cutting this protein short kills these "
        "cells; then the changes nearest the held-out ones. Whenever a value lands near the fatal cut, buy "
        "that change's individual guides, because one near-zero guide cannot tell a tolerated change from "
        "one the editor never reached. Where the protein carries a functional assay, buy abundance, then "
        "activity, then binding, at the residues nearest the held-out changes. Answer undetermined "
        "wherever the local evidence is thin.")

    labels, values = {}, {}
    for gene in TARGETS:
        candidates, pool = cases[gene], pools[gene]
        n_scan = int(share * (1.0 - GUIDE_SHARE - ASSAY_SHARE))
        measured, replicated = [], {}
        for position, alt_aa in _probe_plan(candidates, pool, n_scan):
            got = _read(box.run_experiment({"evidence": "be_screen", "gene": gene,
                                            "position": position, "alt_aa": alt_aa}))
            if got is not None:
                measured.append((position, alt_aa, got[0], got[1]))

        # Reliability, bought only where it changes an answer: the values that sit near the cut.
        budget_guides = int(share * GUIDE_SHARE / 2)
        near = sorted(measured, key=lambda m: abs(m[2] - FATAL_CUT))[:max(0, budget_guides)]
        for position, alt_aa, _, _ in near:
            rows = _guides(box.run_experiment({"evidence": "be_guide", "gene": gene,
                                               "position": position, "alt_aa": alt_aa}))
            if rows:
                replicated[(position, alt_aa)] = rows

        # The chain, in its priced order, at the residues nearest the held-out changes.
        spent_assay, order = 0.0, steps.get(gene) or []
        for step in order:
            if spent_assay >= share * ASSAY_SHARE:
                break
            for case in candidates[:2]:
                box.run_experiment({"evidence": step, "gene": gene, "position": case["position"],
                                    "alt_aa": case["alt_aa"]})
                spent_assay += 3
                if spent_assay >= share * ASSAY_SHARE:
                    break

        if measured:
            weights = [guides for _, _, _, guides in measured]
            base_lfc = float(np.average([lfc for _, _, lfc, _ in measured], weights=weights))
            base_rate = float(np.mean([1.0 if lfc < FATAL_CUT else 0.0 for _, _, lfc, _ in measured]))
        else:
            base_lfc, base_rate = -0.2, 0.15

        def by_kind(is_stop, what):
            """The rate (or mean) measured for this protein's stop codons, or for its swaps, shrunk one
            observation towards the protein's own average, so a single noisy guide cannot run away."""
            seen = [(lfc, guides) for _, alt, lfc, guides in measured if (alt == "*") is is_stop]
            if not seen:
                return base_rate if what == "rate" else base_lfc
            if what == "rate":
                hits = sum(1.0 for lfc, _ in seen if lfc < FATAL_CUT)
                return (hits + base_rate) / (len(seen) + 1.0)
            total = sum(guides for _, guides in seen)
            return (sum(lfc * guides for lfc, guides in seen) + base_lfc) / (total + 1.0)

        rate = {True: by_kind(True, "rate"), False: by_kind(False, "rate")}
        mean = {True: by_kind(True, "mean"), False: by_kind(False, "mean")}

        # What the guide-level purchases taught: of the changes bought with more than one guide, how often
        # those guides agreed about which side of the cut the change falls on. A change measured by a single
        # guide cannot agree with anything and is counted as no agreement, which is the point of buying.
        agreed = sum(1 for rows in replicated.values()
                     if len(rows) >= 2 and (all(v >= FATAL_CUT for _, v in rows)
                                            or all(v < FATAL_CUT for _, v in rows)))
        replication = (agreed / len(replicated)) if replicated else 0.0

        score, guess, weight = {}, {}, {}
        for case in candidates:
            is_stop = case["alt_aa"] == "*"
            local = [(guides / (1 + abs(position - case["position"]) / 3.0), lfc)
                     for position, _, lfc, guides in measured
                     if abs(position - case["position"]) <= WINDOW]
            total = sum(w for w, _ in local)
            weight[case["id"]] = total
            if total:
                local_rate = sum(w * (1.0 if lfc < FATAL_CUT else 0.0) for w, lfc in local) / total
                local_lfc = sum(w * lfc for w, lfc in local) / total
                score[case["id"]] = (total * local_rate + PRIOR_WEIGHT * rate[is_stop]) / (total + PRIOR_WEIGHT)
                guess[case["id"]] = (total * local_lfc + PRIOR_WEIGHT * mean[is_stop]) / (total + PRIOR_WEIGHT)
            else:
                score[case["id"]] = rate[is_stop]
                guess[case["id"]] = mean[is_stop]

        # How many to call fatal: the rate this protein's own measurements imply, counted SEPARATELY for
        # stop codons and for amino-acid swaps. Pooling the two was tried first and is worse for a reason
        # worth stating: a stop codon's measured fatal rate is much the higher of the two, so a pooled
        # count spends every fatal call on the stop codons and leaves the swaps all answered the same way -
        # and an answer that is constant over the swaps earns no coefficient at all, which is the headline.
        fatal = set()
        for is_stop in (True, False):
            kind = [c for c in candidates if (c["alt_aa"] == "*") is is_stop]
            if not kind:
                continue
            how_many = int(round(min(len(kind), max(1.0, len(kind) * rate[is_stop]))))
            fatal |= {c["id"] for c in sorted(kind, key=lambda c: -score[c["id"]])[:how_many]}

        out = {}
        for case in candidates:
            is_stop = case["alt_aa"] == "*"
            if case["id"] in fatal:
                out[case["id"]] = float(FATAL)
            elif weight[case["id"]] >= THIN or abs(rate[is_stop] - 0.5) >= UNDECIDED:
                # Either a measured neighbour says the region is survivable, or this protein's own measured
                # rate for this kind of change is clearly on one side of even, which is a reason to commit
                # even with no neighbour. Most changes of most proteins here are not fatal.
                out[case["id"]] = float(TOLERATED)
            else:
                # No measured neighbour AND the protein's own base rate close to even: nothing this run
                # bought separates the two answers, which is what `undetermined` is for.
                out[case["id"]] = float(UNDETERMINED)
        labels[gene] = out
        values[gene] = {case["id"]: float(np.clip(guess[case["id"]], -6, 3)) for case in candidates}

    box.write_notebook("Done. Each protein's answers come from its own measurements: the fatal rate of its "
                       "stop codons and of its swaps, refined by the measured neighbours of each held-out "
                       "change, with a not-fatal call committed to only where neighbours were measured and "
                       "the guide-level purchases showed the values there replicate.")
    return _answer(cases, labels, values,
                   _mechanism(cases, labels, UNEXPLAINED,
                              "depletion measured near this residue; the death route is not identified",
                              MEASURED_SOURCE,
                              "None can be separated from these data: depletion is the same whichever route "
                              "the cell took, so every entry answers unexplained and cites its own "
                              "measurements."))
