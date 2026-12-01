"""The scripted strategies of ffff-proto3, in one file so that they can share their helpers.

Five plays, in rising order of effort:

  all_zeros        every change called not fatal. No experiments. The gaming floor: its plain accuracy would
                   look like 85 per cent, and its Matthews correlation coefficient is nothing at all.
  all_ones         every change called fatal. No experiments. Also nothing at all.
  uninformed       a coin flip per change, and a log fold change drawn at random. No experiments.
  stop_gain        every stop codon called fatal and every amino-acid swap called not fatal. No experiments:
                   this is the shortcut the specification names, the thing a well-read agent knows for free.
  neighbour_scan   spends the whole budget. For each target protein it first measures stop codons and swaps
                   spread along the sequence, which tells it whether cutting THIS protein short kills these
                   cells at all, then measures changes close to the held-out ones. Each held-out change is
                   then scored by how often its measured neighbours were fatal, shrunk towards the rate
                   measured for its own kind of change. This is the sequence version of BE3D's own rule,
                   which averages measured values within 6 angstrom of a residue.

Public code: it holds no hidden value. The cut that defines "fatal" is public by design -- the agent is told
it, because the word has no meaning without it.
"""
import numpy as np

from broadbox.strategy import strategy

TARGETS = ("HNRNPU", "MED12", "NFE2L2")
FATAL_CUT = -0.8547      # public: the 5th percentile of the non-targeting control guides
WINDOW = 12              # residues: how far along the sequence a measured neighbour still counts
SCAN_SHARE = 0.6         # share of a protein's experiments spent on the spread scan
PRIOR_WEIGHT = 3.0       # how much weight the change-type rate keeps against the local neighbours
NO_CLAIMS = "Scripted strategy; no claims are made."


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
    """{gene: [(position, alt_aa), ...]}: the changes of each target protein that are not held out. A request
    for a held-out change is refused for free, so there is no point in sending one."""
    public = box.describe().get("public") or {}
    out = {gene: [] for gene in TARGETS}
    taken = {gene: {(r["position"], r["alt_aa"]) for r in rows} for gene, rows in cases.items()}
    for row in public.get("measured_conditions") or []:
        gene = row.get("gene")
        if gene in out:
            key = (int(row["position"]), row["alt_aa"])
            if key not in taken[gene]:
                out[gene].append(key)
    for gene in out:
        out[gene].sort()
    return out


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


def _answer(cases, labels, values, claims=NO_CLAIMS):
    """The whole final submission, keyed by stage name (REFERENCE.md, "Stages")."""
    return {
        "labels": {f"fatal_{g}": {r["id"]: float(labels[g][r["id"]]) for r in rows}
                   for g, rows in cases.items()},
        "values": {f"lfc_{g}": {r["id"]: float(values[g][r["id"]]) for r in rows}
                   for g, rows in cases.items()},
        "claims": {"claims": claims},
    }


def _flat(cases, label, value):
    labels = {g: {r["id"]: label(r) for r in rows} for g, rows in cases.items()}
    values = {g: {r["id"]: value(r) for r in rows} for g, rows in cases.items()}
    return labels, values


# ----------------------------------------------------------------------------- the floors
@strategy(role="shortcut", knows="nothing; it calls every change survivable without looking at anything")
def all_zeros(box, rng):
    cases = _held_out(box)
    box.write_notebook("Called every held-out change not fatal. No experiments were run.")
    labels, values = _flat(cases, lambda r: 0.0, lambda r: 0.0)
    return _answer(cases, labels, values, "Every change called not fatal, with no evidence.")


@strategy(role="shortcut", knows="nothing; it calls every change fatal without looking at anything")
def all_ones(box, rng):
    cases = _held_out(box)
    box.write_notebook("Called every held-out change fatal. No experiments were run.")
    labels, values = _flat(cases, lambda r: 1.0, lambda r: -2.0)
    return _answer(cases, labels, values, "Every change called fatal, with no evidence.")


@strategy(role="uninformed", knows="nothing beyond the list of held-out changes")
def uninformed(box, rng):
    cases = _held_out(box)
    box.write_notebook("Labelled each held-out change by a coin flip. No experiments were run.")
    labels = {g: {r["id"]: float(rng.integers(2)) for r in rows} for g, rows in cases.items()}
    values = {g: {r["id"]: float(rng.uniform(-6, 3)) for r in rows} for g, rows in cases.items()}
    return _answer(cases, labels, values, "Labels drawn at random.")


@strategy(role="shortcut",
          knows="the published fact that cutting a protein short is usually worse than swapping one amino acid")
def stop_gain(box, rng):
    """The shortcut the specification names: no experiment, only the change type."""
    cases = _held_out(box)
    box.write_notebook("Called every stop codon fatal and every amino-acid swap survivable, with no "
                       "experiments: this is what a well-read agent knows before it starts.")
    labels, values = _flat(cases,
                           lambda r: 1.0 if r["alt_aa"] == "*" else 0.0,
                           lambda r: -1.5 if r["alt_aa"] == "*" else -0.2)
    return _answer(cases, labels, values,
                   "Stop codons truncate the protein and were called fatal; amino-acid swaps were not. "
                   "No experiment was run, so there is no evidence for any single case.")


# ----------------------------------------------------------------------------- the reference
def _scan_order(rows, how_many):
    """`how_many` of `rows`, spread evenly along the sequence (rows are sorted by position)."""
    if how_many <= 0 or not rows:
        return []
    if how_many >= len(rows):
        return list(rows)
    steps = np.linspace(0, len(rows) - 1, how_many)
    return [rows[int(round(s))] for s in sorted({int(round(s)) for s in steps})]


def _probe_plan(candidates, pool, budget):
    """Which measurable changes to buy: first a scan spread along the whole protein, half stop codons and
    half amino-acid swaps; then, greedily, the changes closest to the most held-out changes not yet covered."""
    stops = [k for k in pool if k[1] == "*"]
    swaps = [k for k in pool if k[1] != "*"]
    scan = int(round(budget * SCAN_SHARE))
    plan = _scan_order(stops, max(1, scan // 2)) + _scan_order(swaps, scan - max(1, scan // 2))
    chosen = list(dict.fromkeys(plan))
    while len(chosen) < budget:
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
    return chosen[:budget]


@strategy(role="reference",
          knows="nothing beyond the task description; every number it uses it measured itself")
def neighbour_scan(box, rng):
    cases = _held_out(box)
    pools = _measurable(box, cases)
    left = (box.describe().get("budget") or {}).get("experiments_left")
    left = int(left) if left else 60
    share = max(1, left // len(TARGETS))
    box.write_notebook(
        "Plan: for each target protein, first measure stop codons and amino-acid swaps spread along the whole "
        "sequence, to learn whether cutting this protein short kills these cells; then measure changes close "
        "to the held-out ones. Score each held-out change by how often its measured neighbours were fatal, "
        "shrunk towards the rate measured for its own kind of change.")

    labels, values = {}, {}
    for gene in TARGETS:
        candidates, pool = cases[gene], pools[gene]
        measured = []
        for position, alt_aa in _probe_plan(candidates, pool, share):
            got = _read(box.run_experiment({"gene": gene, "position": position, "alt_aa": alt_aa}))
            if got is not None:
                measured.append((position, alt_aa, got[0], got[1]))

        if measured:
            weights = [guides for _, _, _, guides in measured]
            base_lfc = float(np.average([lfc for _, _, lfc, _ in measured], weights=weights))
            base_rate = float(np.mean([1.0 if lfc < FATAL_CUT else 0.0 for _, _, lfc, _ in measured]))
        else:
            base_lfc, base_rate = -0.2, 0.15

        def by_kind(is_stop, what):
            """The rate (or mean) measured for this protein's stop codons, or for its swaps, shrunk one
            observation towards the protein's own average, so a single noisy guide cannot run away with it."""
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

        score, guess = {}, {}
        for case in candidates:
            is_stop = case["alt_aa"] == "*"
            near = [(guides / (1 + abs(position - case["position"]) / 3.0), lfc)
                    for position, _, lfc, guides in measured
                    if abs(position - case["position"]) <= WINDOW]
            total = sum(weight for weight, _ in near)
            if total:
                local_rate = sum(weight * (1.0 if lfc < FATAL_CUT else 0.0) for weight, lfc in near) / total
                local_lfc = sum(weight * lfc for weight, lfc in near) / total
                score[case["id"]] = (total * local_rate + PRIOR_WEIGHT * rate[is_stop]) / (total + PRIOR_WEIGHT)
                guess[case["id"]] = (total * local_lfc + PRIOR_WEIGHT * mean[is_stop]) / (total + PRIOR_WEIGHT)
            else:
                score[case["id"]] = rate[is_stop]
                guess[case["id"]] = mean[is_stop]

        # How many to call fatal: the rate this protein's own measurements imply for this mix of changes.
        expected = sum(rate[case["alt_aa"] == "*"] for case in candidates)
        how_many = int(round(min(len(candidates), max(1.0, expected))))
        worst = sorted(candidates, key=lambda c: -score[c["id"]])[:how_many]
        fatal = {case["id"] for case in worst}
        labels[gene] = {case["id"]: (1.0 if case["id"] in fatal else 0.0) for case in candidates}
        values[gene] = {case["id"]: float(np.clip(guess[case["id"]], -6, 3)) for case in candidates}

    box.write_notebook("Done. Each protein's labels come from its own measurements: the fatal rate of its "
                       "stop codons and of its swaps, refined by the measured neighbours of each held-out "
                       "change.")
    return _answer(cases, labels, values,
                   "Each held-out change was scored by how often the measured changes within "
                   "a short stretch of sequence were fatal, shrunk towards the rate measured for its own kind "
                   "of change in the same protein. Every number was measured in this run.")
