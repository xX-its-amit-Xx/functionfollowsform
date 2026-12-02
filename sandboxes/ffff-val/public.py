# The public rules of ffff-proto5: what each kind of evidence costs, and which requests the public
# description already decides are impossible. Nothing here reads a hidden value; this file ships in the
# public archive and the agent may read it.
#
# `cost` is here rather than as a fixed `experiment.price` because the whole point of this box is that the
# budget buys DIFFERENT KINDS of evidence at different prices (decision D-043), so the price depends on the
# request. BroadBox shows `cost`'s docstring to the agent word for word, which is why the rule below is
# written in plain words and not only in code.

CREDITS = {
    "be_screen": 1,          # one change's depletion, pooled over the three cell lines the label is defined on
    "be_screen:line": 1,     # the same change in ONE named cell line
    "be_guide": 2,           # every individual guide's own value for one change, and how many there are
    "be_editor": 2,          # the same change under the OTHER base editor: a true technical replicate
    "base_rate": 1,          # what share of this protein's measurable changes are fatal
    "silent_control": 1,     # what guides that change NO amino acid did - the assay's own floor
    "mechanism_prior": 1,    # what has been PUBLISHED about how this gene's variants cause disease
    "assay:abundance": 2,    # is the protein still there
    "assay:activity": 3,     # with normal abundance, does it still work
    "assay:binding": 4,      # binding to one named partner
    "dms_region": 5,         # every substitution measured at one residue, in one readout
}

# The evidence types, with the number of credits each costs. Kept here so that `cost`, `validate_request`
# and the sandbox's own oracle cannot drift apart.
PRICES = {
    "be_screen": CREDITS["be_screen"],
    "be_screen:A375": CREDITS["be_screen:line"],
    "be_screen:HA1E": CREDITS["be_screen:line"],
    "be_screen:HAP1": CREDITS["be_screen:line"],
    "be_screen:MELJUSO": CREDITS["be_screen:line"],
    "be_screen:OVCAR8": CREDITS["be_screen:line"],
    "be_guide": CREDITS["be_guide"],
    "be_editor": CREDITS["be_editor"],
    "base_rate": CREDITS["base_rate"],
    "silent_control": CREDITS["silent_control"],
    "mechanism_prior": CREDITS["mechanism_prior"],
    "assay:abundance": CREDITS["assay:abundance"],
    "assay:activity": CREDITS["assay:activity"],
    "assay:binding:BARD1": CREDITS["assay:binding"],
    "dms_region:abundance": CREDITS["dms_region"],
    "dms_region:activity": CREDITS["dms_region"],
    "dms_region:binding:BARD1": CREDITS["dms_region"],
}

BASE_EDITING = tuple(e for e in PRICES if e.startswith("be_"))
WHOLE_POSITION = tuple(e for e in PRICES if e.startswith("dms_region"))
# A whole-protein summary: it names no residue, so it takes neither `position` nor `alt_aa`, and the
# hold-out gate does not apply to it because it reports nothing about any single change.
WHOLE_PROTEIN = tuple(e for e in PRICES
                      if e.startswith(("base_rate", "silent_control", "mechanism_prior")))


def cost(request, public):
    """What each kind of evidence costs, in credits, out of the credits you are given.

    The menu is priced cheap-and-early before expensive-and-late, so that a run which asks the first
    question first and stops when the answer is there spends less than a run which buys everything.

      1  be_screen                  one amino-acid change's log2 fold change in the base-editing screen,
                                    pooled over the three cell lines the fatal label is defined on.
      1  be_screen:<CELL LINE>      the same change in ONE named line (A375, HA1E, HAP1, MELJUSO,
                                    OVCAR8). Essentiality is line-specific, and the pooled value hides
                                    whether an effect is general or one line's biology. Two of those five
                                    lines, A375 and HA1E, are NOT part of the label: buying them tells you
                                    about generality - and a great deal that is correlated with the
                                    answer, which is not the same as nothing. Measured: the five lines
                                    agree with each other at Pearson 0.79 to 0.89 on log fold change,
                                    with a mean absolute difference of about a fifth of a log unit. So
                                    a non-label line cannot BE the answer and is still strongly
                                    informative about it. An earlier version of this line said "and
                                    nothing about the answer", which was false.
      2  be_guide                   every individual guide's own value for one change, in each label line,
                                    and how many guides there are. This is the reliability purchase: most
                                    changes in this screen rest on a single guide, and two guides that make
                                    the same change differ by about a third of a log2 unit on average, so a
                                    value you have not replicated may be noise - or an edit that never
                                    happened.
      2  be_editor                  the same change measured a SECOND time, in A375, by a different
                                    cytosine base editor. This is the only true technical replicate in
                                    the box: the same amino-acid change, the same cells, two independent
                                    experiments. It is worth knowing what that replicate shows about this
                                    assay in general. Over the 3,256 missense changes measured twice, the
                                    two editors differ by 0.2032 log2 units on average, they correlate at
                                    0.874 - and only 64.8% of the changes one editor calls fatal are
                                    called fatal by the other. About a third of "fatal" is editor-specific.
                                    `editor_replicates` lists every change that carries one.
      1  base_rate                  what share of THIS protein's measurable changes are fatal, with the
                                    counts. It names no residue and buys no single answer; it tells you
                                    where to put your line. Ranking changes correctly and still calling
                                    the wrong number of them fatal is the commonest way to score near
                                    zero on a task you had largely solved, and this is the cheapest fix
                                    for it. The share among the changes you can measure is not the share
                                    among the held-out ones, and nothing here says it is.
      1  silent_control             what happened to guides that edited the DNA but left the amino-acid
                                    sequence UNCHANGED - synonymous, or silent, edits. Their true effect
                                    on the protein is exactly zero, so whatever they show is the assay
                                    and not the biology. This is the floor your predictions sit on, and
                                    it is NOT flat and NOT zero: a meaningful share of silent guides
                                    fall below the very cut used to label the answers, and how far they
                                    fall depends on which codon the editor acted on. A cytosine base
                                    editor can only destroy cytosines, so sequence composition and
                                    biology are not separable in this screen. The figures are what you
                                    are buying, so they are not printed here. Buy it for the protein in
                                    front of you before deciding what a moderately negative value means.
      1  mechanism_prior            what has been PUBLISHED about how this GENE's variants cause
                                    disease, from a curated table of mechanism-linked disease variants
                                    (the Monarch Initiative's DisMech, CC-BY 4.0), with the classes
                                    those statements suggest in both tiers of the vocabulary. Read the
                                    limits in the answer before you lean on it: it is about the GENE
                                    and not about your change, it covers a small minority of this
                                    panel, it overlaps NONE of the held-out changes, and the source is
                                    AI-drafted with human review, so it is secondhand. It is a PRIOR -
                                    a place to start and a hypothesis to test with a purchase that
                                    measures something - never evidence about a particular change.
      2  assay:abundance            is the protein still there. A low value means it is destabilised or
                                    degraded, and the causal chain ends there.
      3  assay:activity             does the protein still work. Normal abundance with low activity means a
                                    functional lesion rather than a stability problem.
      4  assay:binding:<PARTNER>    binding to one named partner, so the answer names the interface instead
                                    of guessing it. Every tested partner lost at once WITH normal abundance
                                    is not a lost interface: it is an upstream cofactor or nucleotide
                                    defect, and only a run that buys more than one partner can tell those
                                    apart.
      5  dms_region:<READOUT>       every substitution measured at ONE residue in that readout, which is the
                                    question base editing cannot answer: our editors reach only a small
                                    fraction of the possible substitutions, so "what else at this position
                                    is tolerated" has to come from saturation data.

    Three things this price list does not hide. The functional assays exist for SOME genes only - read
    `assay_coverage` in the public description before buying one; a request for a readout a gene does not
    carry is refused and costs nothing. A request for a change that was never measured, and a
    base-editing request for a held-out change, are both refused free before they are priced. And asking
    the same question twice is free: a repeat of a request you already ran costs nothing.
    """
    return PRICES.get(request.get("evidence"), 1)


def validate_request(request, public, history=()):
    """The rules the public description already decides, so that such a request is refused free.

    Four of them: a base-editing request for one of the held-out changes (those are the answer, and the
    held-out lists are published, so the refusal gives nothing away); a base-editing request for a change
    that is not in the published `measured_conditions`; and a missing substituted amino acid for an
    evidence type that needs one. Whether an assay happens to cover one particular change is NOT decided
    here, because the public description gives each assay's range and size but not its row list; the
    sandbox refuses that case free when it answers. The fourth is a residue sent with a request that
    summarises a whole protein, which names no residue at all.

    Note which rule `be_editor` falls under. Its name begins with `be_`, so it is in BASE_EDITING, and it
    inherits BOTH the never-measured check and the hold-out refusal without a line of new code. That is
    deliberate: a new base-editing purchase that forgot its own gate would sell the answer, and the
    naming convention is what makes forgetting impossible.
    """
    evidence = request.get("evidence")
    gene, position, alt = request.get("gene"), request.get("position"), request.get("alt_aa")
    problems = []

    if evidence in WHOLE_POSITION:
        if alt is not None:
            problems.append({"field": "request.alt_aa", "message":
                             f"`{evidence}` returns every substitution measured at one residue, so it takes "
                             f"no `alt_aa`. Drop the field."})
    elif evidence in WHOLE_PROTEIN:
        if alt is not None:
            problems.append({"field": "request.alt_aa", "message":
                             f"`{evidence}` is a summary of the whole protein, so it takes no `alt_aa`. "
                             f"Drop the field."})
    elif alt is None:
        problems.append({"field": "request.alt_aa", "message":
                         f"`{evidence}` is a measurement of ONE amino-acid change, so it needs `alt_aa`, the "
                         f"one-letter amino acid the residue is changed to."})

    if evidence not in WHOLE_PROTEIN and position is None:
        problems.append({"field": "request.position", "message":
                         f"`{evidence}` is a measurement at one residue, so it needs `position`. Only a "
                         f"whole-protein summary such as `base_rate` may leave it out."})

    if evidence in BASE_EDITING and alt is not None:
        if f"{gene}:{position}:{alt}" not in set(public.get("measured_conditions") or ()):
            problems.append({"field": "request", "message":
                             f"The base-editing screen holds no measurement of {gene} {position}{alt}. The "
                             f"changes it does hold are the published list `measured_conditions`."})
        else:
            for name, cases in public.items():
                if not name.startswith("held_out_"):
                    continue
                for case in cases or ():
                    got = case.get("input", case) if isinstance(case, dict) else {}
                    if (got.get("gene"), got.get("position"), got.get("alt_aa")) == (gene, position, alt):
                        problems.append({"field": "request", "message":
                                         f"{gene} {position}{alt} is the held-out change {case.get('id')}. Its "
                                         f"base-editing value is what you are asked to predict, so it cannot "
                                         f"be bought. A functional assay of the same change is a different "
                                         f"measurement and can be."})
    return problems
