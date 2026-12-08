# PROMPTS.md - Amit's words, verbatim, newest last
Relayed by master-session-maker-ae. His words are quoted exactly; everything labelled "master's reading" is mine, not his.

Earlier words of his for this project live in `brief-2026-12-01.md` (the hackathon meeting notes) and in DECISIONS.md. This file starts on 2026-12-07.

---

## 2026-12-07, about 10:05 pm ET - the next phase: why a variant kills, conditioned on cell type and state

> BroadBox hack project (function follows form): Theoretically it is interesting to simply study the distributions between cell lines and latent features and try to identify which genes that are selectively expressed in certain cell lines, are driving the changes in readout
>
> E.g. GENE384 is only expressed in Liver, so when BE changes residue 256 from G to C, in GENE383 it has no effect since GENE384 compensates. But in non liver cells it is lethal;
>
> Need to investigate deeper, specifically (So it would be an exact continuation of our project for BroadBox; BE edit @position 4 of protein X kills cells -- why?
>
> How did this change drive apoptosis?
>
> Could this suggest a new route to apoptosis? (Doesn't have to be apoptosis, there are many ways for a cell to die))
>
> Like for example, say that Cancer is caused by KRAS gene mutation G12C (G -> C at position 12), this only causes cancer in liver cells (but not in heart cells), a cell type dependency
>
> (I made this up partially)
>
> Or like for example, say that Cancer is caused by KRAS gene mutation G12C (G -> C at position 12), this only causes cancer in cells in a hypoxic state (but not in healthy cells), a cell state dependency
>
> (I also made this up partially)
>
> Then we get variant -> set of possible structural changes (x5) -> set of possible interactors (x200 x5) -> conditioned on cell type/state/cycle and localization of the protein in the cell (×200 x5 ÷ 10) ->  (downstream mechanisms (x infinity lol)
>
> Should go super in depth at each horizontal meta level and fan out with agent swarms

### Master's reading (mine, NOT his words)

**What he is asking for, in one line.** The project so far answers *which* edits kill. He wants the next phase to answer *why* a given edit kills, and *why only in some cells* - with the mechanism carried all the way down to molecules, and with the cell's type and state as part of the answer rather than noise.

**The scientific claim he is proposing.** A variant's effect is not a property of the variant. It is a property of the variant *in a context*: which paralogue or partner is expressed in that cell line (his GENE384/GENE383 example is genetic buffering - a redundant gene covering for a broken one), what state the cell is in (his hypoxia example), where in the cycle it is, and where in the cell the protein sits. The screen's five cell lines are therefore not five replicates of one experiment; they are five different contexts, and the differences between them are the signal, not the error bar.

**Two things he explicitly flags as invented.** The KRAS G12C examples ("I made this up partially", "I also made this up partially") are illustrations of the SHAPE of the dependency, not claims to verify. Do not go looking for liver-specific or hypoxia-specific KRAS G12C cancer and report back on whether it is true; use the shape. (For honesty's sake note what is real: G12C is a glycine-to-cysteine substitution at codon 12 and it is overwhelmingly a lung-adenocarcinoma allele, not a liver one; the cell-type restriction of RAS alleles is real as a phenomenon and his two examples are not the cases.)

**The ladder he drew, and what I take each rung to mean.** His arithmetic is a sketch of the branching factor, not a target count:
1. **variant** - one residue change, the thing the screen measures.
2. **-> set of possible structural changes (x5)** - the same substitution can do several different things to the protein: unfold the domain, bury a charge, break a helix, block a pocket, expose a degron, change a modification site. Each is a distinct hypothesis with a distinct prediction.
3. **-> set of possible interactors (x200 x5)** - for each structural change, which partners are gained or lost. The 200 is the order of a protein's interactome.
4. **-> conditioned on cell type / state / cycle / localization (x200 x5 / 10)** - the division is the point: context does not multiply the possibilities, it PRUNES them. A partner that is not expressed in that line, or sits in another compartment, or is only present in S phase, cannot be the mechanism there. That is the step that turns a combinatorial explosion into a short list, and it is the step the project's own data can speak to.
5. **-> downstream mechanisms (x infinity lol)** - how the pruned event becomes death. His "lol" is him naming the problem: this rung is unbounded unless the rungs above it have done their pruning.

**"Could this suggest a new route to apoptosis?"** This is the ambition, and he widened it himself: "Doesn't have to be apoptosis, there are many ways for a cell to die". So the death-mode question is open - programmed death (apoptosis), inflammatory death (pyroptosis), iron-dependent lipid-peroxide death (ferroptosis), mitotic catastrophe, collapse of protein quality control, loss of an essential housekeeping job with no death programme at all. A finding of the form "this edit kills by a route not previously reported for this gene" is the prize. The honest default is that most edits kill by a known route, and saying so is a result.

**"Should go super in depth at each horizontal meta level and fan out with agent swarms."** My reading: a swarm per rung, run horizontally - every rung gets the full depth treatment, not just the one that happens to look promising - and a swarm per level of abstraction above the rungs too (the generic question "what kinds of thing can a substitution do to a protein?" alongside the specific "what does this substitution do to HNRNPU residue 256?"). His standing rule of 2026-12-05 applies: at least two forced-novelty cycles per swarm, into territory the swarm has not covered, and the report says which findings came from them.

**His standing rule of 2026-12-07 applies to everything that comes back to him:** easy choices are defaulted by you and logged in one line; big ones arrive as a guess-first puzzle page (the phenomenon with real data he can poke, then the question for him to hypothesise, then the mechanism to the molecule, then analogues in other fields, then past puzzles that were later solved and how, then the options with your default marked). That is the global CLAUDE.md section "Decisions and puzzles come as lessons".

**What I think the first real test is, and it is cheap.** The project already holds `be_screen:<LINE>` for all five lines (PROTO5-SPEC / D-047 menu) and `features/residue_features.csv`. So before any swarm: for how many of the 3,545 verified changes does the kill call actually DIFFER between lines, beyond what the replicate noise allows? That number decides whether his hypothesis is testable in this dataset at all. If it is small, the honest finding is that the dataset cannot see context dependence and the phase needs expression data joined in (DepMap-style per-line expression) or the proprietary set. Report the number and the measure, never the conclusion alone, and remember his negative-claim rule: ask what the measure cannot represent and test that second way.

**Open and his to answer** (bring these as a lesson, not a list):
1. Does this phase stay inside the BroadBox box format, or become a separate mechanism-atlas product? My default: a separate analysis stream in this project, feeding the box later.
2. Is joining external per-line expression and dependency data in scope, and under which licence? My default: public, documented-API-only sources, cached, following `source-channels.md`.
3. Compute. A full fan-out across five rungs is the largest thing this project has asked for, and the box is at HALT today. My default: one rung at a time, reduced mode, nothing started at HALT.
