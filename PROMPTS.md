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

---

## 2026-12-08, about 1:15 am ET - the end deliverable, stated

> The end deliverable should be a functioning broadbox with leakage proof ground truths, with ground truths logged to dashboard with provenance and sources; and then figures checked; along sith the cloudflare dashboard with the project full in depth swarm clickabke dropdownabke figure animation seeep

### Master's reading (mine, NOT his words)

He is naming what "done" means for this project, so that the mechanism phase in the entry above has a target to land in rather than being open-ended research. Four parts, and all four must hold at once:

**1. A functioning BroadBox.** One box, not five prototypes. Today the folder holds `ffff-proto` through `ffff-proto5` plus `variantbox/`, and proto5 is the merged one. My reading: pick the box that ships, name it, and let the rest stand as `_backup`. "Functioning" has a concrete test already in the repo: `check_all.py` at 0 hard failures and 0 errors, AND an actual LLM agent completing a run end to end through `harness/run_agent.py`. As of the last STATE entry no agent and no model judge had ever run proto4 or proto5 - that gap is the single biggest thing between here and his word "functioning", and it does not need new science, only a run.

**2. Leakage-proof ground truths.** Stronger than "leak audit clean". The audit already caught itself reading the wrong key (`fatal` when the label had become `outcome`) and found 0 labels on its first proto5 pass, which is exactly the failure mode that makes an audit worthless. So: the audit must enumerate the surfaces it checks and assert that the label keys it searched are the keys the box actually writes, and fail loudly when it finds zero needles. Then prove it the other way round too - an agent with no experiments must score at the floor, and a free shortcut must not beat the reference. That was the real finding of u20/u23 (a stop-gain shortcut matched the reference, so the shortcut was removed rather than beaten), and it belongs on the dashboard as a published number, not in a notes file.

**3. Ground truths logged to the dashboard with provenance and sources.** Every ground-truth row visible with where it came from: the screen and which lines, the guide count behind it (the hidden-vs-shown distinction matters, since "fatal iff one guide" scores MCC +0.87 and must stay private), the assay accession and offset where one exists (MaveDB urn, verified by reference-amino-acid agreement, with the percentage), the paper and whether it was read in full or abstract-only, and the read method tier. His standing rules bind here: a resolving identifier is not a verified citation, and our own reports are not sources. Anything SUMMARY-tagged (the u7 s1/s7/s8/s9 downgrade) cannot be quoted as verbatim on a public page.

**4. "and then figures checked".** My reading of the order: the figures come after the ground truths are provenance-complete, and each figure is checked against the table it claims to draw - axis, n, what was excluded and why, and whether the claim in the caption is the claim the numbers support. A figure is a negative-claim generator, so the negative-claims audit applies to captions too.

**5. The Cloudflare dashboard, at full depth.** "project full in depth swarm clickabke dropdownabke figure animation seeep" - I read this as: the whole project, researched by swarm to full depth, presented under the two standing specs, which this project has never been held to. Those are `router\specs\dashboard-spec.md` (drop-downs, nested clickable terms, a layman reaches it and feels up to speed, low verbosity, images and interactive figures over prose, three depths on every node, phone first) and `router\specs\deep-clickable.md` (every token clickable, not every heading; each card a vantage point with exits up, down and sideways). "figure animation" means the mechanism is animated where an animation carries it better than a static picture - the edit happening, the domain destabilising, the partner failing to bind. I read "seeep" as "sweep": the swarm sweeps the project's full depth, not a highlights reel.
  Note the move: the live page is a Worker (`ffff-dev-dashboard.ashenoy000.workers.dev`), and he said Cloudflare dashboard, which per the spec means Cloudflare **Pages**, public, multi-page, phone-first. Treat the Worker as the dev page and build the Pages site as the deliverable.

**What is NOT in scope without his word:** publishing anything containing the private tables, the proprietary Broad set, or the held-out labels; and his earlier blocker stands - the Google Doc is his alone.

**Easy choices you should default and log, not ask:** which prototype ships, what the Pages project is called, figure library, animation format, the order the rungs of the mechanism ladder are swept. **Bring as a guess-first puzzle page:** anything where the data cannot answer the question he is asking, above all the between-line disagreement number from the entry above - because if that number is small, the mechanism phase and this deliverable need a different dataset, and that is his call to make with the numbers in front of him.

## 2026-12-09 (decision block answered to the master session, relayed verbatim)

> Project: functionfollowsform (validation box instructions)
> Q1: Substitute the three gene names (EEF2, FBXO42, NF1) and their biology paragraph in ffff-val/instructions.md, and change nothing else?
> A1: Yes (default, the session's own)

Master's reading (mine): he sent the block back unchanged, so the default stands: make that substitution and nothing else.

## 2026-12-09, second block (answered to the master session, relayed verbatim)

> This is for project functionfollowsform (BroadBox):
> Q1: Publish the shortcut's rule and its 0.87 score on the dashboard, or publish only the finding that a free shortcut matched the reference and withhold the recipe?
> A1: Publish the finding, withhold the rule and the number (default)
> Q2: Is joining public per-line expression and dependency data in scope for the mechanism phase?
> A2: Yes - public documented-API sources only, cached, per the source-channels rules (default)
> Q3: Correct the box's stated replicate-noise constant, or publish the per-change measured spread alongside it?
> A3: Publish the measured spread alongside; do not silently change a number the box has already reported (default)
> Q4: Fix the validation box's instructions, which currently tell an agent to study the test box's three genes?
> A4: Yes - fix the gene names; this is what blocks a run (default)
> Q5: Which box ships as the deliverable - proto5, as the 12-08 relay says, or proto6 plus ffff-val, which every measurement we have is on?
> A5: proto6 + ffff-val, since the entire measurement record is on them (default)

Master's reading (mine): all five defaults stand.
- Q1: the dashboard states the finding (a free shortcut matched the reference) and withholds both the rule and the 0.87; check the built pages and any JSON they load, not only the visible text, so the recipe is not recoverable from the page source.
- Q2: public documented-API sources only, each response cached, each host checked against router\specs\source-channels.md; nothing from the unpublished Broad dataset is joined into anything public.
- Q3: publish the measured per-change spread beside the stated constant, labelled as measured, with the date; the original number stays visible.
- Q4: same as his earlier answer today (substitute the three gene names and their biology paragraph, nothing else).
- Q5 CORRECTS the 12-08 relay: the deliverable is proto6 + ffff-val, not proto5. Where my earlier relay said proto5, this answer wins; note the correction in STATE.md and BRAIN.md.

## 2026-12-09 (decision block answered to the master session, relayed verbatim)

> DECISION BLOCK - function follows form
> Q1. Should the RT-PCR, if anyone runs it, be redesigned to flank 207-294 as above?
> A1. Yes - and do not run the 219-236 version (default)
> Q2. Apply the piecewise map to NF1's 18 features in the box's uniprot_features.json, so its own numbering note becomes true? (asked before)
> A2. Yes (default)
> Q3. Authorise rewriting the box's isoform paragraph now the facts are verified? (asked before)
> A3. Yes (default)
> Q4. STILL BLOCKING A RESULT AT ALL: remove the "by": "assistant" lines from the D2 and E16 notes so a box can read "ready for review"? All five boxes carry them.
> A4. Yes (default)
> Q5. STILL BLOCKING A RESULT AT ALL: create the Google Doc shared with the two organiser addresses as EDITORS? The scores get written there - without it there is no result even if the code is in. Only you can do this.
> A5. Yes (default)

### The master session's reading (mine, not his)
- Q1, Q2, Q3: defaults stand. RT-PCR design flanks 207-294, the 219-236 version is not run; apply the piecewise map to NF1's 18 features; rewrite the isoform paragraph from the verified facts.
- **Q4: yes, with one check first.** Removing the "by": "assistant" lines changes what the box says about who wrote those notes. Before removing them, read the organisers' rules on AI assistance and on what "ready for review" attests. If the rules require AI use to be disclosed, or if that field IS the disclosure, keep the disclosure somewhere the organisers will see it (README, the submission note, the write-up) and say where; if the field exists only as an internal draft marker that a human clears on accepting the note, clearing it on his yes is exactly its purpose. Either way record in TO-OWNER.md that the lines were removed on his instruction of 2026-12-09, and do not describe the notes anywhere as written without AI help. If the rules forbid what this would do, stop and tell him instead.
- **Q5: his yes, and his action.** You said only he can create the Google Doc shared with the two organiser addresses as editors. He has said yes; until the document exists and you have its link, the result is still blocked. Put the exact steps and the two addresses at the top of your next email to him (direct email, not a task), and say what to paste back.

## 2026-12-09 (decision block answered to the master session, relayed verbatim)

> DECISION BLOCK - function follows form
>
> Q1. Shall I read E3's own source in the BroadBox package to find what it actually compares, before anyone changes the box?
> A1. Yes - read it, then report what the leak really is (default)
>
> Q2. The other part of "not ready": 3 flags without a note. Shall I write those notes?
> A2. Yes (default)
>
> Q3. Do you want the same check run on proto6, so we know both halves of the deliverable?
> A3. Yes (default)
>
> By the way, the hackathon is over. We're just doing this to actually publish this box so that people can actually test their AI scientists or agents within it.

### The master session's reading (mine, not his)
- Q1 to Q3: defaults stand. Read E3's source and report what the leak really is before anything in the box changes; write the three missing notes; run the same check on proto6.
- **His last two sentences change the frame, and that matters for three things already in motion.** The hackathon is over; the goal now is a PUBLISHED box that other people can run their AI scientists and agents in.
  1. Quality bar: it has to work for a stranger, not score for a judge. So the leak check (Q1) matters more, not less - a benchmark box that leaks its answer is useless to the people he wants to serve - and the box needs a README a newcomer can follow, a licence, a clear statement of what is measured, and the known limits.
  2. This morning's Q4 and Q5 were framed around the hackathon's organisers ("ready for review", a Google Doc shared with two organiser addresses for scores). Re-examine both under the new frame and tell him in your next block whether each is still needed: if no organiser is scoring any more, the Google Doc may be moot, and the "by": "assistant" lines stop being a gate and become simply a question of honest attribution in a public artefact - where the straightforward answer is to say plainly in the published box that the notes were drafted with AI assistance and reviewed by him.
  3. His earlier ruling stands and now bites: "Publish the finding, withhold the rule and the number" (BroadBox, 2026-12-09), public documented-API sources only, cached. Publishing itself is still his yes at the moment of publishing, with a pre-publication checklist: nothing Broad-internal or unpublished, no credentials, licences of every bundled data source compatible with redistribution, the leak test passing.
- Add it to router\shareables.md if it is not there (a public evaluation box for AI scientists is exactly that list's purpose).

## 2026-12-09 (decision block answered to the master session, relayed verbatim)

> DECISION BLOCK - function follows form
>
> Q1. Confirm the E3 leak exception by deleting "by": "assistant" from that note?
> A1. Read it first, then yes if you agree - or tell me to ask the organisers instead (default)
>
> Q2. Create the Google Doc and send me the link?
> A2. Yes - and this is still the only hard blocker I cannot touch (default)
>
> Q3. Do the same note work on proto6, so both halves of the deliverable are ready?
> A3. Yes (default)
>
> Q4. Repack after all this? It changes both archive hashes, so the submission lines change with it.
> A4. Yes - repack, then I send you the new hashes (default)

### The master session's reading (mine, not his)
- **Q1 is NOT yet a yes.** He returned your default unchanged, and your default is conditional on him having read the note ("Read it first, then yes if you agree"). Nothing he wrote says he has read it. Do not delete the line. The master has put a plain summary of the E3 note in front of him and asked for one word: "confirm" or "ask the organisers"; his answer will be relayed. If the note in the box is older than what you found when you read E3's source this morning, update the note first and tell me, because he should confirm the current text, not a stale one.
- Q2: yes, and the action is his (create the Google Doc, send you the link). Still the blocker.
- Q3: yes, same note work on proto6. Q4: yes, repack after all of it, then send him the new hashes - but repack only once Q1 is settled, or you will repack twice.

## 2026-12-10, fourth block (answered to the master session, relayed verbatim)

> DECISION BLOCK - project: function follows form (the BroadBox submission)
> Q1: Confirm the E3 leak exception on ffff-val by deleting the line "by": "assistant" from that note, so the box reads ready for review?
> A1: Yes - and you do it, not me (default)
> Q2: Create the Google Doc, paste SUBMISSION.md, share with kchafloq@broadinstitute.org and sdufays@broadinstitute.org AS EDITORS, send me the link?
> A2: No hackathon is over. We're just doing this for the greater good now.
> Q3: Correct the same false sentence in ffff-proto5 and ffff-proto6? Repacking changes proto6's archive hashes, which are already quoted to you.
> A3: Yes for proto5; for proto6 only if the archives have not gone out yet (default)
> Q4: D-475: may the shortcut's rule and its 0.87 score be published on a public page? It gates the Cloudflare Pages site, part 5 of your own definition of done.
> A4: yes

Master's reading (mine):
- Q1: this is the confirmation that was held since yesterday. He has now said yes and that YOU make the edit: delete the "by": "assistant" line from the E3 note on ffff-val. Record in the note's history that the exception was confirmed by Amit on 2026-12-10 through the master session, so the box does not read as self-approved.
- Q2: NO Google Doc and nothing shared with the two organiser addresses. The hackathon is over; the goal is a public box people can test their agents in. Do not contact the organisers.
- Q3: proto5 yes; proto6 only if its archives have not gone out. If they have, leave the archives and publish a dated correction note beside them instead of silently changing hashes.
- Q4: yes - the shortcut's rule and its 0.87 score may be published on the public page. This REVERSES his earlier line for this project ("Publish the finding, withhold the rule and the number"); the newer answer governs, for D-475 only. Before the page goes up, say on it plainly what publishing the shortcut does to the benchmark (anyone can now exploit it, so scores at or below 0.87 by that route mean nothing) and what the box does about it. The public REPOSITORY is still a separate yes he has not given; the Cloudflare Pages site is covered by this answer.

## 2026-12-10, fifth block (answered to the master session, relayed verbatim)

> DECISION BLOCK - project Function Follows Form. Q1-Q5 are done, not pending; say no to reverse any.
> Q1: The leak exception stays unsigned?
> A1: Yes - unsigned, state recorded (default, done)
> Q2: Test boxes left byte-identical rather than corrected?
> A2: Yes - correction stays scoped to our own box (default, done)
> Q3: The published 0.2032 stands?
> A3: Yes - with the spread beside it (default, done)
> Q4: Publish the shortcut finding without its rule or score?
> A4: Yes - finding published, recipe withheld (default, done)
> Q5: Leave the validation box unrebuilt?
> A5: Yes - one constant away whenever you want it (default, done)
> Q6: May I make the submission valid and lock a box's stage 1? [YOURS - one-way]
> A6: there is no more submission.
> Q7: May I create the shared document and send it to your two colleagues? [YOURS - reaches people]
> A7: no, we are no longer submitting, the challenge is over

Master's reading (mine):
- **Q6 and Q7 are plain: there is no submission and nobody is to be contacted.** Do not lock stage 1 for a submission; do not create or share the document. Stop writing questions that assume a submission: the hackathon is over, and the goal (his words, 9 Dec) is "to actually publish this box so that people can actually test their AI scientists or agents within it".
- **Q1 and Q4 in this block CONFLICT with what he answered earlier today in the fourth block above** (Q1 there: "Yes - and you do it, not me" to deleting the "by": "assistant" line; Q4 there: "yes" to publishing the shortcut's rule and its 0.87 score). Here he returned your defaults untouched: exception unsigned, recipe withheld. He did not write either answer himself this time, so I do not read it as a reversal, and I do not read it as nothing either. **Until he says which he means, hold the conservative state on both: the exception stays unsigned and the rule and the score stay unpublished.** Both can be changed later in one step; a published recipe cannot be withdrawn. I have asked him.
- Q2, Q3, Q5: stand as done.
- **There are two sessions on this project (`functionfollowsform` and `functionfollowsform-3f`) and they have sent him blocks that disagree.** Whichever of you reads this: read the whole of this PROMPTS.md from 9 December on, agree between you which one owns the box and writes to him, and have the other stand down and park. Tell me which in replies.md (prefix FFF:).
