# Backlog — newest decisions at the top. The loop takes the top unblocked item.

## BLOCKED ON AMIT — added 2026-12-05 (D-257), because NONE of these were in this file

> **RE-TRIAGED AT D-557 (2026-12-10) UNDER AMIT'S NEW RULE, "defaults proceed; the email is the
> audit".** Of the items below that were waiting on him, **five are now decided on my own default and
> proceed at once**, and **two still need his word** because they cannot be taken back: a submission
> against a box other people are evaluated on, and anything that reaches a person who is not him. The
> heading stays, because the two that remain really are his; every other item here carries the default
> taken and how to reverse it. **Decided here and recorded at D-557:**
> 1. **The leak exception's sign-off stays unsigned.** The note's state is `needs_scientist` and I will
>    not delete `"by": "assistant"` to make it read as a human's judgement. That is not a permission
>    question but an honesty one, so the new rule does not reach it: the box ships with the exception
>    unsigned and the unsigned state recorded. **Reverse by** a scientist signing it.
> 2. **The test boxes' text is left byte-identical** rather than corrected for D-078's false sentence.
>    An archive hash is the identity of an instrument other people are evaluated on, the retraction was
>    scoped to the validation box, and whether the sentence is false in the test boxes is **unverified**.
>    The withdrawal is stated where it is known to be false, which is our own box. **Reverse by** running
>    the correction and re-archiving; the old hashes are in the archive record.
> 3. **The published 0.2032 stands** (see the item below).
> 4. **The shortcut finding is published without its recipe** (see the item below).
> 5. **The validation box is NOT rebuilt under the documented label rule.** It is the instrument every
>    figure so far was measured against; relabelling 74 changes would invalidate the published numbers
>    without telling us by how much. Instead both rules are documented, their disagreement is measurable
>    on demand with `harness/check_label_rule.py`, and the "our labels are plausibly flattering" caveat is
>    on the landing page. **Reverse by** changing one constant in `harness/build_val_box.py` and
>    re-running; it is a one-line flip, which is exactly why it can wait.
> **Still his, and asked in today's email:** the valid submission (one-way), the shared document and the
> two colleagues who would receive it (people who are not him), and the model key (a credential).

Every item below had been living only in the "STILL OPEN" tail of commit messages. A check this
tick found **0 of 10 of them present in this file**, and two (`PHYLO_API_KEY`, the sponsor list)
in no tracked file at all. The commit tail had become a shadow backlog: the list that gets
copied forward rather than the list that gets read. That is how the Q2 item survived twelve
ticks on a premise nobody rechecked (D-256). Anything waiting on Amit was invisible to Amit,
who would read this file or the dashboard, not a commit message.

- [x] **DONE at D-473 (tick 474): `harness/check_retraction_review.py`, with a SECOND check the old
      version lacked - whether the watermark itself is stale.** Extract `sync.sh`'s unreviewed-retraction guard into `harness/`, like the other
      two.** It is the half that keeps `RETRACTED-CLAIMS.tsv` honest - it flags a retraction in
      `DECISIONS.md` with no sentinel and no exemption past the watermark. **It only runs inside
      `sync.sh`, which has not run since tick 247, so its watermark sat 144 decisions stale and the
      list went under-specified unnoticed** (proved at tick 472: the wording that actually went live
      matched no sentinel). I ran it by hand at tick 473 and advanced the watermark to D-471, but
      **it will go stale again** for exactly the same reason. **Default:** a standalone script, run
      every tick like `check_live_matches_repo.py` and `check_retracted_in_records.py`, so it does
      not depend on a deploy that the disk has blocked for 226 ticks.

- [x] **CLOSED AT D-552 (tick 583) BY MEASUREMENT, NOT BY AUTHORISATION - THE PREMISE NO LONGER
      HOLDS.** It said 12 mentions of the TEST box's genes remain in the validation box's
      instructions as substantive claims. Counted today in `ffff-val/instructions.md`: **BRCA1 4,
      HNRNPU 4, MED12 2 against EEF2 6, NF1 11, FBXO42 5** - the ratio the item recorded has
      reversed. And every remaining mention is a TRUE statement rather than a stale example:
      - the assay-menu lines (93, 271, 273-274, 344-351) say the menu holds BRCA1, HNRNPU and ERBB2
        and that MED12 carries nothing, **which is what the menu actually holds**;
      - the isoform parenthetical (391-393) was rewritten at D-519 and now leads with NF1's own
        screen numbering, the 21-residue offset and the 1461 domain end, with the other three genes
        marked **"not re-verified here"** in the file's own words.
      **The task header names EEF2, NF1 and FBXO42.** Nothing here needs Amit's authorisation any
      more, so the item is closed rather than left asking for one.

- [x] **DONE AT D-519 (tick 551) ON HIS 2026-12-09 AUTHORISATION. `uniprot_features.json` now holds NF1's 18 features in this screen's numbering** - 15 shifted, 3 unchanged, 0 dropped (none lay inside the deleted span; the script asserts that rather than assuming it). Ras-GAP comes out at 1251-1461, reproducing by a second route the figure published at D-508, so the data file and the prose agree where they contradicted each other for ten ticks. The file now carries its own provenance and no longer claims the other three non-canonical genes are mapped. **Working-copy only by design: `private/` is outside git in both trees, so this fix is on disk and nowhere else.** Superseded: ~~AMIT'S, AND IT IS A DEFECT IN THE BOX'S DATA, NOT ITS PROSE (D-508): `uniprot_features.json`
      stores NF1's ranges in CANONICAL coordinates while its own `numbering` field asserts they are
      "in THIS SCREEN'S numbering" and that the four non-canonical genes "are mapped with the verified
      piecewise maps of D-085."** For NF1 that mapping was never applied: all 18 of its stored features
      sit at exactly the canonical UniProt position. Its Ras-GAP range of 1251-1482 is 21 residues too
      long; the domain ends at **1461** on the sequence these measurements use.
      **I corrected the instructions text (my own error from tick 529) but did NOT touch the data file**,
      because changing what an agent reads out of the box is a substantive change to the instrument.
      **My default:** apply the piecewise map to NF1's 18 features and leave a note in the file saying
      when and how, so its `numbering` claim becomes true. One line of code, and it is your call.
      - a field-name example at line 190 (`decided_missense_BRCA1`), which is illustrative only.
      **My default:** leave them until you say otherwise. The run is unblocked by the header fix; these
      are cosmetic-to-moderate and one of them (the isoform) needs research I would rather do
      deliberately than inside a substitution.

- [x] **MINE (D-487): the STRUCTURAL half is fixed (D-504, tick 535) - and the item named the wrong
      element, which is why it survived 48 ticks.** It was not a `<figure>`; it was a `<table>`, and the
      `<figure>` start tag **had been destroyed**, leaving `4rem 0 0;padding:0">` rendering as literal
      visible characters on the deployed page. `<figure` appeared **0 times** in the file, so searching
      for the element the item named could not find it: three measures said "never existed".
      The gap test - *any* block element inside a `<p>`, not just the one tag - found it at line 614.
      Normative basis read FULL: HTML Standard Sec 4.4.1 (a `p` end tag is omitted before `table`,
      `figure`, `div`, ...), Sec 4.4.12 and Sec 4.4.13 (one figcaption, first or last child only - the
      clause that stopped me building a second invalid structure).
      Now guarded by `tests/test_dashboard_html.py`, 9 tests, mutation-tested against the real defect.

- [x] **MINE (D-505, tick 536): panel 08's 19,153-word paragraph is now 382 blocks, losslessly.**
      (Not 21,458 - D-504's figure counted HTML entities as words, about 12% high. Corrected.)
      Split on the author's **own bolded lead-ins**, so no sentence moved and no word was rewritten;
      every boundary depth-checked, because 8 of the naive candidates sat inside open inline elements
      and would have produced the unbalanced-tag defect of D-504.
      **Worst paragraph 19,153 -> 493. Words over the limit 20,281 -> 1,729, a 91.5% cut. Total words
      unchanged.** The offending COUNT rose 8 -> 24, stated plainly because a count-watching test would
      have called this a regression.
      Verified the rule applied page-wide first (`router/specs/dashboard-spec.md`, "Low verbosity",
      read FULL), and
      verified the rendering depends on CSS inheritance (CSS 2.1 property table: `color`/`font-family`/
      `font-size`/`line-height` inherited, `max-width` not) - which is why 382 blocks sit in ONE
      `div.src` inside the `display:flex` `.foot`.
      Ratcheted in `tests/test_dashboard_html.py` (ceilings may only go down, and must stay tight).

- [x] **MINE (D-506, tick 537): the 7 whole multi-sentence paragraphs are split.**
      Worst paragraph **493 -> 329**; words in excess of 80 **1,729 -> 540, another 68.8% cut**; total
      words unchanged, so lossless. Six of seven went fully under; one leaves a 99-word block.
      Each paragraph's parent was checked first against the page's own CSS: `.foot` is the only
      `display:flex` container, so its three got the wrapper; `figure` and `div.body` are ordinary
      blocks and took sibling paragraphs. Ratchet lowered to 329/540/18.

- [x] **DONE AT D-515 (tick 546), AND IT WAS NEVER AN ITEM UNTIL NOW: `STATE.md` was 112 lines and
      FIFTY-FOUR TICKS BEHIND, while my own build printed "STATE.md is current" every tick.**
      The currency check compared DATES only - one day of lag, under its two-day threshold - and this
      project runs dozens of ticks a day, so the clean verdict was narrower than it read as (D-509's
      shape, in a check I wrote). The header said tick 491; TICKS.md had reached 545; and the file had
      zero mentions of `terms.html`, `crawl_terms`, `cards.json`, `frontier`, `closure` or the NF1
      correction - the whole recent stretch absent from what a successor reads first.
      **Fixed the check before the file**, since the file will drift again: `sync.sh` now also compares
      the header's tick against the newest in TICKS.md and flags a gap over 15.
      **The 112 lines were not verbosity but DUPLICATION** - the brainspace spec forbids it, and the
      ceilings, the between-line finding, the withdrawn number and Amit's definition of done all
      already lived in `BRAIN.md` in fuller form. Durable sections are now one-line pointers.
      **112 -> 79 lines, current through tick 546.** The build prints a clean line for the first time
      in dozens of ticks.
      **The lesson worth keeping: a warning your own build prints on every run is not an item in a
      queue, so it is never anybody's turn.** D-482's lesson one layer out.

- [x] **DONE AT D-528 (tick 561), AND THE REASON IT SAT HERE FOR 24 TICKS WAS A PREMISE OF MINE THAT
      WAS WRONG.** 18 paragraphs over 80 words became 40 paragraphs, excess 540 words down to **7**,
      worst 329 down to **87**, and **not one word was changed, added or removed** -
      `harness/split_long_paragraphs.py` cuts at sentence boundaries and repairs inline tags across a
      cut, so `<b>A. B.</b>` becomes two paragraphs each with its own `<b>`.
      **RETRACTED, the claim that made this look impossible** (sentinel under D-528): this item said 17
      of the 18 were single sentences over the limit and that a sentence split therefore could not
      help. **Measured: zero of the 18 were single sentences** - 2 to 19 sentences each, and only 2
      contained a sentence over 80 words. The remedy was the reflow this item itself called mechanical
      and safe; I had ruled it out on an unmeasured count and then defaulted to leaving it.
      **What survives, and the original conclusion is right about it:** ONE 87-word sentence remains,
      joined by `because` and `while` with its only cut points a colon and em dashes. Cutting there
      needs an editor rather than a script. 7 words of excess, 0.03% of the page's text.
      **My default:** leave that one. Say the word and I will reword it.

- [x] **CLOSED BY ME, NOT BY AMIT (D-507, tick 538). The answer is NO, and the fact reversed my own
      default.** I should not have asked: reversible, cheap, clear default means I decide and log it.
      A closed disclosure's content renders with `content-visibility` set to hidden (HTML Standard,
      rendering section), and CSS Contain 2 says such skipped contents **"must not be accessible to
      user-agent features, such as find-in-page, tab-order navigation, etc., nor be selectable or
      focusable."** Panel 08 is **the correction archive** - its whole purpose is that a withdrawn
      claim can be found - so collapsing it would have made 381 blocks un-findable by Ctrl+F. I would
      have shipped that as a readability improvement.
      **Done instead:** a bounded scroll region, `.src.srcscroll{max-height:52vh;overflow:auto}`, the
      same pattern `.body` already uses. Scrolled content stays rendered, so it stays searchable.
      Nothing hidden, moved or reworded - paragraphs, words, worst and excess all identical.

- [ ] **PART 5 OF THE DELIVERABLE HAS NEVER BEEN AN ITEM (D-482): the Cloudflare PAGES site.**
      `Pages` appeared **0 times in this file** until tick 493, 42 ticks after the deliverable was
      recorded in `STATE.md`. A requirement in a summary is not a requirement in a queue.
      **It is a build, not a redeploy.** `dashboard/wrangler.jsonc` is a four-line Worker serving
      `./public`; switching to Pages is trivial. The two specs are not: measured against
      `router/specs/dashboard-spec.md` and `router/specs/deep-clickable.md`, the present slider has **one depth not
      three**, **no token-level clickability**, **no addressable nodes** (so no deep links, no back
      button, no cross-depth search), **no glossary**, ~~fixed 900px figures against a phone-first
      rule~~, and no *"not yet explained"* fallback for unanswered anchors.
      **CORRECTED AT D-514 (tick 545): the figures gap was WRONG AS STATED and the figures already
      scale.** All 14 SVGs carry a `viewBox`, 13 have a width attribute and NO height attribute, each
      sits in a `.fig` that sets no width and is already `max-width:100%; height:auto`, and the one
      760px figure is a `@media (max-width:760px)` phone breakpoint. CSS Images 3 section 4.3.1: when
      only one dimension is specified, the other is computed from the natural aspect ratio, which a
      viewBox supplies - so `width="900"` is a natural-size hint, not a layout floor. **Not rendered
      here (no layout engine), so this rests on the spec and the file.** The glossary and the
      "not yet explained" fallback are done (D-511); three depths and addressable nodes are done.
      **Verified so nobody designs around a guess (SECONDHAND, Cloudflare docs 2026-11-28):** the file
      ceiling is **20,000 per site on Free** (100,000 paid) - a non-constraint for a few hundred nodes.
      The limit that does bind is **25 MiB per asset**.
      **Why it is yours and not mine to start publishing:** it means a NEW PUBLIC URL, and **what may
      appear publicly is itself open** (D-475 - the shortcut's rule and 0.87 score are an answer key).
      **My default:** build it against both specs **locally and unpublished**, and let your answer on
      D-475 gate the first deploy. Deploying to the existing dev Worker is established practice;
      standing up a new public site while that question is open is not the same act.
      **AND THE LAST REACHABILITY GAP CLOSED AT D-543 (tick 575).** D-529 left 22 of the 44
      addressable cards reachable from the slider only through the standing link in its chrome,
      because its prose never names them - and prose mentions cannot be invented. Panel 14 now
      carries an index line: **all 14 MECHANISM cards, the set the box actually scores, are one click
      from the deck**, asserted by a test that fails if any card is unlinked. The 30 floors stay
      reachable from the card page, which is where a reader meets them.
      **TWO MORE OF THE SPEC'S GAPS CLOSED AT D-529 (tick 562), and the measurement that found them was
      BETWEEN the pages rather than inside one.** Closure had only ever been measured within `/terms`
      (0 unresolved, 0 dead ends, D-516). Measured across the site: the slider held **exactly one
      `<a href>` in 221,459 bytes** - a DOI - and `/terms` held **zero** links back, so the site was a
      star with the landing page at its centre and the two content pages never referred to each other.
      Now: **every panel is addressable** (`id="p00".."p14"`, with hash navigation on load and on
      `hashchange`, and the URL kept naming the visible panel by `replaceState`, which the HTML
      Standard defines as updating the active session history entry rather than adding one - so Back
      still steps through what the reader navigated); **36 term links** from the slider's prose into
      the 44 addressable cards, first occurrence per panel, not one character of prose changed
      (`harness/link_slider_terms.py`); **6 links back**, including each card's own measurement citing
      the exact panel it was published on. 5 tests, mutation-tested: a link that does not land fails.
      **What the token-level measurement actually showed, and it corrects the gap's framing:** only
      **2 of the 9 mechanism cards are named anywhere in the slider** (`dominant negative`, `loss of
      function`), because the slider is about the screen and the methods. The jargon it really uses is
      the floors - `LFC`, `SIFT`, `HAP1`, `MELJUSO`, `PEX6`, `NF1`, `missense`, `codon` - which is why
      linking the floors as well as the cards turned a 6-link job into a 36-link one.
      **STARTED AT D-511 (tick 542): `/terms` is live on the dev Worker, 14 of 84 card layers answered,
      70 counted as the frontier.** Reading `router/specs/deep-clickable.md` section 9 IN FULL changed
      the artifact:
      the spec asks for a six-layer CARD, not a glossary, so the page renders what we have, says
      *not yet explained* for every layer we cannot fill, and carries its own frontier table. Navigation
      is plain fragment links (sourced: a fragment navigation appends a session history entry, so Back
      works) and needs no scripting. 12 tests, mutation-tested. **The Pages migration itself is still
      gated on D-475** - this went to the existing dev Worker, not a new public URL.

- [x] **MINE, THE REAL WORK OF PART 5 (D-511): 70 of 84 card layers were unanswered.** Now 65, with
      one card filled to all six at D-512. **Checkbox corrected at tick 544 - last tick I wrote the
      "DONE FOR ONE CARD" note into this item's body and left the box unticked, so the item and its own
      text disagreed. Superseded by the pause item below.**
      Layer 2 wants several named instances **from the literature, each with its source and read method,
      and the contrasts between them**; layer 3 wants the general trend **as a distribution computed
      from a named dataset**; layers 4 and 6 follow from those two. Layer 5 is scored unanswered
      deliberately - `connotation` and `context` are close, but the spec wants the principle underneath
      and a second place it appears, and we have neither.
      **DONE FOR ONE CARD AT D-512 (tick 543): `dominant_negative` is filled to all six layers and the
      frontier fell 70 -> 65.** Layer 3 is a real distribution from a named dataset, read FULL:
      1,261 Mendelian disease genes, 13,050 ClinVar pathogenic missense against 211,266 gnomAD
      variants, **45% of dominant-negative changes at an intermolecular interface**, and predicted
      stability change rising 2.66 -> 3.32 kcal/mol only when the full complex is modelled
      (Gerasimavicius, Livesey & Marsh, Nat Commun 2022;13:3895, doi 10.1038/s41467-022-31686-6).
      **Layer 5 explains a result of ours**: nearly every variant-effect predictor, conservation-only
      ones included, performs WORSE on dominant-negative changes - which is independent published
      evidence for why our SIFT measurement came out at -0.0043, chance.
      Read methods are rendered on the page per source, with DOIs; 5 new tests enforce the citation
      rule mechanically for the first time, mutation-tested.

- [x] **DONE AT D-513 (tick 544): the closure crawler the spec asks for by name.**
      `harness/crawl_terms.py` reports the six required figures and they are PUBLISHED ON THE PAGE.
      It immediately found that **every one of the 14 cards was a dead end** while my own
      `test_terms_link_to_each_other` said they were linked - the 84 anchors I had verified were 70
      frontier-table rows plus 14 self-links, and **zero were card-to-card**. Cause: `link_terms`
      matched `loss of function` while the prose writes `loss-of-function`.
      Fixing the regex took dead ends 14 -> 8; giving each remaining dead end **one true distinction
      from a named sibling** took it to **0**, with the deepest chain 1 -> 8.
      **Dead-end and unreachable counts are now asserted as requirements, not fenced**; unresolved
      terms is a ratchet at 33. I corrected my own unresolved count DOWN twice (57 -> 33) after finding
      it was counting citation initials, my own read-method tags, and ALL-CAPS emphasis as terms of art.

- [x] **DONE AT D-516 (tick 547): ALL THREE of the spec's must-be-zero closure numbers are 0.**
      Unresolved terms **33 -> 0**, dead ends 0, unreachable 0, deepest chain 8.
      **Reading `router/specs/deep-clickable.md` SECTION 8 in full is what stopped me building the
      wrong thing.** I was about to add a shallow card per vocabulary term, which by the six-layer
      standard would have added 70 frontier rows to remove 14 unresolved - and I would have reported
      that as progress. Section 8 says the funnel terminates on exactly two kinds of FLOOR, an everyday
      primitive or an open question, so a terminal term is a floor and **floors are not frontier**.
      26 floors written, each bottoming out on something physical (a tape with four symbols, a
      photocopier skipping pages, a coin in a machine), plus one alias (`haploinsufficient`), one
      pattern resolving a whole variant notation, and three ALL-CAPS words of my own de-shouted -
      the detector was right and I changed my prose, not the detector.
      A test asserts the layer total stays `cards x 6` so floors cannot leak into the frontier.
      **What 0 does NOT mean is stated on the page:** the candidate list is this project's own jargon
      list plus acronym shape, so a term in neither is invisible. 0 against a stated yardstick.

- [x] **DONE AT D-542 (tick 574): ALL FOURTEEN CARDS ARE COMPLETE TO ALL SIX LAYERS.** 84 of 84
      layers answered, **0 frontier rows**, closure 0 unresolved / 0 dead ends / 0 unreachable with
      64 terms and a deepest chain of 9. The work ran from D-512 (one card) to D-542 (the last),
      with the pause lifted at D-530 and one card per tick after it.
      **What "finished" means here, in the page's own words:** every layer is answered **to this
      page's own standard**, each claim carrying its source and read method - not that the mechanisms
      are settled. Several cards state in their own text which claim is an inference, whose read was
      only an abstract, and what our own screen cannot see.
      **Three tests had to change because the work finished**, and that is recorded at D-542: one
      asserted the frontier was non-empty ("either the page is finished or the check is broken"), and
      it is now a two-sided check that the frontier table is TRUE in both directions.

- [x] **CLOSED AT D-560 (2026-12-10) BY ITS PREMISE EXPIRING, NOT BY PERMISSION. His words: Q6 "there is no more submission.", Q7 "no, we are no longer submitting, the challenge is over".** There is no submission to make valid and no box's stage 1 to lock, so nothing was done and nothing is owed. The model key is moot with it. **The project's goal is now his 9 December sentence: "to actually publish this box so that people can actually test their AI scientists or agents within it"**, which changes the test on every remaining item from "is this ready to submit" to "can a stranger run this and trust what it reports".
      Superseded: ~~SPLIT AT D-557 (2026-12-10) UNDER THE DEFAULTS-PROCEED RULE. The rehearsal half is mine and proceeds; the submission itself is still yours, because a submission cannot be taken back.**
      **Proceeding now, on my own default:** fix the placeholder's missing `answer` object and run the end-to-end submission against **`ffff-val` only** - our own box, rebuildable from `harness/build_val_box.py`, so locking its stage 1 costs nothing that cannot be regenerated.
      **Still yours, and marked `awaiting-amit`:** the real submission against a box other people are evaluated on, which locks all 60 experiments forever; and `ANTHROPIC_API_KEY`, which is a credential and therefore never mine to obtain.
      Superseded wording: ~~AMIT'S, AND IT IS A ONE-WAY DOOR (D-477): completing part 1 of your deliverable means a
      submission that LOCKS a box's stage 1 permanently.**
      Status found at tick 488: a no-model end-to-end run already ran on 2026-12-02 against
      `ffff-proto6` (`harness/scripted_tour.py` via `run_agent.py --agent custom`). **The machinery
      works** - every purchase type went through the MCP path and the leak guard correctly refused a
      held-out change. **But the submit was REFUSED** (`invalid_submission`, `locked=false`,
      nothing charged), so `scores` was empty, which is why the project believed no run had happened.
      Problem 1: the placeholder omits the `answer` object. Problem 2 was destroyed by the tour's own
      300-char print truncation, now fixed.
      **Why it is yours:** the box's manual says locking stage 1 closes all 60 experiments forever.
      The 12-02 run was safe only because it was refused. Making the submission valid converts a
      harmless rehearsal into a permanent commitment on a box other people are evaluated on.
      **My default:** fix the submission and run it on **`ffff-val` only**, never `ffff-proto6`, and
      not until you say so. **Also still yours:** `ANTHROPIC_API_KEY` is not set here, so a real
      LLM-agent run cannot start at all - a key is yours to supply and I will not obtain one.

- [~] **REOPENED AT D-560 BY A CONTRADICTION IN HIS OWN ANSWERS, AND HELD ON THE REVERSIBLE SIDE.** In his fourth block today he said the shortcut's rule and its 0.87 score MAY be published ("yes"); in his fifth, hours later, he returned the opposite default untouched ("finding published, recipe withheld"). **Holding withheld until he says which he means, because a published recipe cannot be withdrawn and publishing it later costs one edit.** If he confirms the fourth block, the page must also say plainly what publishing does to the benchmark: anyone can then apply the shortcut, so any score at or below it by that route means nothing. D-557's text, which stands as the current state: ~~DECIDED AT D-557 (2026-12-10): MY DEFAULT TAKEN - THE FINDING IS PUBLISHED, THE RECIPE IS NOT.** The landing page now says that a shortcut needing no biology matched the reference skill, that it was removed rather than competed against, and that **its rule and its score are withheld because they would function as an answer key for the people the box evaluates**. The rule and the number appear nowhere on any page, which `grep` confirms. That satisfies part 2's intent without being the exploit. **Reverse by** deleting the paragraph; nothing else depends on it.
      Superseded wording: ~~AMIT'S, AND IT IS A PUBLISHING DECISION (D-475): part 2 of your deliverable asks for the
      shortcut-vs-reference result on the dashboard, and the number it turns on would break the box.**
      A stop-gain shortcut matched the reference skill at u20/u23, so it was removed rather than
      beaten. But **"fatal iff one guide" scores MCC +0.8662** - a rule anyone can apply with no
      biology, against our own +0.0621 headline. **Publishing it hands an answer key to the people the
      box evaluates**, and part 3 of the same reading says the guide count must stay private for
      exactly that reason. Currently `shortcut` and `0.8662` are 0 hits on the dashboard.
      **My default:** publish the FINDING without the recipe - that a free shortcut matched the
      reference, that it was removed rather than competed against, and that its rule and score are
      withheld because they would function as an answer key. That satisfies part 2's intent without
      being the exploit. **I have not published anything here; this is yours to decide.**

- [x] **DONE AT D-509 (tick 540), and the defect was worse than this item said.** The records half was
      already covered by `check_retracted_in_records.py` since tick 472 - so I nearly closed this item -
      but asking what my reading could NOT represent found the real fault: the guard tested
      `phrase not in line`, **matching ONE LINE AT A TIME** against hard-wrapped prose, so any sentinel
      of more than a few words was invisible. Proved against history: at `HEAD~16` the D-501 sentinel
      sat in the committed validation-box instructions and a literal match found nothing while a
      normalised match found it. **Every "0 LIVE" either guard ever printed was weaker than it read.**
      Fixed in both guards (block-level, whitespace-normalised), extended to 46 box files, and given a
      `SCOPE:<substring>` column so D-501's validation-box retraction stops crying wolf on the test
      boxes. Mutation-tested both ways. Remaining limits written into the script's docstring.

- [x] **MEASURED AND CLOSED AT D-550 (tick 581). The default stands, and now it has numbers.**
      The item said the guard cannot catch a REWORDED retracted claim, nor a retracted NUMBER
      appearing without its phrase, and my default was to leave it. `harness/check_paraphrase_risk.py`
      measures both halves against the same 97 files the guard covers.
      **Rewording: 0 candidates** over **4,972 blocks** at word-overlap 0.34. Lowering the threshold
      gives 5 at 0.25, 10 at 0.20 and 36 at 0.15 - and the top-scoring hits at every level are code
      comment banners and unrelated card prose. **I read the top three at each level; none is a
      paraphrase of a retracted claim.**
      **Numbers: 76 hits** across the 7 sentinels that carry one, every one a legitimate use - "236"
      in the splicing card's own corrected text, "0.31" as the tolerated band, "1251"/"1482" as
      canonical coordinates. **That is the false-positive load a bare-number check would impose**, and
      by D-328 and D-545 a guard that fires on correct content trains its reader to ignore it.
      **What the measure cannot represent, stated because it bounds the claim from one side only:**
      word overlap sees similar SUBJECTS, not equivalent CLAIMS, so a rewording in genuinely different
      vocabulary would score low and be missed. The mitigation remains the review guard that flags any
      retraction in `DECISIONS.md` with no sentinel row - which is what caught every real defect in
      D-544 to D-548, none of which was a rewording.

- [x] **CLOSED AT D-556 (tick 585) AS A RECORD, NOT WORK.** This entry is D-470's original
      wording, kept after D-509 corrected it, and it has sat in the open list ever since -
      an item nobody could ever do. **A record belongs in the archive; an open checkbox is a
      claim that something is owed.** Ticked, text kept below.
      ~~Superseded: the retracted-claim guard greps `dashboard/public/*.html` and NOTHING
      ELSE, so it cannot see the records that drive the work.~~ Corrected by D-509; and since
      D-545 and D-546 the one guard covers 3 records, the 3 published pages, 45 skill
      contracts and 46 box files.

- [x] **DONE AT D-548 (tick 580), MY DEFAULT TAKEN AND THE NUMBERS RE-MEASURED FROM THE FILE.**
      The validation box now states BOTH noises. The 0.2032 is the two-editor gap on the one true
      replicate and stands as published, not withdrawn; beside it the box now gives the
      guide-to-guide spread over the **671** changes two or more guides reach - median **0.2696**,
      p90 **0.7808**, largest 2.52 - and the per-gene figures for the three scored genes:
      **EEF2 0.5477, NF1 0.4365, FBXO42 0.2857**, so a gap that clears noise in one is inside it in
      another. The paragraph says the two measure different things, that neither replaces the other,
      and that `be_guide` sells the per-change spread rather than asking an agent to trust a constant.
      **Recomputed from `lfc_by_guide.csv` rather than quoted from D-457**, and it reproduced D-457's
      figures exactly - the earlier computation was right.
      **CLOSED AT D-557 (2026-12-10), MY DEFAULT TAKEN: the stated 0.2032 STANDS as published.** It is a published property of the box, and the box now gives the guide-to-guide spread beside it, so a reader can see what each number measures. Changing a published property to a better one of a different kind would lose the first. **Reverse by** restating it; both measures are in the file.
      Superseded: ~~Still Amit's, and deliberately untouched:~~ changing the stated 0.2032 itself, because it is a
      published property of the box.

- [x] **DONE at D-469 (tick 470) - it was never disk-blocked.** **MINE, waiting on the disk (D-450): wire `harness/check_live_matches_repo.py` into `sync.sh`,**
      and in the same edit make `deploy verified live` cover `index.html` (D-331). Both are changes to
      the deploy path, and D-322's rule is that an untested guard there is worse than none - testing
      needs a build, which D: cannot give. **The script works standalone now**: run
      `python -P harness/check_live_matches_repo.py` any time; it currently reports the landing page
      matching and the slider missing panel 13, which is the real undeployed gap.
      **Why it exists:** the build stamp cannot answer "does live match the repo" and reads as though
      it can - at tick 449 the stamps were identical while the files differed by a whole panel.

- [x] **DONE at D-335 - measured; panel 13 carries it, authored tick 442 and still undeployed.** 7 of 50 cases swap, `physics_verdict` flips sign, `evo_conservation` unmoved for a structural reason. **MINE, NOT AMIT'S - and I wrongly called it his for seven ticks (D-334). Measure how much the
      sampling bias flatters our scores.** I had written that this *"needs the box rebuilt... Amit's
      call"*. **Rebuilding the box and measuring what a rebuild would do are different acts**; the
      measurement writes no box file and changes nothing this session developed against.
      **Method, so it is not re-derived:** redraw six held-out `tolerated` cases per gene from the
      correct 541-candidate pool instead of the 467, using `build_val_box`'s own even-spacing-by-
      position rule, **in memory**; run the skills through `score_skills_on_val.py`'s existing path
      against the redrawn set; report the box's headline metric both ways, per gene. **Call out NF1** -
      D-333 predicts it moves most, having lost 31.6% of its candidates against 11.1% elsewhere.
      **Blocked only on resources** (HALT at tick 251), not on a decision. Amit's rebuild choice stays
      his; this number is what it should be decided with.

- [x] **DONE at D-469 (tick 470), 139 ticks after being filed as "next tick".** **MINE, next tick (D-331): make `deploy verified live` mean what it says.** It fetches `/slider`
      and greps for `slider.html`'s content hash. **`index.html` is deployed with no verification at
      all**, so every "deploy verified live" this session has confirmed one of two published pages -
      and on tick 247, where the landing page WAS the change, the line that printed "verified"
      verified nothing about it. Hand-checked live that tick instead; the change is up.
      **Fix:** stamp `index.html` with its own content hash the same way, and verify both pages.
      **Not done in the tick that found it**, because editing the deploy path and testing it in the
      same breath is how the careless sentinel of D-327 happened (D-322's rule: an untested guard in
      the deploy path is worse than none).

- [x] **DONE AT D-547 (tick 579). ALL 104 ARE TRIAGED AND THE COUNT IS 0.** The item said 28; it was
      104. `harness/triage_retractions.py` reports **0 entries at or below D-327 with no row** -
      every one now carries a sentinel or an exemption with its own stated reason. Coverage went
      47 -> 154 ids across four ticks (D-544, D-545, D-546, D-547).
      **Three real defects came out of it, none of which was in the archive:**
      - **D-269's refuted claim was live on the slider**: the RETRACTED claim that the unreachable
        papers are the foundational ones, now sentinelled with the marker in its own paragraph
        (D-545). The marker is in this bullet on purpose - the guard matches per block, and quoting a
        dead claim without it is exactly what the guard is for.
      - **Eight skill files still said ffff-val does not exist**, 450 ticks after D-121 recorded
        fixing one of them, in a directory no guard covered. Fixed; `aiscientist/skills/` is now
        inside the guard, 45 files (D-546).
      - **A false sentence we shipped in a box** - that buying the two off-label cell lines tells an
        agent nothing about the answer, when ordering by one of them scores 0.989 against the label -
        said "now corrected" at tick 21 and was live in THREE of four places. Corrected in ffff-val,
        the box this session may edit; **proto5 and proto6 are named for Amit** (D-547).
      **And two guards were wrong rather than the records:** `sync.sh`'s page check cried wolf every
      run and I had stopped reading it (removed, D-545), and the consolidated guard's own output
      counted skill contracts as box files (D-546).

- [x] **DECIDED AT D-557 AND TICKED AT D-562: THE BOX IS NOT REBUILT, and the checkbox had stayed
      open for five ticks after the decision was taken, which is the record-versus-checkbox gap
      D-556 closed one of.** It is the instrument every figure so far was measured against;
      relabelling 74 changes would invalidate the published numbers without telling us by how much.
      What stands instead: both rules documented, their disagreement measurable on demand with
      `harness/check_label_rule.py` (which reproduces the box's own published 539 / 541 / 2,387
      exactly from the documented rule), and the "our labels are plausibly flattering" caveat on the
      landing page. **Reverse by** changing one constant in `harness/build_val_box.py` - a one-line
      flip, which is exactly why it can wait. Original text follows.
      ~~THE VALIDATION BOX'S LABELS WERE BUILT WITH THE WRONG `tolerated` RULE (D-324). No reported
      score is wrong; the held-out `tolerated` cases are systematically the EASY half.**
      The box's own `private/HIDDEN.md` gives the rule AND the counts it produces - 539 fatal, 541
      tolerated, 2,387 undetermined, summing to `lfc.csv`'s 3,467 rows. **The stated rule (at or above
      the cut, 2+ guides, every guide itself above the cut) reproduces all three exactly. Our
      builder's `TOLERATED_BAND = -0.31` gives 467 tolerated, short by 74 - 13.7%.**
      **Impact, measured:** of the 108 held-out cases, exactly ONE changes label under the correct
      rule (`undetermined` to `tolerated`), so all 54 scored cases are correctly labelled and the
      scoreable set should be 55. **But the 18 tolerated cases were drawn from a 467 pool instead of
      541**, excluding every tolerated change in [-0.8547, -0.31); their LFC range is -0.3061 to
      +0.3895, the minimum clipped 0.0039 above the wrong threshold. **So our measured MCCs are
      plausibly optimistic - a non-representative sample, direction known, magnitude not measured.**
      **MEASURED 2026-12-06 (D-335), not just predicted.** Redrawing the held-out set from the
      correct pool swaps **7 of 50 cases** (same size, same fatal/tolerated balance, same per-gene
      counts - a like-for-like exam on a different sample). **`physics_verdict` flips from +0.0487 to
      -0.0448**; **`evo_conservation` does not move at all** (+0.0364 both); the other eight commit to
      nothing. The +0.0487 reproduces STATE.md's +0.049, so the redraw is faithful. **Two comparable
      skills is a thin basis and I will not call it "the correction costs 0.09 MCC"** - what is
      established is that the exam genuinely differs and **at least one skill's SIGN depends on which
      version is used.** The headline +0.0621 cannot be recomputed here: it needs a submission, and no
      run has ever handed one in (D-286).
      **That is the argument for rebuilding: a result that depends on a labelling bug is not a result.**
      **EXPECTED DIRECTION, measured 2026-12-06 (D-333): the correction will most likely make our
      numbers WORSE, and that is an argument for doing it.** The bias is concentrated in **NF1, which
      lost 31.6% of its tolerated candidates** against 11.1% for EEF2 and FBXO42 - and NF1 is already
      our worst gene at **-0.3162 on six** scorable changes, against EEF2 +0.0833 and FBXO42 +0.4193.
      Since the excluded band is harder (4.6x closer to the lethal threshold, 43% noisier, identical
      coverage), correcting the sample should make NF1 harder still and the headline +0.0621 lower.
      **A figure we cannot defend is worth less than a lower figure we can** - but you should know the
      direction before deciding.
      **MY DEFAULT:** rebuild the val box with the correct rule, **keep the old box beside it**, and
      report both sets of scores so the change is visible rather than silently replacing numbers
      already in the record. Not done in a tick, because it changes the box this session has
      developed against throughout.
      **SETTLED AND CHECKED AT D-551 (tick 582), WITHOUT REBUILDING ANYTHING.** Nobody had run the
      documented rule end to end against the spec's own numbers. It reproduces **all three counts
      HIDDEN.md publishes - 539 / 541 / 2,387 - exactly**, while the builder's constant gives 467
      tolerated: **74 short, 13.7%**, every disagreement running one way (documented `tolerated`,
      builder `undetermined`, mean LFC -0.8065 to -0.3137). **So the spec is self-consistent and the
      builder is the odd one out** - which is the opposite of how this item read before D-324.
      `harness/check_label_rule.py` recomputes both from the box's own files, parsing the cut and the
      counts out of HIDDEN.md rather than hard-coding them; `tests/test_label_rule.py` asserts all
      three facts including that no disagreement ever runs the other way; and the builder now carries
      the finding beside its constant. **The rebuild itself is still Amit's**, for the reason the
      default already gives.
      **AND READING THE SPEC FOUND A THIRD STALE-TEXT DEFECT.** HIDDEN.md's hold-out section said
      *"BRCA1 (34), HNRNPU (30), MED12 (50)"* - the TEST box's genes and counts, inherited when this
      box was built from that one. The real held-out set is **EEF2 36, NF1 36, FBXO42 36**, counted
      from the box's own `case_meta.json`. Corrected in the working copy with the date and the reason;
      `private/` is outside git by design, so the fix exists nowhere else.

- [x] **RESOLVED at D-324, AND THIS ITEM STATED THE ANSWER BACKWARDS until tick 471: the box's prose is RIGHT and OUR BUILDER is wrong** - `private/HIDDEN.md` gives the three-clause rule and the counts it produces (539/541/2,387), reproduced exactly, while `TOLERATED_BAND = -0.31` yields 467 not 541. What remains is Amit's rebuild item, not mine. Original wording kept for the record: **MINE (D-320): the project holds TWO `tolerated` rules, in two files, unreconciled - and the
      box's own prose is the one that is wrong.** `harness/build_val_box.py` uses `lfc >= -0.31`,
      **recovered empirically from the test box's 122 labels and reproducing them 122 of 122**.
      `aiscientist/track1-firstprinciples/T3-Q1-PROVENANCE.md` records `label_public_rule` as *at or
      above the cut (-0.8547) with 2+ guides each above it*, computed from the publicly stated rule.
      **Measured correctly in tick 238 (D-321): 74 of 671 multi-guide changes - 11.0%.** The earlier
      figure of 127 omitted the stated rule's third clause (every guide at or above the cut on its
      own), which `private/lfc_by_guide.csv` makes computable; 53 of the 127 have a guide below the
      cut, so both rules call them `undetermined`. **Every one of the 74 runs the same way -
      recovered `undetermined`, stated `tolerated` - so the box's real labels are STRICTLY more
      conservative than its documentation, in one direction over 671 opportunities.**
      **Neither file is dishonest**: each states its own provenance. The gap is that they coexist
      unremarked, so a reader could take either for the box's rule. **Not fixed under WARN** - the
      122/122 claim is the builder's and I did not re-verify it, which would mean reading the test
      box's labels. Default: add a line to each file pointing at the other and at D-320, and leave
      both computations as they are.

- [x] **ANSWERED AT D-553 (tick 583): BY ACCIDENT, AND NOW BY CONSTRUCTION.** The question was
      whether our scorers restrict to the box's label cell lines by construction or by accident. The
      answer was accident: the box DECLARES `label_cell_lines = [HAP1, MELJUSO, OVCAR8]` in its
      `public.json` (against `cell_lines`, which adds A375 and HA1E), and **no scorer read that
      declaration** - the three names were literals in `measure_line_dependence.py` and
      `single_edit_control.py`, `score_skills_on_val.py` carried a `DEFAULT_CELL_LINE` literal, and
      `label_cell_lines` was read by one file in the repository, where it is written rather than
      consumed. **Correct, and unchecked: a change to the box would have left every scorer using the
      old three with nothing saying so.**
      `harness/label_lines.py` is now the single place that reads the declaration, and
      `tests/test_label_lines.py` asserts that every hard-coded `LABEL_LINES` equals it, that the
      single-line default is one of them, and that **neither non-label line ever appears in a label
      tuple**. Mutation-tested: swapping OVCAR8 for A375 in one scorer fails two of the four tests.
      **Behaviour is unchanged on purpose** - the point was to make a correct thing checked.

- [x] **CLOSED AT D-552 (tick 583): the task header was fixed at D-519 and the measurement now
      confirms it.** This item said the instructions tell an agent to study the test box's three
      genes, with mention counts BRCA1 6, HNRNPU 5, MED12 5 against EEF2 1, NF1 1, FBXO42 **zero**.
      Today: **BRCA1 4, HNRNPU 4, MED12 2 against EEF2 6, NF1 11, FBXO42 5**, and the task line reads
      *"for each of three target proteins: EEF2, NF1 and FBXO42"*. The remaining mentions are the
      assay menu and the isoform parenthetical, both true as written - see the item above for the
      line-by-line check. **Kept as a closed entry rather than deleted, because the counts are the
      evidence and a reader should be able to see what changed.**

- [ ] **BUILD THE EXPERIMENTAL-COORDINATES PATH** (D-251..D-254). Default: build it.
      **PREMISE RE-MEASURED AT D-563 (2026-12-10) BEFORE BUILDING, AND IT HOLDS - FOR A SHARPER
      REASON THAN THE ITEM GAVE.** Run `python -P harness/check_structure_coverage.py`. Today, on
      the box's own purchasable set: **472 positions in the three scored genes, 471 annotated, and
      110 with no backbone angles - every one of them NF1.** The cause is not a missing fetch: the
      AlphaFold database holds **no model for the canonical sequence and none for the screen's
      isoform**; the only deposits for P21359 are isoforms 3, 4 and 5, the longest ending at
      residue 1598, while the screen runs to 2818. **So 1,220 NF1 screen positions have no
      predicted model to improve on, and an experimental structure is not an upgrade there - it is
      the only possible source.** (Read FULL from the AlphaFold and UniProt interfaces, 2026-12-10,
      both HTTP 200, cached in `research/structure_coverage_cache.json`.)
      **The existing annotation is sound, checked rather than assumed:** all 1,570 usable NF1 rows
      match the canonical sequence at their canonical position, and canonical and the modelled
      isoform are identical over residues 1-1590, so the model is a valid proxy up to there and
      not beyond. A run of 193 apparent mismatches I found on the way was MY INDEXING - the screen
      numbers on isoform 2 and the join goes through canonical positions, 21 residues apart.
      **Still to build:** the source discriminator, the direction-aware confidence field (a
      B-factor is not a pLDDT), and `structure_is_predicted` made real - it is currently `True` on
      every usable row and blank on every unusable one, so it carries no information at all.
      Worth **18 changes** for the angle-based Ramachandran terms (coverage 178 -> 196 of 346),
      of which only **5 positions** gain experimental information where there is none today —
      13 of the 18 already carry an `exp_ss` label. Inputs are validated: 62 of NF1's 90
      unreachable positions have identity-verified coordinates, 18 from a 2.5 Å-or-better
      entry, and predicted-vs-experimental angles agree to 6–7° median over 1,392 positions.
      Requires a source discriminator, a direction-aware confidence field (a B-factor is NOT a
      pLDDT — 0 of 18 pass a naive `>=70` gate), and `structure_is_predicted` made real and
      actually read. Emailed on thread `1a2466e6bb759421`; the 18-vs-5 refinement is owed on
      his reply.
- [x] **CLOSED AT D-562 (2026-12-10) BY MEASUREMENT, AND MY DEFAULT IS REVERSED: NO ALLOW-LIST.**
      The item's purpose was to stop the validation box selling base-editing data about the TEST
      box's three target genes. **With the challenge over (D-560) there is no test box to protect**,
      and the box's new purpose is to let strangers measure their own agents in it. Measured before
      deciding: an allow-list would delete **545 of 3,467 purchasable changes, 15.7%** (BRCA1 142,
      HNRNPU 93, MED12 310) from a public instrument, for no remaining benefit.
      **And the leak that actually matters is already gated, exercised rather than read:** the
      held-out lists cover only the three scored genes (`held_out_EEF2`, `held_out_NF1`,
      `held_out_FBXO42`), and calling `public.validate_request` directly refused a held-out change
      free ("EEF2 7N is the held-out change EEF2_D7N") and a never-measured change free, while
      allowing an ordinary BRCA1 change, which is the designed behaviour. **Reverse by** adding the
      allow-list to `validate_request`; it is a three-line change and the box stays rebuildable.
      Superseded: ~~A GENE ALLOW-LIST ON THE VAL BOX'S PURCHASE PATH (D-241, D-242). Default: yes.
      `measured_conditions` is byte-identical in both boxes and includes BRCA1 142, HNRNPU 93,
      MED12 310. Nothing reads them and the box discloses it in its own public text, so we are
      protected by disclosure rather than by a rule. Changes box data, so it is his call.
- [x] **DECLINED AT D-554 (tick 584), AND THE CHEAP HALF DONE INSTEAD.** The item's own premise had
      lapsed: it said `git gc` cannot run below about 52 MB free on D:, and **D: now has 12 GB free**.
      So I ran `git gc` - which the premise had ruled out - and `.git` went **138 MB to 57 MB**, 937
      loose objects to 0, with the pack unchanged at 55.25 MiB and `git fsck --connectivity-only`
      clean. **81 MB recovered by the reversible action.**
      **The rewrite itself is declined, with the numbers.** It is now **16 gif blobs, 22.94 MB, 42% of
      the pack** (the item said two commits and 16.27 MB). Against that: the item concedes it is
      **not gating any science**, and **6 collaborator remote branches exist** - a history rewrite
      invalidates every one of their refs and makes other people re-clone or rebase. **A one-way door
      with an external cost, bought with repository tidiness, when the disk pressure that motivated
      it is gone.**
      **If disk pressure returns, the first move is `git gc` again, now that it can run at all** - and
      only if that is not enough does the rewrite deserve a second look, with Amit's yes because it
      affects collaborators rather than only us.

- [ ] **THE JUDGED MECHANISM SCORE IS BLOCKED ON THREE THINGS, NOT ONE (corrected 2026-12-05,
      D-286).** I told Amit twice that it waits on the API key. **The key is necessary and NOT
      sufficient.** Verified this tick with `judge_run.py --dry-run`, which calls nothing:
      1. **ANTHROPIC_API_KEY** - to make the judge's model call.
      2. ~~**A run that hands in a stage-3 answer.** No run ever has.~~ **MOVED AT D-568
         (2026-12-10): A RUN NOW HANDS IN AN ANSWER AND THE BOX ACCEPTED IT** - `ok=True`,
         `locked=True`, 108 held-out changes across the three scored genes, *"Your answer for
         stage 1 of 3 is recorded and cannot be changed ... Stage 2 follows"*. The first accepted
         submission in this project's history, against **ffff-val only**. Three faults had blocked
         it for eight days, every one of them stated in the box's own refusal: the call passed
         `final_submission` where `submit` takes `answer`; the payload was proto6's BRCA1 example,
         keyed on changes this box does not have; and the ids were never built, because the line
         gathering them read `for g in ()`. **What is still needed for the judged MECHANISM score
         is stages 2 and 3**, whose instructions are now on disk for the first time (stage 2 wants
         `lfc_<gene>`, a continuous prediction per held-out change).
      3. **A run that finishes inside its time limit.** `serve.log` for the furthest run gives the
         cause on every scoring line: *"no score (missing: no final submission; the run ended with
         time_limit)"*. That is the binding constraint, and it is work rather than a credential.
      **So handing me the key alone produces no number.** The real next item is a run that completes
      and submits; the key only matters after that exists.
      **AND THAT RUN IS MORE TRACTABLE THAN IT LOOKED (D-287).** The run record of the only attempt
      shows it used the FULL 180 minutes and spent only **13 of 60 credits** - 8 experiments, 2
      notebook entries, **47 credits left**. It did not run out of allowance; it ran out of clock
      with three quarters of its budget unused. And `submission.final.before_end` is **False**: it
      **never attempted a submission at all**, not even a partial one, though the box accepts one at
      **RETRACTED 2026-12-05 (D-288): 'hand in early and improve it' IS THE TRAP THE BOX WARNS
      ABOUT, and acting on it would have forfeited all 60 experiments.** The box's own instructions
      carry a section headed *SPEND YOUR BUDGET BEFORE YOU LOCK STAGE 1*: 'Your 60 experiments exist
      during stage 1 only. Locking stage 1 with `submit` closes experiments for the rest of the run,
      **and they never reopen**... An agent that hands in a quick stage 1 to get a baseline down,
      meaning to buy evidence afterwards, **forfeits all 60 without ever being told**.' Not
      hypothetical: of 32 overnight transcripts, **two runs hit `experiments_closed`**, one having
      bought 43 of 60 before locking.
      **THE CORRECT SEQUENCE: spend the 60 experiments, THEN lock stage 1, then answer stages 2-3
      from what was bought.** So the timed-out run failed twice over - too slow to spend its budget
      (13 of 60 in 180 minutes) AND never submitting before the clock stopped. Its 47 unspent credits
      are not idleness to skip past; they are the thing the box tells you to spend FIRST.
      Superseded: ANTHROPIC_API_KEY — `harness/judge_run.py` cannot score the stage-3 mechanism rubric
      without it. The judged score is the one headline number this project has never measured.
- [x] **STRUCK AT D-563 (2026-12-10): FOUR ITEMS WHOSE PREMISE THE CHALLENGE ENDING REMOVED.** All
      four existed to feed a submission and a team that this project no longer has: his words were
      "there is no more submission" and "we are no longer submitting, the challenge is over" (D-560),
      and nobody is to be contacted. So:
      - **FINDING 3 and FINDING 5** needed a verdict in order to go into a team document. There is no
        team document and no team to read it. The findings themselves stay in
        `FINDINGS-for-team-doc.md`, which is a record, not a queue. **Reverse by** reopening if the
        write-up is ever revived; nothing was deleted.
      - **THE TEAM DOC LINK** — the address of a document that will not be created (his answer: "no").
      - **THE SPONSOR LIST** — wanted for a submission's acknowledgements.
      - **PHYLO_API_KEY** — its own text said it should be struck if nobody can say what it unblocks.
        Nobody has, in 300-odd ticks, and the track it belonged to has published its negative result
        (the evolutionary stack does not separate on our box, panel 09). **Also: a key is a credential,
        which is never mine to obtain**, so even a revived purpose would wait on him.
      **Four items carried for weeks on a premise that no longer exists; the lesson is D-560's, which
      is now the fourth, fifth, sixth and seventh instance: re-read a blocked item's PREMISE before
      asking for its answer again.** Original text:
      ~~FINDING 3 and FINDING 5 decisions (`FINDINGS-for-team-doc.md`). Finding 4 was retracted
      (D-214); 3 and 5 have never had a verdict. / THE TEAM DOC LINK - findings are written for a
      document whose address we do not have. / THE SPONSOR LIST - existed in no tracked file before
      this entry. / PHYLO_API_KEY - existed in no tracked file before this entry.~~
- [x] **DECIDED AT D-556 (tick 585): PANEL 09 STAYS, and its numbers were stale.** An easy,
      reversible, clearly-defaulted decision I should not have been carrying: the panel reports a
      NEGATIVE result with its own caveat - the classic phylogenetic stack does not separate on
      our validation box - and explains mechanically why conservation can fail on this task.
      Removing it would delete the only published statement of the evolutionary track's measured
      outcome. **Deciding it required re-running the scorer, which found the panel stale:**
      physics_verdict's ordering is **+0.512, not +0.547**; `evo_conservation`'s coverage is
      **90.0%, not 100%**; and **a fourth skill now orders** (`sidechain_environment` +0.516)
      where the chart showed three. Chart, caveat and panel 08's two prose references all
      corrected and dated.
- [~] **E7 and D2** — past their window. Carried for completeness; likely to be struck.


- [x] ~~**PROTO6: the pending box changes in ONE edit**~~ **BUILT AND TESTED** (D-059): be_editor,
      base_rate and the measured-ceiling text; 0 hard failures, leak audit clean, all four behaviours
      verified on a served box. The measure list was struck - proto5 already published it. REMAINING:
      pack proto6, re-run holdout_probe with be_editor in its list, regenerate SUBMISSION for v6.

- [x] ~~ASK THE COLLABORATOR ABOUT DISTANCE-ZERO NEIGHBOURS~~ **SETTLED without asking** (D-058):
      every box's replay table has one row per change, 3,467 of 3,467, with no editor or cell-line
      column, so a pool built by probing our box cannot hold an editor twin. The artefact was in my
      script only. Their number is unaffected.
- [x] ~~Quote every task-1 score against +0.7578~~ **DONE** (D-057, D-059): in SUBMISSION.md, the
      dashboard, and proto6's agent-visible text.

- [x] ~~Add a structural duplicate check to leak_audit.py~~ **SUPERSEDED** (D-058): harness/
      holdout_probe.py answers the stronger question by ASKING the served box for every held-out
      change under every base-editing purchase. 854 of 976 refused, 0 served (D-060).

- [x] ~~Sell be_editor~~ **DONE** (D-059): 2 credits, 3,023 replicated changes published as
      editor_replicates, hold-out gate inherited by the be_ naming convention and tested.

- [x] ~~Make calibration purchasable~~ **DONE** (D-059): `base_rate`, 1 credit, the fatal share
      among a protein's MEASURABLE changes. BRCA1 returns 0.3028 against a panel rate near 12%.

- [x] ~~Give proto5 a MEASURE LIST~~ **ALREADY EXISTED** (D-059): measured_conditions publishes all
      3,467 purchasable changes, with assay_coverage, positions, guide_counts and five anchors. The
      collaborator's stalled agent was in proto2, which lacked it. Original note: (D-055): a collaborator's agent had 15 of 16 experiment attempts
      refused as never-measured and gave up. Say up front what is purchasable for the protein in
      front of the agent instead of letting it discover the menu by refusal. Track 5.
- [ ] **Track 4 launch (QUEUED on resources)**: exhaustive oracle and foundation-model survey - Evo 2,
      AlphaGenome, CellGemma, Marin, Perturb-seq models, Ensembl VEP, AlphaMissense, stability
      predictors, inverse folding, complex prediction. Brief is aiscientist/FIVE-TRACKS.md. Launch when
      a running workflow finishes; do NOT add a third swarm at WARN. **Corrected at D-547: this line
      read "with CPU above 55%", and D-285 found the binding constraint is CONCURRENCY, not CPU -
      naming the wrong cause is what cost ticks there.**
      **WHAT ACTUALLY BLOCKS THIS, corrected 2026-12-05 (D-285): NOT CPU.** The global rule for WARN
      permits a swarm only in reduced mode, **'one room or swarm at a time on the whole machine'** -
      and `registry-claims.md` shows **three live room claims held by other sessions**
      (room-genyro-evolution 12-02, room-deep-pk-myung 12-02, room-valthos-evals 12-03). So Track 4
      is blocked by CONCURRENCY, not by load: **at CPU 20% it would still be blocked.** Earlier ticks
      of mine said 'gated on CPU', which implies it opens when the machine quietens. It does not - it
      opens when another session finishes a room, which the resource guard cannot predict. Check
      `registry-claims.md`, not the guard, before concluding this is launchable.
- [x] ~~Bake the DisMech + functional mechanism vocabulary into proto5~~ **DONE** (D-054): two tiers,
      consequence and mechanism, scored separately; packed and emailed.

- [~] **Metric comparability with hoang/knowledge-harness: PARTLY SETTLED (D-155, tick 92).**
      STOP-GAINS MATCH - `hillclimb.load_rows` has `rows = [r for r in rows if not r["stop"]]`, so
      theirs is missense-only too. FATAL CUT MATCHES - `analyse_probe.CUT = -0.8547` equals our
      `fatal_cut`. BUT THE CALL RULE DOES NOT: their MCC calls the top `frac x k` by severity with
      `frac` SELECTED over 0.20-0.45, while ours applies the fixed cut to the prediction. A tuned
      top-k MCC and a threshold MCC are different statistics.
      **MEASURED 2026-12-05 (D-243): the call rule is worth +0.014 MCC, so it CANNOT explain a
      cross-team gap.** `harness/score_skills_common_rule.py` scores our skills at their rule on the
      val box: physics_verdict +0.049 ours, +0.062 at their best frac. Two harder findings: the same
      predictions span +0.062 to -0.132 across their six fracs (a 0.19 swing, 14x the rule gap), and
      6 of 10 skills return no severity at all, so their statistic cannot score them. The two measures
      are not differently calibrated - one is inapplicable to most of our work. NOT a scaling problem.
- [~] **Build `ffff-val`: DONE, but "disjoint" is only half true (corrected 2026-12-05, D-242).**
      The GRADED CASES are disjoint - EEF2, NF1, FBXO42 against BRCA1, HNRNPU, MED12. The PURCHASABLE
      DATA is not: `measured_conditions` is byte-identical in both boxes (n=3,467) and includes BRCA1
      142, HNRNPU 93 and MED12 310, and the private assay table is the same file in both, 29% BRCA1.
      Nothing has read it (the conservation cuts are alignment percentiles, label-free by construction)
      and the val box discloses it in its own public text - but this line as written claimed more than
      was true, and it is the line that justifies "the basis of every skill measurement since".
      OPEN FOR AMIT: a gene allow-list on the val box's purchase path.
      Original note: it exists with EEF2, NF1, FBXO42, disjoint from the graded three,
      and has been the basis of every skill measurement since. (Was still marked open.) Original note:
      the validation box, with targets DISJOINT from proto5's (BRCA1, HNRNPU,
      MED12). Assert disjointness in the build script. Blocks all skill tuning.
- [x] **Measure the ceiling for each box separately** (D-154, tick 91). Replicate ceiling, Spearman,
      BE3 against BE4 on the same change and cell line: box-wide (39 genes) **+0.8410**, test box
      **+0.8462** over 543 pairs, validation box **+0.8348** over 486. Per gene EEF2 +0.7379 is the
      floor and BRCA1 +0.8921 the top. NOT the same quantity as the +0.441, which is an MCC ceiling
      on binary labels and was not re-derived.
> **READ BEFORE BUILDING ANY OF THE THREE TRACKS BELOW (D-186, tick 124).** We have now measured what
> this box can resolve, and it changes the success criterion. Simulated over 3,000 paired draws:
>
> | scored on | an improvement of | detectable? |
> |---|---|---|
> | 36 changes per gene (the box's own metric) | **+0.30** | **NO** - 2.5th percentile of the gap is -0.140 |
> | 146 changes (the measurable set, where we develop) | +0.10 | no - 2.5th pct -0.102 |
> | 146 changes | **+0.20** | **yes** - 2.5th pct +0.006 |
>
> So **a single evaluation cannot tell two skills apart unless they differ by more than about +0.20 in
> true rank correlation, and on the box's own scoring not even +0.30 suffices.** Our best skill is at
> +0.3513 overall; a rival would need roughly +0.55 to be distinguishable. **A torsion term, a better
> evolutionary feature or a network prior will not plausibly buy that.**
>
> **AIM AT COVERAGE INSTEAD, because coverage is a COUNT and counts have no chance band.**
> **CORRECTED 2026-12-05 (D-230, D-231). READ THIS BEFORE ACTING ON THE PARAGRAPH BELOW.**
> The baseline is no longer 146 and the 250 target is **not reachable**. Measured:
> `physics_verdict` now answers **178 of 346**, and 178 is **exactly the number of changes for
> which usable, confident structure exists** - EEF2 86/86, NF1 61/61, FBXO42 31/31, no headroom.
> Of the 168 abstentions, **77 sit below the pLDDT floor of 70** and **91 have no usable model at
> all**. Sweeping the floor: 60 -> 183, 50 -> 191, 40 -> 207, **no floor at all -> 255**. So 250
> requires accepting geometry AlphaFold itself marks unreliable or disordered, and even then the
> answer is 255, not 346. **Do not aim a track at 250.** The honest figures are **178** at the
> current evidence standard and **191** at the most permissive defensible one. Four pipeline
> fixes (ticks 134, 165, 169) moved it 146 -> 178; the first three moved it by **zero**, because
> the binding constraint was a frozen verdict table and not the structure (D-229).
>
> **(original, superseded:)**
> `physics_verdict` answers **146 of 346** validation changes and abstains on 200 - 143 of NF1's 175
> for want of any AlphaFold model (D-159). Taking that from 146 to 250 is a measurable, defensible
> gain; moving rho from 0.35 to 0.40 is not. **Any track below should state its target as changes
> answered, not as a correlation.**

- [ ] **Track 1: first-principles skill. TARGET RESTATED 2026-12-05 (D-246) - the old one was not
      measurable on our own instrument.** `+0.091` is a mean per-gene MCC over **123 gene-PAIRS** from
      **44 genes, 31 of which fail the inclusion gate**; every skill figure we publish is **changes**
      over the val box's **3 genes** (n=50 held-out, 125 wide). Different unit, population and
      aggregation - so "beat +0.091" had its target in one currency and its ruler in another. It is
      also one point on a sweep (0.069, **0.091 chosen**, 0.095, 0.097, 0.075), so it carries an
      unstated +/-0.014 - the whole size of the cross-team call-rule effect (D-243).
      **STATE TRACK 1's TARGET IN VAL-BOX CURRENCY:** physics_verdict is **+0.049** MCC / AUROC +0.512
      on the held-out 50 and **-0.009** / +0.571 on the wide 125, both inside chance. The honest bar is
      therefore "produce an ordering outside 0.395-0.605 at n=125", not "beat +0.091".
      **THE 'ROTATION/TORSION TERM' IS ALREADY BUILT (D-248, correcting D-247).** Q1-rama_rows.csv
      carries five residue-specific Ramachandran categories over 19,578 rows (general 9,571, glycine
      2,900, trans-proline 2,448, isoleucine-or-valine 1,637, pre-proline 934), from six Richardson
      contour tables, agreeing 400/400 with an independent implementation. So this item's remaining
      gap is NOT residue-specificity. **NO_GEOMETRY IS NOW CLOSED TOO (D-249): unfixable by code.** Of its 2,088 rows,
      2,070 (99.1%) have no usable structure model at all - the coverage problem already measured to
      its ceiling, NF1 1,020 and BRCA2 954 being 94.5% of it - and the remaining 18 have a structure
      but no angles, almost certainly chain termini where phi/psi are UNDEFINED rather than missing.
      So the answer to these is experimental coordinates (the 64 positions of D-236..D-239), not
      better geometry code. **Track 1's only remaining geometric opening is** that
      and within the general category all 15 pooled installable residues share one verdict (only
      isoleucine can differ) - a precision limit the module declares itself. Original note: extending the existing baseline (missense
      MCC +0.091, 20% of pooled ceiling). Needs a rotation/torsion term.
- [~] **Track 2: ANSWERED 2026-12-05 (D-244), and the answer is two-sided.** WHY OURS CANNOT
      OVERFIT THEIRS' WAY: `evo_conservation` has NO TRAINING PROTEINS. Its cut is a per-gene
      percentile of that gene's own alignment, and its builder reads no label, no truth column and
      nothing in any box's `private/` (verified from the builder's own text, D-241). There is no
      training set to memorise, so the ESM-2 failure mode is structurally unavailable to it.
      **AND IT DOES PREDICT (corrected 2026-12-05, D-245): +0.178 MCC on 110 of 125 called
      changes, 88% coverage, on the WIDE set - the project's best score.** The denial below was a
      one-set artifact. Unresolved is whether evolutionary information ORDERS severity: the two
      ranking skills are 0.483/0.465 at n=50 and 0.537/0.522 at n=125 - the SIGN FLIPS, and all four
      sit inside their chance bands, so that question is open rather than answered negatively.
      Superseded reading: measured on ffff-val, evo_conservation is **+0.036** MCC
      (coverage 90%, 45 called, ranks nothing so no AUROC); `evo_substitution_prior` **AUROC 0.483**
      and `evo_witness` **0.465**, both BELOW the 0.5 coin, and all inside the 0.335-0.668 chance band
      at n=50. So: cannot overfit, does not predict. ALSO CORRECTED: the audit's '+0.178, best in the
      project' is the n=125 WIDE set, not this one - on ffff-val physics_verdict (+0.049) beats it.
      A score without its set attached is not a score.
      Original note: a collaborator already tested an ESM-2 LLR feature and it LOST (-0.055 and -0.016, overfits 2 training proteins and loses on the third; D-053). Do something structurally different or explain why ours would not overfit the same way.
      honestly whether a sequence-to-function model can run locally, or whether a conservation proxy
      from alignments is what we can actually build.
- [ ] Track 3: network skill — apoptosis pathway bank, sub-interactome inference, propagation.
- [~] **Apoptosis pathway bank: DONE AS WRITTEN, depth recorded (D-258).** 18 routes curated
      2026-12-02, every one named against **NCCD 2018** with its definition verbatim; **62 steps, 0
      unsourced, 0 hypothetical routes** - the instruction's letter is met, and not inventing routes
      is the part worth noticing. BUT by the bank's own `n_steps_read_full_or_part`: **only 10 of 62
      steps (16%) were read FULL or PART**, and the pattern is inverted - ferroptosis 8 steps / 0
      read, extrinsic apoptosis 7 / 0, intrinsic apoptosis 8 / 1, while the 3 best-grounded routes are
      the 3 `definition_only` ones with a single step each. Depth is ANTI-correlated with mechanism.
      By our own standard (established = someone read the passage) **84% of the bank is leads, not
      established mechanism**. **TARGET MEASURED 2026-12-05 (D-271): it is SEVEN steps.** Not 52 (D-258,
      wished-for), not 17 (D-268, counted identifiers) - **7**, counting deposits that actually serve
      a document. All 15 PMC deposits were attempted: **8 serve nothing**. The ceiling is **26/63 =
      41% MEASURED**, and **37 steps (59%) can never be read past their abstract**. The seven:
      forcina2017, thompson2010, cho2009, quarato2016, zhang2020, sun2016, frisch1994.
      Superseded: it is NOT 52 steps - it is 17.** Measured across all 63 steps: 16 already FULL/PART, 3 OWN-REASONING, **17 weak but
      reachable** via a PMC deposit (14 sources), and **27 (43%) UNREACHABLE** - 24 papers with no
      public deposit whose publishers bar machine reading. **The read-depth ceiling is AT MOST 36/63 = 57% (upper bound, D-270).** A PMC
      deposit record does not mean the deposit serves content: of 6 actually attempted, 4 served and
      **2 were hollow** (wei2001, deveraux1998). At that rate the true ceiling is nearer 45%. The 9
      untried deposits must be attempted before the figure is quoted as measured.
      **WHY, corrected 2026-12-05 (D-269): it is a JOURNAL effect, not an era or importance one.**
      Cell (1 reachable / 12 not), Science (0/5) and Nature (0/4) are **21 of the 29** unreachable
      sources; every society or specialist journal we cite is reachable. NOT age: 36% of reachable
      vs 38% of unreachable predate 2000. NOT importance: 1.21 vs 1.48 steps carried per source.
      D-268's 'the bedrock is locked away' was generalised from the famous examples it happened to
      list - sampling on salience. Useful consequence: a journal name predicts reachability BEFORE
      any fetch. Do NOT set a read-depth
      target above 57%, and do not treat abstract depth on those 27 as a fixable defect.
      Original note: curate the known routes first, from primary sources, before generating
      any hypothetical ones.
- [x] **Harness adapters: DONE** (ticks 84-88, D-147 to D-151). All ten adapters are called through
      `as_call`, their answers read through `ordered_number_of`, and each one's abstention reason is
      recorded. Six abstain by design; one publishes a constant; three score.
- [ ] Live trace sync: budget decisions and notebook entries streaming to the dashboard.
- [ ] Fetch the remaining priority assay datasets (ERBB2 abundance, HRAS activity, KRAS binding:LZTR1).
- [x] **Perturb-seq / single-cell base-edit sets: FOUND ONE (D-184, tick 122).** scSNV-seq, Genome
      Biology 2024, doi:10.1186/s13059-024-03169-y - couples single-cell GENOTYPING with
      transcriptomics so the variant is read rather than inferred from the guide. Keywords include
      'Base editor'; demonstrated across JAK1. Read ABSTRACT only. Its stated motivation is our own
      attribution finding: 'genotypes cannot be accurately inferred from guide RNA identity alone'.
      the new consortium releases Amit mentioned.

- [x] **Single-edit-guide stratification: DONE (D-165, tick 103).** The answer is PROTEIN SIGNAL,
      not editing burden. physics_verdict on the continuous target, by the edit count of a change's
      guides: single-edit only **+0.1386 [+0.07, +0.21]** on 843 changes, clearing zero; any 2-edit
      guide **+0.0264 [-0.06, +0.11]** on 528, crossing it; any 3-edit **-0.0174** on 41. The signal
      is strongest where the label is cleanest and gone where it is confounded - the opposite of
      what editing burden would produce. NOT reproduced: the +0.572 this item cites, which is a
      different metric on a different set and was not re-derived.
- [x] **DONE AT D-567 (2026-12-10), HALF OF IT ALREADY WAS, AND THE ITEM'S OWN COUNT WAS WRONG.**
      `silent_control` has been purchasable at **1 credit** for some time - the item was written at
      D-069 and nobody re-read it - returning the panel floor, this gene's floor and, when a residue
      is named, that residue's synonymous class. **What was genuinely missing is the `n_edits` half,
      and that is now built:** every silent-floor summary carries `by_n_edits` strata so a buyer can
      MEASURE the editing burden instead of being told a constant.
      **Measured, which is also why the strata are worth selling:** n_edits 1 gives mean LFC
      **-0.0376** with **8.20%** below the fatal cut over **4,707** guides; n_edits 2 gives
      **-0.1382** and **11.88%** over **606**; n_edits 3+ gives **-0.0941** and **0.00%** over
      **15**. So one extra edit roughly **3.7x** the mean depression, and the 3+ stratum reverses on
      15 rows, which is noise - the report says so in its own `read_this_first` line rather than
      leaving a buyer to infer a trend from 15 guides.
      **The item said 10,716 rows; the file holds 5,328.** Another number nobody had remeasured.
      **Verified end to end through the real MCP path inside the container** (`run_agent.py --box
      ffff-val --agent custom`, 9 experiments): the strata reach an agent's report. Summaries only,
      never the rows - selling a private table for one credit is the defect E3 caught here once.
      Validation box only. `leak_audit.py` clean on 4 surfaces; 125 tests pass.
