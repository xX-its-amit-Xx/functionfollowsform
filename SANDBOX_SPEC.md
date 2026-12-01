# Eval sandbox spec: "Which residues kill the cell when mutated?" (DRAFT v0, 2026-12-01)

Track: **Dry** (pre-existing data; agent never touches a wet lab). Stage 1 only for the 6 PM submission; stages 2-3 are stretch.

Plain-words glossary (first use):
- **Residue**: one amino acid in a protein chain.
- **Base editing**: a CRISPR variant that chemically swaps one DNA letter (C to T, or A to G) without cutting both strands, so it changes one residue.
- **Guide RNA (gRNA)**: the short RNA that steers the editor to a DNA spot. Each gRNA is a barcode for one mutation.
- **LFC (log fold change)**: log2(gRNA count at end / gRNA count at start). Negative = guide depleted = cells carrying that mutation grew worse or died.
- **BE3D**: the paper/method that scores base-editing screens per residue and borrows strength from structural neighbours.
- **ClinVar**: public database of human variants labelled pathogenic / benign.
- **Oracle**: the hidden grader that knows the true answers.

## Q1. What is the agent trying to discover?
Which residues in a given protein are *functionally essential*: mutating them depletes cells (strong negative LFC). Stage 1 = top-10 residues per protein. Stage 2 = LFC per residue. Stage 3 = mechanism (which of ~5 cell-death pathways).

## Q2. What system does it investigate?
283 proteins with base-editing screen data in a human cell line. Per task, the agent gets one protein: UniProt ID, sequence, optional AlphaFold structure, literature access. It does NOT get screen LFCs for that protein.

## Q3. What experiments can it run?
Tools: sequence/structure lookup, literature search (PubMed), conservation/ClinVar lookup of *public* data, and **the oracle** (see Q4). Budget: max 20 tool calls and 3 oracle queries per protein (to stop brute-force enumeration of the answer).

## Q4. What does the agent submit?
A ranked list of 10 residue positions per protein. Oracle feedback options (pick one for v0; recommended = B):
- A: binary only, "k of 10 are lethal".
- **B (recommended)**: per-residue hit/miss for the submitted 10, plus no information about unsubmitted residues. Lets the agent refine without leaking the full answer.
- C: full ranked order of true top residues (too leaky; reject).
Final score = score of the last submission.

## Q5. How is success evaluated?
Ground truth: residue is "lethal" if its aggregated LFC is below a threshold (e.g. bottom 10% of the protein's measured residues, FDR-controlled). Metrics:
- Precision@10 (primary).
- Enrichment over random picks and over a baseline (conservation-only).
- Penalty-free handling of unmeasured residues (coverage is only ~20-30%): score only on measured residues, and exclude unmeasured ones from the denominator. Say so explicitly, since "no data" is not "not lethal".
Stretch: Spearman correlation of predicted vs true LFC; rubric score for mechanism.

## Q6. Sandbox validation tests (roadblock checks)
Must-fix:
1. Runs end to end: reference agent (random picks) and trivial agent (conservation top-10) both produce scores.
2. Hidden answers hidden: grep the agent-visible filesystem and tool outputs for the truth file; oracle returns only what Q4-B allows; query limit enforced.
3. Random baseline scores near chance; a leak-by-design "oracle agent" scores ~1.0 (proves the metric can reach the top).
Advisory:
4. Science check: lethal residues enrich in known essential domains / ClinVar pathogenic sites.
5. Check that LFC from nonsense (stop-gain) guides is strongly negative and silent mutations near zero (assay sanity).

## Data plan
- Design on public data (BE3D supplement, public DMS). Evaluate on the proprietary Broad set (never in the repo; oracle loaded from a path at grading time).
- Open item: count how many of 283 genes have ClinVar pathogenic variants to use as a second, independent truth.

## Open decisions for Amit
1. Feedback option: default B.
2. Lethality threshold definition: default bottom 10% of measured residues.
3. Query budget: default 3 oracle calls, 20 tool calls.
