# Decision log
## D-001 (2026-12-01, Amit): follow-up data and single-protein assays count as evidence
Proposal derived from his words, to be confirmed: three tiers. T1 screen (BE LFC, DMS). T2 follow-up cell data (knock-in lines, rescue, Perturb-seq, blots). T3 single-protein assays (activity, binding, stability, structure).
Rules: a mechanism label needs T2 or T3 support, else "unexplained". Stage 3 graded on variants with follow-up evidence, citation held in private table. Agent scored on whether its cited assay supports the mechanism it names.
Risk: leakage if the agent can read the paper that made a label. Open: which papers the agent may read; avoid held-out variants made famous by one paper.
Rejected: labelling mechanism from LFC alone (cannot separate destabilised from catalytic-dead).
## D-002 (2026-12-01, Amit): align curated case studies with gnomAD, ClinVar, STRING and other PPI databases, DisMech
Purpose: rank mechanism classes/pathways by bona fide evidence. Caveat to carry: databases share curation and literature, so agreement is not fully independent. DisMech unverified.
## D-003 (2026-12-01, Amit): the case set is organised as easy / medium / hard amino-acid changes
Proposed definition (to confirm): difficulty = how much of the hidden answer can be worked out from public information.
Easy: stop-gain/start-loss in essential gene, catalytic-site, conserved + gnomAD-constrained, ClinVar pathogenic, T2/T3 agrees with screen, mechanism known. Conservation baseline should do well.
Medium: signal in screen, cause needs reasoning (PPI interface via STRING, destabilisation via structure, KO-tolerated but edit-lethal). Some T2/T3 or two independent databases agree.
Hard: lethal with T1 evidence only, ClinVar vs screen disagreement, DMS vs BE conflict, bystander ambiguity, authors say mechanism unclear. Stage 1-2 graded on the screen; stage 3 only where follow-up evidence exists, else expert read.
Assignment: by rule from D-001/D-002 alignment, human spot-check on borderline cases.
Validation: baselines must score in order (random ~chance; conservation high on easy, lower on medium/hard). If not, the tier rules are wrong.
Report precision@10 per tier; held-out set includes all three tiers, hard cases chosen by Amit.
## D-004 (2026-12-01, Amit): spatial proteomics as an additional evidence source, gathered in parallel
Use for: mislocalisation mechanism; spatial neighbours vs PPI partners. Method: official downloads/APIs and licence check, not page scraping. Mostly wild-type data; mutant imaging counts as T2.
## D-005 (2026-12-01, Amit): three eval stages
Stage 1: predict which AA changes are lethal (precision@10 on the screen, T1). Stage 2: predict LFC value (Spearman, mean error; T1). Stage 3: predict why each is lethal (mechanism class from a fixed list incl. "unexplained", plus cited assay; graded where T2/T3 evidence exists, else expert read).
Reported per stage x per difficulty tier (D-003); no single combined score.
Open: fixed mechanism class list (start from u2's five routes); rubric for stage 3.
## D-006 (2026-12-01, Amit: "need ground truth for all; all browsable in the dashboard")
Conflict: a public dashboard would leak held-out answers. Resolution proposed: public dev set fully browsable (cases.json, public data only); held-out set (Broad data, Amit's hard picks) never on the dashboard, only aggregate scores per stage x tier; private browsable view only behind Cloudflare Access, set up by Amit. Schema in GROUND_TRUTH.md.
## D-007 (2026-12-01, Amit: "all baked into the broadbox in a clever way")
Design in BOX_DESIGN.md: one curated table -> replay oracle (dev), three held-out tier sets, three stages (selection / values / choice+claims), 9 per-stage-per-tier results, dashboard cases.json from the same source. Not yet built; waiting on the data.
## D-008 (2026-12-01, Amit): BE3D as the damp oracle / eval function; compare different boxes
Plan: BE3D-filled LFC as a `damp` oracle (truth: model_generated; fit on dev genes only; heldout_in_training: no, verified by removing held-out neighbours). Box variants to compare with the same agents and held-out sets: A replay (raw measured), B damp (BE3D-filled), C dry (no experiments), D hybrid (measured where present, BE3D elsewhere). Metric: per-stage x per-tier scores vs conservation baseline.
Unverified: that BE3D is a predictor usable on new genes (u1 read README/Zenodo only in PART; manuscript "in preparation"); its licence; whether Broad BE3D data may sit in a public box (Amit/Broad decide).
## D-009 (2026-12-01, Amit): stage 1 = rank top-10 DISTINCT regions; feedback mode is a design choice
Submission: 10 residues, all pairwise >= 5 A apart (read from Amit's "<5 A apart" as "at least 5 A"; to confirm). Distance from AlphaFold structure; invalid answers rejected in evaluate. Purpose: stop one lethal patch scoring 10/10; handles BE3D neighbour smoothing.
Feedback modes as box variants (mode read from context.variant settings): F0 count only (~3.5 bits), F1 binary per pick (10 bits), F2 rank order of picks (log2(10!) ~ 21.8 bits). Same agents/held-out sets; compare score gain per query and final precision@10 per tier; add a "query-only reconstruction attack" baseline to test leakage.
Open: region lethal if any measured residue lethal vs majority (coverage only 20-30% so "any measured" is practical but noisier); C-alpha vs any-atom distance; query cap per mode.
## D-010 (2026-12-01, Amit: "study how agents learn; force them to keep a notebook throughout")
Platform (fixed, from starter src/broadbox/AGENTS.md rule 2): initial theory before first experiment; rationale (why + expected) on every experiment; final entry after last experiment. Between-experiment entries asked, not gated. Scoring code cannot see notebook/rationale (context.log excludes it); reasoning is judged by people on a 4-behaviour 0-3 rubric (hypothesis generation, discriminating experiments, contradictory evidence, revision), judging not built yet in this version.
Our additions: (1) required request fields `expected_hits` (0-10) and `testing` (hypothesis id from a short list) so code can compute calibration and surprise per query; (2) per-stage theory text in each lock; (3) own post-hoc analysis of the reasoning records (model-judged, labelled ours): revision after contradiction, discriminating queries, precision gain per query; (4) dashboard per-run timeline.
Risk: rubric still draft; our model-judge is not BroadBox's judging.
## D-008 revision (2026-12-01, after u9 BE3D repo review; PART read, nothing run)
BE3D (MIT; Zenodo data CC BY 4.0; manuscript in preparation) averages measured LFC within 6 A (default); it smooths/fills gaps only for screened genes and cannot score a gene with no data. Consequences: (1) box B (damp) holds out RESIDUES within screened genes with BE3D recomputed after masking; boxes A and C keep whole-gene holdouts. (2) D-009 distinct-region minimum raised from 5 A to >= smoothing radius (try 10 A) because 5 A picks share smoothed neighbours; test sensitivity. (3) Leakage test: held-out values must not change when their neighbours are removed. (4) Do not ship the bundled MORC2 example (may be unpublished Lu et al.).
## D-011 (2026-12-01, Amit): start with the 47 high-interest genes from a Doench-lab Cell paper; test agents end to end on them
Paper URL given by Amit: cell.com/cell/fulltext/S0092-8674(21)00012-X (identity and list to be verified from the page, unit u10; may match the 47-gene set in the BE3D Zenodo record, unverified). Plan: dev/held-out split within these genes, run baselines and an LLM agent through the box, report per stage and tier. Case studies for these genes are logged to the dashboard via casestudies/log_case.py as they are found.
## D-012 (2026-12-01, proposal from unit u17; to confirm): stage 3 scoring
E3 fired because the mechanism list was only a table column; a top-level `choice` field naming the list clears it. Recommended: per-case `choice` field (fixed class list incl. "unexplained") scored by custom evaluate only on cases with T2/T3 evidence (reference 1.00, random floor 0.20), plus judged claims text (pending in this BroadBox version). Cited-paper table collected, not scored (a loose consistency check scores 1.00 trivially). All three variants pass `broadbox check` on a test copy; that is acceptance, not validation. Stage 3 scored set is small until more full-text cases exist.
## D-013 (2026-12-01, Amit): stage 1 is PER PROTEIN, not across genes. Supersedes the prototype's cross-gene stage 1.
His words: "Isn't the first stage to predict; given a protein, all of its functionally important regions? (or at least most likely to cause cell death upon a particular mutation)?"
What was wrong: ffff-proto held out 10 WHOLE GENES and asked for 10 picks across them, so the scoring rewarded knowing which genes are essential. The trial agent (precision@10 0.30, = the stop-gain-first baseline) said so in its own notebook: "held-out genes cannot be measured at all ... picks rest on gene-essentiality prior (KPNB1, SF3B1, MED12)". Gene reputation is recall, not discovery, and no experiment could inform it.
Fix (one change, two problems): the unit of the task is ONE protein. Residues are held out WITHIN target proteins, every other row of those proteins stays in the replay table, so experiments on neighbouring residues inform the answer. `kind` becomes new_condition (settings of a thing the agent can otherwise measure).
Stage 1: for each target protein, the 10 residues (>=10 apart, D-009) whose mutation loses cells most. Stage 2: LFC per held-out residue. Stage 3: why (D-012).
Scored per protein, with the mean as headline; no single cross-gene number.
Validation that the fix works: a scripted reference strategy that SPENDS experiments must beat the no-experiment baselines (BroadBox gate 1 / the D6 flag). If it does not, experiments still do not inform and the design is still wrong.
## D-014 (2026-12-01, Amit): the damage depends on the SUBSTITUTION's chemistry, not the position alone
His examples, with the mechanism spelled out:
- Charge flip breaking a salt bridge. A salt bridge is the electrostatic attraction between a negatively charged side chain (a carboxylate, -COO-, on aspartate D or glutamate E) and a positively charged one (an ammonium, -NH3+, on lysine K or arginine R). Flip one partner's sign (D -> K) and the attraction becomes repulsion, so the pair that held two parts of the protein (or two proteins) together now pushes them apart. Lethal where that pair holds an essential pathway's complex together.
- Size change causing misfolding. Glycine's side chain is a single hydrogen (about 60 cubic angstrom); tryptophan's is a large indole ring (about 228). In a tightly packed core there is nowhere to put the extra bulk, so the backbone is forced apart and the fold fails.
- A hydrophobic (water-repelling) patch introduced at a charged or polar surface. Surface residues are normally polar because they face water; a greasy patch is a sticky spot that drives aggregation or binding to the wrong partner.
Consequences for the design:
1. The answer unit is (position, substitution), not position. Our held-out cases are already keyed (gene, position, alt_aa), so this holds; the SPECIFICATION and stage 1 wording must say "change", never "residue", so the task is not misread as position-only.
2. A chemistry-aware baseline is the real bar to beat, not conservation alone: charge flip, side-chain volume change, hydrophobicity change, each weighted by whether the residue is buried or exposed (relative solvent accessibility from an AlphaFold structure). If an LLM agent cannot beat physics rules computed in a few lines, it is adding nothing. This is a stronger shortcut than the ones now being built and is a separate test (queued as u21).
3. A possible way out of the stage 3 ground-truth problem (D-012, where open-access full texts are scarce): structural context is COMPUTABLE even where no paper exists. Buried + large volume increase -> misfolding; surface + charge flip at a residue whose partner is known -> lost interface; catalytic annotation -> catalytic loss. That gives a partial, defensible mechanism truth from physics instead of from literature. It is weaker than a measured mechanism and must be labelled as computed, not observed.
4. Base editors make only a restricted set of substitutions (C->T and A->G at the DNA level), so charge flips may be under-sampled in the screen data. The held-out sample must be checked against the substitution spectrum actually present, or the box cannot test his examples at all.
## D-015 (2026-12-01): measured substitution spectrum of the base-editing data, and why DMS is needed (answers Amit's question)
Measured by me from C:\Temp\ffff\curated\guide_lfc.csv, counting first_edit_ref -> first_edit_alt pairs over all 27,047 edited guide rows (ALL cell lines and both editors; measure stated because a zero here is a property of the measure, not of biology; multi-edit guides are counted by their FIRST edit only, so other substitutions may hide in them).
- Only 32 distinct amino-acid substitutions exist in the whole dataset. Base editors change C->T and A->G (and, read on the opposite strand, G->A and T->C), so the reachable set is tiny.
- Charge flips: present but ONE kind only, E->K, 2,579 rows (9.54%). No K->E, D->K, D->R, R->D or K->D at all.
- Charge LOST (charged -> neutral, e.g. D->N, E->Q): 3,737 rows (13.82%).
- Large side-chain volume increases (>= 60 cubic angstrom): 5,276 rows (19.51%), but Amit's own example G->W is absent: G->W = 0, G->F = 0, G->Y = 0.
- Commonest: E->K, T->I, D->N, Q->*, V->I, P->L, G->S, S->F, L->F, G->K.
Conclusion: of Amit's three mechanism examples, the box can test charge flips only in the E->K direction, can test volume increases but not his G->W case, and cannot test most charge reversals at all. DMS (deep mutational scanning) is therefore not optional for the chemistry axis.
IMPORTANT distinction for sourcing DMS: saturation at the NUCLEOTIDE level (e.g. saturation genome editing, all single-nucleotide variants) still cannot reach substitutions needing 2+ nucleotide changes. D (GAT/GAC) -> K (AAA/AAG) needs two changes, so it is absent even from SNV-saturation data. Only CODON-level saturation (e.g. NNK libraries, all 20 amino acids per position) gives the full charge-flip set. Sourcing must check which kind a dataset is.

## D-016 (2026-12-01, Amit): align cell line types across data sources
Essentiality and lethality depend on the cell line, so a DMS score from one line and a base-editing LFC from another are not interchangeable. Our base-editing screens: HAP1, MELJUSO, OVCAR8 (BE3) and A375 (BE4). Known candidates: BRCA1 saturation genome editing (Findlay 2018) is in HAP1, which MATCHES our lines and is one of the 47 genes, so it is the best alignment target. The KRAS G12C saturation mutagenesis is in H358 and the KRAS base-editing resistance screen in H23, neither of which we have. Rule: when combining sources, state the cell line for every score; prefer same-line comparisons; where lines differ, treat the comparison as a hypothesis, not as ground truth, and say so on the dashboard and in the specification.

## D-015 addendum (2026-12-01, computed): exactly which substitutions need codon-level DMS
Computed from the standard genetic code by analysis/codon_reach.py (my own computation, rerun with that script). Our screens are be3 (191,875 rows) and be4 (38,281 rows), both CYTOSINE base editors, so the chemistry is C->T only (G->A read on the antisense strand); no adenine editor (A->G) data is present.
Of the 380 ordered amino-acid substitutions (stops excluded): 26 (7%) reachable by our cytosine editors, 52 (14%) if adenine editors were added, 150 (39%) by any single-nucleotide change (the ceiling for saturation genome editing), and 230 (61%) need CODON-level saturation.
Of the 8 possible charge flips: E->K is the only one our data can make; K->E would need an adenine editor; the remaining six (D->K, D->R, E->R, K->D, R->D, R->E) need codon-level saturation. This matches the measured counts in D-015 exactly, which is a check that both are right.
Of the 57 substitutions that raise side-chain volume by >= 60 cubic angstrom: our cytosine editors reach 5 (6 with adenine editors added); 39 need codon saturation. Amit's G->W needs single-nucleotide saturation (so SGE-type data would have it); G->F and G->Y need codon saturation.
Consequence: a saturation-genome-editing dataset (all SNVs, e.g. BRCA1 in HAP1) roughly doubles substitution coverage and would add G->W, but still cannot give six of the eight charge flips. Only codon-level DMS can. Sourcing (u22) must therefore report mutagenesis level per dataset, which is why that is its decisive question.

## D-017 (2026-12-01, Amit): the three tasks restated. Supersedes the top-10 selection stage 1 (D-009's pick rule).
His words: "Task 1: agent should predict, given a protein, each amino acid change that is fatal or not (0 or 1)" and "Task 2: agent should predict, given a protein, the LFC value for each amino acid change".
- Task 1: per protein, a BINARY label (0 or 1, fatal or not) for EVERY amino-acid change of that protein. Not a top-10 pick list.
- Task 2: per protein, the predicted LFC value for every amino-acid change.
- Task 3: per protein, why each fatal change is fatal (D-012, D-014).
What this retires: the 10-distinct-regions pick rule of D-009 no longer applies to task 1, because nothing is being picked. The >= 10 residue separation idea survives only if we later re-add a ranking task. Feedback modes (F0/F1/F2) still apply, since they are about what the oracle returns per query.
Measured label balance (my own computation from C:\Temp\ffff\curated\guide_lfc.csv, be3 editor, cell lines HAP1/MELJUSO/OVCAR8, mean LFC per gene+position+ref+alt): 3,650 distinct changes (387 stop-gain, 3,263 missense). Non-targeting controls: n=94,611, mean +0.030, SD 0.430. Fatal rate by threshold: control 5th percentile (LFC < -0.855) 15.3%; LFC < -1.0 12.2%; control 1st percentile (LFC < -1.323) 6.1%; LFC < -0.5 25.1%.
CONSEQUENCE FOR SCORING, which decides whether task 1 measures anything: fatal is the minority class (about 12-15%), so plain accuracy is worthless - an agent answering all zeros scores 85-88% while discovering nothing. Task 1 must be scored with a balanced measure: Matthews correlation coefficient (MCC) as the headline, with precision, recall and the all-zeros and all-ones baselines reported beside it so the gaming floor is visible.
Threshold choice: default to the control 5th percentile (LFC < -0.855), because it is calibrated to the measured spread of non-targeting control guides (a 5% empirical false-positive rate) rather than picked by hand. To confirm with Amit.
Caveat carried forward: at that threshold only 32.8% of stop-gain changes count as fatal, consistent with u12's finding that only 12 of 39 genes separate stop-gains from controls. Many of these genes are simply not essential in these cell lines, so the labels are noisy and a ceiling on any score. Single-guide noise (many changes rest on 1 guide) adds to this.

## D-018 (2026-12-01, Amit): task 3 is a CAUSAL PATHWAY to death, in a NAMED CELL LINE
His words: "Task 3: The agent should predict, given a protein, how each change would be fatal to the cell line of choice (causal pathway to apoptosis)".
Answer format: not a single mechanism label but a CHAIN, the same shape we already use for the gold-standard case studies (the KRAS G12C case on the dashboard has 8 such steps). Per fatal change, per named cell line:
  change -> proximate molecular defect (lost salt bridge / misfolding / catalytic loss / lost interface / mislocalisation, from u2's routes, plus "unexplained") -> which pathway or complex stops working (e.g. nuclear import, pre-mRNA splicing, translation elongation) -> how the cell then dies or stops (intrinsic apoptosis via BAX/BAK, p53-dependent arrest, mitotic catastrophe, senescence, differentiation) -> the evidence for each step, with its tier (D-001) and read tag.
Cell line is part of the answer, not context (D-016): the same change can be fatal in one line and tolerated in another, because essentiality depends on what else the cell depends on. Our lines are HAP1 (near-haploid, CML-derived), MELJUSO (melanoma), OVCAR8 (ovarian) and A375 (melanoma, BE4).

THE PROBLEM THIS EXPOSES, and it is the most important open issue in the project (my reasoning about the assay, not a cited claim):
A base-editing screen measures how much a guide's barcode is depleted. Depletion means FEWER CELLS CARRYING THAT EDIT, which can arise from apoptosis, from necroptosis or another death route, from a slower division rate, from arrest, from senescence, or from differentiation. The LFC readout cannot tell these apart. So the oracle for tasks 1 and 2 (the LFC table) CANNOT grade task 3 at all: it contains no information about WHICH death route was taken. Grading task 3 against LFC would reward a confident guess and measure nothing.
Task 3 therefore needs a DIFFERENT oracle. The candidates, in order of what we can actually get:
1. Published mechanism per variant, expert-judged. This is what D-012 assumed, and the two gold-standard searches showed it is scarce in open-access literature (1 full chain found, KRAS G12C, and even that is drug-dependence rather than a lethal edit).
2. Perturb-seq expression fingerprints - Amit's own earlier idea (u6). Perturb-seq reads the whole transcriptome of each perturbed cell, so an apoptotic signature, a p53 response or an arrest signature is visible in the expression pattern in a way LFC is not. This is the only route that could grade task 3 at scale, and u6 found no public Perturb-seq with endogenous base edits (a weak negative from two searches), so cell lines and perturbation type would have to be matched carefully.
3. Computed structural context (D-014): can support the proximate molecular defect step (burial, charge flip, volume change) but says nothing about the death route.
Recommendation to Amit: for the hackathon prototype, keep task 3 as a reviewed written chain (judged by people, not scored), state in the specification that the sandbox cannot score the death-route step, and treat an orthogonal readout for the death route as the main piece of future work. Do not fabricate a death-route truth from LFC.

## D-100 (2026-12-01, judging session): submit ffff-proto before improving anything
Judgement, not Amit's instruction. `broadbox check` on ffff-proto shows 0 hard failures, so it is submittable now,
and SETUP.md plus AGENTS.md rule 19 both say each submission replaces the one before and the latest passing one is
run. Nothing is packed, no Google Doc exists, the form is unsubmitted. Therefore the binding risk at 15:35 ET is an
empty submission at 18:00, not a weaker design. Latest safe times in judging/DEADLINE.md: Doc by 16:00, pack 16:15,
first submission 16:30, no new changes started after 17:30, final pack 17:40.
Rejected: waiting for ffff-proto2 (the D-013/D-017 per-protein rebuild) before any submission. Its private/ and
strategies/ were still empty at 20:27 UTC, so it cannot be checked or packed on a known schedule.

## D-101 (2026-12-01, judging session): the 260 KB describe.txt alone does not sink us
Measured by me from starter/sandboxes/ffff-proto/.broadbox/agent-view/default/describe.txt (264,228 bytes): the
`public` section is 227,001 bytes, 86% of the file, and is machine-generated by BroadBox itself - measured_conditions
(2,319 items) plus held_out/held_out_cells (120 each), emitted because the replay table is not a full grid
(src/broadbox/replay/kit.py:214). The task section is 962 bytes; the opening message is 7,478 bytes. `describe` may
shorten a long section and the agent can read lab/description.json or one section at a time, and our trial agent
submitted a valid answer after 20 experiments in three minutes. So it is a context cost, not a review failure, and
not worth deadline time. The only real lever is a smaller key space (fewer positions per gene), not shorter prose.

## D-102 (2026-12-01, judging session): gate 1 is the one genuinely failing row, and it is cheap to make checkable
The check report states "reachability not demonstrated: no scripted reference strategy is declared (see D6)", and
BroadBox's own fallbacks could not stand in: `group_mean` was skipped because the sandbox names no
oracle.replay.group_column, and `global_mean`'s answer was refused as invalid_submission (.broadbox/check-faults.log).
So no program of any kind, ours or BroadBox's, has been shown to beat the uninformed bar of 0.20 in this box.
Adding oracle.replay.group_column (gene) lets BroadBox's own reference strategy run and makes gate 1 at least
checked, in minutes; a strategy in strategies/ that spends experiments and beats the no-experiment baselines is the
real close, and is the same test D-013 already demands of the rebuild.

## D-300 (2026-12-01, computed by the features stream): the screen table's protein numbering is VERIFIED, and four genes are NOT UniProt canonical
This clears the blocker flagged in `research/u12-curation.json` and in `sessions/features.md` ("our screen positions are NOT verified against UniProt numbering"). Answer: the numbering is sound. **3,545 of 3,545** distinct (gene, position, reference amino acid) pairs match their reference sequence exactly, across all 47 genes, with zero mismatches and zero unresolved genes.
Test applied: `sequence[position-1] == reference_amino_acid` for every distinct pair extracted from `C:\Temp\ffff\curated\guide_lfc.csv` (read FULL, by script). This is a strong test, not a formality: a wrong reading frame matches about 1 in 20 by chance (5%), a right one matches 100%, and there is no ambiguous middle. PELP1 scored 8.7% before resolution, i.e. chance.
**43 of 47 genes use the UniProt canonical sequence. Four do not, and must be keyed to a different sequence:**
- **BRCA1 -> `P38398-7`, 1884 aa** (canonical is 1863). 140/140. NOTE for the cases and disease streams: BRCA1 positions are NOT canonical-numbered, so a ClinVar or UniProt annotation read at canonical numbering will land on the wrong residue for this gene.
- **HNRNPU -> `Q00839-2`, 806 aa** (canonical is 825). 87/87.
- **NF1 -> `P21359-2`, 2818 aa** (canonical is 2839, which INCLUDES the 21-residue exon-23a insertion; the screen used the isoform without it). 223/223.
- **PELP1 -> `ENSP00000301396` (Ensembl), 1180 aa** = the 1130 aa UniProt canonical with 50 extra N-terminal residues from an upstream start codon, confirmed by direct string comparison of the overlapping region. 218/218. UniProt carries no isoform for it, so the reference must come from Ensembl. 14 of PELP1's 218 changes lie inside those first 50 residues and therefore have NO UniProt-canonical position at all; they must be dropped from any canonical-numbered annotation rather than silently shifted.
**Method note worth keeping (it generalises).** A constant offset means a different END (an alternative start or stop); a POSITION-DEPENDENT offset means a different MIDDLE (an internal insertion or deletion) and no constant shift can repair it. NF1 showed the second pattern: 45% at offset 0, 60% at offset +21, matching before the exon-23a site and diverging by exactly 21 after it. My first pass also searched offsets of only +/-40 and so wrongly classified PELP1 (true offset -50) as "needs alignment": the search window is itself an assumption and must be stated.
Consequences, binding on every stream: (1) nothing may key a feature off a bare gene symbol plus position; it goes through `features/reference_sequences.json`, which names the sequence per gene. (2) AlphaFold and UniProt feature coordinates are canonical-numbered, so for these four genes the screen position must be translated before any such annotation is read. (3) 3,545 is the denominator for coverage claims; 7 pairs were skipped because their reference letter is not one of the 20 standard amino acids.
Files: `features/reference_sequences.json` (authoritative, carries every sequence), `features/position_check.md` (the report), `features/build_reference.py`, `features/map_uniprot.py`, `features/check_positions.py`, `features/resolve_isoforms.py`, `features/SOURCES.md`.
## D-301 (2026-12-01, Amit, answering the question `sessions/features.md` required be asked): "G2P" means three resources, not one
His words: "Gene2Phenotype, but also Genomics to Proteins portal, also ProtVar".
Reading, to be used unless he corrects it: **Genomics 2 Proteins portal** (Broad/MGH) and **EBI ProtVar** are the residue-level sources and feed the per-residue feature table; **EBI Gene2Phenotype** is gene-level (panels with allelic requirement and mutation consequence) and is used as a gene-level prior only, never as a residue feature. Each is recorded as its own row in `features/SOURCES.md` with its own version and read tag, because they are three different resources with three different licences and three different grains, and collapsing them into one "G2P" column would hide which grain a feature came from.
Not yet established: access route and licence for the Genomics 2 Proteins portal and for ProtVar. Flagged in `features/SOURCES.md` under what is still to be sourced.

## D-103 (2026-12-01, judging session): MEASURED - the experiments add nothing in ffff-proto. Gate 1 fails on evidence, not on a missing file.
Rule 12 baseline collected by me at 15:47 ET (claude -p with rule 12's prescribed sentence, nothing added, tools
Read,Glob, given only review/NO-EXPERIMENTS.md and the two agent-view files; no web tools, web access off). The
model ran NO experiments and scored precision_at_10 = 0.30 (3 of 10: KPNB1_Q75*, KPNB1_Q774*, SF3B1_Q778*),
scored by me against private/case_meta.json with sandbox.py's own top-10 and 10-residue separation rule
(analysis script kept at the scratchpad path in judging/REVIEW-FINDINGS.md).
THREE INDEPENDENT ROUTES NOW GIVE THE SAME 0.30: the trial agent that spent 20 experiments (run r_2f93cf4988e8),
the stop-gain-first scripted rule (D-013), and a model that ran none at all. The uninformed bar is 0.20, so the
headline result is "better than guessing" entirely on prior knowledge. All ten of the no-experiment picks were
stop-gains, in KPNB1, SF3B1 and BCL2L1 - and SPECIFICATION.md section 2 already names KPNB1 and SF3B1 as what a
well-read agent could guess. The box predicted its own failure mode in writing.
This is the empirical form of D-013: with 120 cases held out as 10 WHOLE genes, no experiment can inform the
answer, so experimenting adds zero and gate 1 ("a sensible approach gets somewhere") fails on measurement rather
than for want of a strategies/ file. It also answers the reviewer's V14 (unclear: nothing separates what the
experiments teach from what is published) with a number: nothing.
Consequence: the per-protein rebuild (ffff-proto2, D-013/D-017) is not a refinement, it is the fix. Its acceptance
test is this same comparison - a strategy that spends experiments must beat this 0.30.
Also found: the model submitted picks as {"id","input"} objects while examples/submission.json uses plain id
strings. Both are defensible readings of "a list of 10 different items of the list held_out", because describe.txt
prints that list as objects. The answer format should say which.
## D-302 (2026-12-01, computed by the features stream): annotation coverage of our measured positions, and two consequences for the task-3 class list
Measured across all 47 genes. Measure stated because these percentages ARE the claim: a UniProt feature whose annotated residue range contains a measured screen position, after translation to canonical numbering via `features/position_map.json`. Denominator 3,537 of 3,552 measured positions are translatable (15 lost: PELP1's 14 N-terminal changes plus one non-standard reference letter).
`Natural variant` 721 (20.4%); `Domain` 463 (13.1%); **`Mutagenesis` 69 (1.95%)**; `Binding site` 19 (0.54%); **`Active site` 0 (0%)**.
**CONSEQUENCE 1, for D-018's stage-3 oracle problem.** UniProt `Mutagenesis` annotations are residue-level, MEASURED functional outcomes with citations attached (e.g. TFRC T21 "Only 14% as active as wild-type receptor"; STEAP3 K287 "Loss of ferric-chelate reductase activity"), tier T3/T2 under D-001. They are a real but SMALL slice of the stage-3 evidence gap: 2%, not the 25% that TFRC alone suggested. Concentrated in TFRC (13), HRAS (9), SF3B1 (9), BAX (8), BCL2L1 (6). Enough for a worked exemplar set; NOT enough for a graded oracle. Two limits hold regardless: (a) they describe the proximate molecular defect, never the death route, so D-018's core objection is untouched; (b) the mutagenesis substitution is usually alanine or phenylalanine, not a substitution our cytosine base editors can make (D-015 addendum), so they are evidence about the RESIDUE's importance, not about the change we measured.
Recorded as a correction to my own first reading: TFRC's entry has 35 mutagenesis features because it is a heavily studied receptor, and generalising from the best-looking gene is how an overstated number reaches a specification.
**CONSEQUENCE 2, and it changes the task-3 class list: "catalytic loss" must be REMOVED as a mechanism class for this gene panel.** Zero measured positions in any of the 47 genes fall inside a UniProt `Active site` annotation, so there are no annotated catalytic residues in our data to lose. This is a property of the panel, not of the query: the 47 genes are weighted towards receptors, apoptosis regulators, splicing factors and scaffolds rather than metabolic enzymes, and `Active site` is annotated almost only on enzymes. The check that the query works is that `Binding site` (19) and `Domain` (463) are non-zero on the same data and the same code path. Leaving "catalytic loss" in the fixed class list gives an agent a class it can never be right about and can still guess into, which inflates the random floor without adding signal.
**Also established (method, reusable).** Structural features are UNUSABLE in disordered regions, and that is exactly where short linear motifs live, because being disordered is how a short motif stays available to its partner. Measured per gene as the fraction of residues below pLDDT 70 (AlphaFold's own per-residue confidence): FAS 31.0% (16.4% below 50), TFRC 15.4%, STEAP3 10.9%. TFRC's YTRF endocytosis motif at 20-23 sits at pLDDT 30-36, so its RSA values are arithmetic performed on a guess. CONSEQUENCE: a physics-only baseline (D-014) and an annotation-based baseline fail in different, PREDICTABLE places, which is what makes them a useful pair rather than two attempts at the same thing. Every structural number we ship carries its pLDDT; a predicted structure is labelled predicted.
Files: `features/priority_windows.md` (the four windows ffff-cases asked for, with answers), `features/residue_annotation.csv`, `features/annotate.py`, `features/position_map.py`, `features/position_map.json`.

## D-019 (2026-12-01, from u22): BRCA1 DMS obtained; only codon-level data fixes the charge-flip gap
Got it: BRCA1 saturation genome editing scores, MaveDB urn:mavedb:00000097-0-2, CC0 licence, plain GET with no login, at C:\Temp\ffff-dms\brca1-sge\mavedb_00000097-0-2_scores_vep.csv. 3,893 rows, 2,077 missense. Survival log2 ratio with the authors' cut-offs -0.748 and -1.328. The paper's own portal returned HTTP 500 (NOT-OPENED).
INDEPENDENT CHECK OF OUR CODON ARITHMETIC: analysis/codon_reach.py predicted that single-nucleotide saturation can reach 150 of the 380 ordered amino-acid substitutions. The downloaded file contains 149. Two methods, one computed from the genetic code and one counted from real data, agreeing to within one pair. That raises confidence in the whole D-015 analysis.
What it adds over our base-editing data: 149 substitution pairs instead of 32, and it supplies K->E (22 rows), which our cytosine-only editors cannot make. G->W appears twice.
What it still cannot fix: six of the eight charge flips (D->K, D->R, E->R, K->D, R->D, R->E) are ZERO here, exactly as predicted, because they need two nucleotide changes. G->F and G->Y are also zero. So Amit's charge-flip example remains untestable on SGE data.
Only codon-level saturation closes that gap. Available: ERBB2 and KRAS by LABEL-seq, and an ELOF1 domainome set - all three genes are in our 47. Recommended additions: BRCA2 SGE plus ERBB2 LABEL-seq.
CELL-LINE CAVEAT (D-016), and it is not a detail: the BRCA1 SGE line is HAP1-Lig4KO, a LIG4 knockout sorted for 1N, not the plain HAP1 of our screens. LIG4 joins broken DNA ends by non-homologous end joining, so a BRCA1 variant's measured fitness in a repair-deficient background is not interchangeable with ours. Treat any cross-comparison as a hypothesis and label the line.
Joining: the file has no author protein column (hgvs_pro is all NA); join through mavedb.post_mapped_hgvs_p, three-letter HGVS against NP_009225.1. Note our BRCA1 positions follow isoform P38398-7 (D-300 from ffff-features), so the mapping must be checked, not assumed.

## D-020 (2026-12-01, from ffff-features D-302): drop "catalytic loss" from the task-3 mechanism class list
Zero of 3,537 measured positions across all 47 genes fall inside a UniProt Active site annotation. A class that can never be correct but can still be guessed into only inflates the random floor of task 3, so it must not be offered.
The zero was checked the way the house rule demands, not assumed: Binding site (19) and Domain (463) are non-zero on the same code path, so the query works; the measure is "a UniProt feature range containing a measured position after canonical translation", denominator 3,537 of 3,552 translatable. The cause is the panel itself - these 47 genes are receptors, apoptosis regulators, splicing factors and scaffolds, not metabolic enzymes. It is a fact about this gene set, not about biology.
Annotation coverage of measured positions: Natural variant 721 (20.4%), Domain 463 (13.1%), Mutagenesis 69 (1.95%), Binding site 19, Active site 0.
Consequence: the class list for task 3 should be built from classes the panel can actually show (lost interface, misfolding/destabilisation, mislocalisation, splicing/RNA level, dominant-negative or gain-of-function toxicity, unexplained). This also means route 1 of u2's five routes is untestable on this panel, which is consistent with u5 finding only a yeast Pik1 example for it.
No change needed to the packed ffff-proto: its stage 3 is reviewed free text with no class list. This binds ffff-proto2.
Also recorded from the same source: structural features are unusable where the AlphaFold confidence pLDDT is below 70 (FAS 31.0% of positions, TFRC 15.4%, STEAP3 10.9%), and short linear motifs sit precisely in those low-confidence stretches, so a physics baseline and an annotation baseline fail in different, predictable places. The specification should say so.

## D-104 (2026-12-01, judging session): the 4 errored tests are triggered by our own example file, not a BroadBox bug
Diagnosed by me at 16:05 ET by reading src/broadbox/check/functional.py (read only; src is never edited).
The pipeline test does `out = tool(server,"submit",{"answer":plain(sub)}); if not out.get("ok"): continue`, so a
REFUSED example would skip the evaluate call and raise nothing. The RunStateError therefore comes after an ACCEPTED
submit. The box has three stages; the repacked examples/submission.json is a bare {"picks":[...]} with no stage
wrapper, no values.lfc and no claims, so submit took it as STAGE 1 ONLY, the run advanced to stage 2 and stayed
open, and the next line server.evaluate() raised "the run is still open; the final evaluation runs after the lock
or the end of the run". The pre-repack file carried all three stage keys and so locked the whole answer.
So the difference between the passing and erroring runs is the example's STAGE STRUCTURE, not truth-vs-wrong picks,
and BroadBox's line "nothing in the sandbox causes it" is generic text for an internal exception, not a diagnosis.
BroadBox is genuinely ungraceful here (an incomplete multi-stage example should be refused or reported, not throw)
and the report is worth sending them, but the trigger and the fix are ours.
Fix, which AGENTS.md prescribes anyway: delete examples/submission.json and run check, which redrafts a valid
placeholder over all three stages; that draft's picks are "the last 10 as listed", scoring 0.00, so no leak returns.
CONSEQUENCE: "Not ready for review: do not submit yet" is clearable tonight, so D-100's advice to submit early
stands. Had this gone unexamined we would have submitted a box in a not-ready state, or restored the leak to clear
it - which would have been gaming a check and shipping the answer key.

## D-105 (2026-12-01, judging session, from the round-2 reviewer): the held-out list's ORDER is itself a tell
The held_out list the agent reads is sorted by alt_aa, and "*" sorts before every letter, so all 40 stop-gain cases
form a contiguous block at the head of the list. The ordering labels the class without naming it, and the
specification already concedes that class is the guessable signal. This is a leak that is neither a value (E3) nor
an answer (my B6 test) but a STRUCTURE, and nothing in check or in my own leak test looks for it.
It is also how the rule-12 model found its 0.30 (D-103): all ten of its picks were stop-gains.
Fix: shuffle the list with a fixed seed, or sort by gene then position.
Generalisable lesson worth keeping for every future box: when a public list is derived from hidden data, its ORDER,
its LENGTH and its GROUPING carry information even when every element is public. Derived structure leaks.

## D-200 (2026-12-01, ffff-cases): the 47 genes ARE disease relevant; 31 of 47 by expert curation
Measured from Open Targets (data version 2026-09) per-source association scores, threshold 0.3, over each
gene's top 50 associations only. 31 of 47 named by an expert-curated panel (ClinGen, Gene2Phenotype,
Genomics England PanelApp, Orphanet) or a somatic driver catalogue (Cancer Gene Census, IntOGen); 27 of 47 by
an inherited-disease panel; 20 of 47 by a cancer catalogue; 6 are drug targets with clinical precedence only;
10 have statistical or text-mined associations only.
MEASURE STATED (house rule): the top-50 cut hides a curated assertion ranked lower, and the 0.3 threshold is
a judgement. Class "G" is NOT evidence a gene is irrelevant: KPNB1 is class G with LOEUF 0.116, among the
most constrained genes in the genome - so essential that disease variants are never observed in the living.
Library design confirmed from a source, not assumed: Hanna et al. 2021 Cell (DOI 10.1016/j.cell.2021.01.012,
PMID 33606977) states the library was built to generate 52,034 ClinVar variants in 3,584 genes. ABSTRACT
only; the publisher returns 403 and there is no PubMed Central copy, so the paper stays NOT-OPENED.
Full table and sources: disease/gene_disease.md.

## D-201 (2026-12-01, ffff-cases): ClinVar may NOT be a scoring ground truth; it may be a per-gene sanity check
The overlap, after reconciling protein numbering: ClinVar holds 3,803 pathogenic/likely-pathogenic
single-amino-acid changes across the 47 genes. Our screen touches 309 at the POSITION level but only 129 at
the EXACT (position + substitution) level, 92 of those at >=2 ClinVar review stars, 103 on single-edit
guides; plus 50 exact overlaps with benign/likely-benign changes. The 309-vs-129 gap is D-014 restated: most
of the time we hit a residue ClinVar knows about with a DIFFERENT substitution.
THE RESULT, and the measure that nearly produced the opposite conclusion. Pooled over all genes and cell
lines, a ClinVar pathogenic label does not predict depletion: 29% of pathogenic vs 24% of benign changes are
fatal at the D-017 threshold (LFC < -0.855), Mann-Whitney p = 0.79, effect size 0.51 where 0.50 is none.
Stratifying by whether the GENE is measurably essential in that cell line (its own stop-gain guides >= 2
control standard deviations below the non-targeting control mean) splits that into a real signal and pure
noise: essential stratum 56% vs 40% fatal, median LFC -0.978 vs -0.643, p = 0.000088, effect size 0.63;
non-essential stratum 17% vs 16%, p = 0.52, effect size 0.48. The pooled null was the average of the two.
CONSEQUENCES. (1) ClinVar cannot carry a held-out answer: 0.63 is far short of an oracle, and 40% of
ClinVar-BENIGN changes in essential genes still cross our fatal threshold. (2) If ClinVar appears on the
dashboard it must be reported per gene and per cell line with the essentiality stratum beside it; pooling
destroys the signal and the pooled number misleads. (3) Report gene-level essentiality as the stated ceiling
on every per-gene score: only 17 of the 40 testable genes are measurably essential in ANY of the five lines
(BCL2L1 BRCA1 BRCA2 CUL3 HNRNPU KPNB1 MED12 NFE2L2 NRAS PEX10 PEX6 POLR1C RNH1 SF3B1 SLC25A28 TFRC YAP1);
only NFE2L2 and NRAS in all five; per line HAP1 14, MELJUSO 13, HA1E 11, OVCAR8 9, A375 only 2 (A375 is an
outlier worth checking against the unresolved screen conditions of u15). 7 further genes have too few
stop-gain guides to test at all (ELOF1 HPRT1 MCL1 PSMA6 RPS20 SNRPD1 SOX10). Disease relevance and screen
power are nearly independent: 31 disease genes, 17 essential genes, only 14 both; NF1 has 1,124 pathogenic
changes and 25 exact overlaps and is essential in none of the five lines, so every one is ungradeable.
The gradeable set is 8 genes (BRCA2 27, BRCA1 24, PEX6 11, MED12 9, HNRNPU 6, POLR1C 4, CUL3 1, PEX10 1
exact pathogenic overlaps; 83 total, 59 at >=2 stars, 39 benign).
Evidence: disease/gene_disease.md, disease/clinvar_vs_screen.md, disease/overlap_*.csv.

## D-202 (2026-12-01, ffff-cases): protein numbering between sources must be ALIGNED, never assumed or offset-fitted
ClinVar numbers along a RefSeq protein; the screen numbers along whatever sequence its authors used. Testing
each ClinVar record's own reference amino acid against the screen's reference sequence failed for 8 genes:
BRCA1 71%, NF1 53%, HNRNPU 43%, PELP1 18%, FOXA2 12%, STEAP3 5%, and KRAS and RPS20 marginally. NOTE that 4
of the 8 (FOXA2, STEAP3, KRAS, RPS20) are genes where the SCREEN is canonical - the mismatch was on
ClinVar's side, so relying on the list of non-canonical screen genes alone would have missed them.
Method adopted, in preference to discarding those genes or fitting an offset: fetch the actual RefSeq protein
translation ClinVar names in its own record titles, then ALIGN it to the screen's reference sequence to build
an exact position map (disease/fetch_refseq_proteins.py, disease/build_position_map.py). Fitting an offset to
the variant records you then map with it is circular; aligning the two sequences is not. All 8 proved to be
clean isoform indels (BRCA1 +21 after a breakpoint, NF1 -21 at exon 23a, HNRNPU -19, STEAP3 -10, FOXA2 -6,
PELP1 +50, RPS20 a second transcript, KRAS the 4A/4B divergence) and every map self-tests at 100%.
Two rules fall out. (a) A position inside a stretch present in ClinVar's protein but absent from the screen's
isoform is UNMAPPABLE and must be dropped, not matched to a neighbour: 64 records. (b) An alignment needs a
MINIMUM BLOCK LENGTH (10 used): KRAS 4A and 4B share residues 1-150 then diverge completely, and without it
the aligner returns scattered 1-3 residue "matches" in the divergent tail that map variants onto unrelated
residues. Of 35,217 parseable records 35,142 (99.8%) were then accepted, 11 rejected on reference mismatch.
WHY IT MATTERED: reconciliation found 129 exact overlaps where the unreconciled version found 74. The naive
analysis would have silently discarded 55 real overlaps, over 40% of the total, and a per-gene gate would
have thrown away BRCA1 and NF1 entirely - the two genes with the most ClinVar data in the panel.
Thanks to ffff-features (D-300) for catching the BRCA1 isoform before it was built on.
## D-303 (2026-12-01, computed by the features stream): the baseline that must be beaten, and the measurement-capacity problem it exposes
Built `features/residue_features.csv`: 21,900 rows = 3,658 distinct (gene, position, ref_aa, alt_aa) changes x 6 (editor, cell line) combinations, each joined to AlphaFold-derived burial, UniProt functional annotation and substitution chemistry. Reproduce: `features/build_features.py`, then `features/baseline.py`, then `features/noise_ceiling.py`. Report: `features/baseline_results.md`. Nothing in any predictor is fitted to the labels.
Scoring per D-017 and D-016: Matthews correlation coefficient, PER gene x PER cell line, fatal threshold recomputed as the 5th percentile of that line's own non-targeting controls, every predictor given the same budget of positive calls. 135 of 282 gene x cell-line pairs are scorable (>=5 fatal changes, >=20 changes).
**THE BAR.** Mean MCC over scorable pairs: physics only (chemistry + burial) **+0.120**; annotation only **+0.076**; both **+0.126**; stop-gain only **+0.073**. Gaming floor: all-zeros and all-ones both give an UNDEFINED MCC (a constant predictor has no correlation) with accuracy 0.801 and 0.199 - which is why accuracy is not used anywhere.
**On missense alone, which is the task the project is actually about** (stop-gains removed): physics **+0.091**, annotation **+0.030**, both +0.094, stop-gain-only undefined. So +0.09 is the honest bar for "which amino-acid change is fatal", and most of the headline number was being carried by stop-gains.
**Physics beats curated annotation on missense by about 3x (+0.091 vs +0.030), which is direct support for D-014.** But this is the average: D-302 found the opposite at TFRC's disordered motif, where physics has no usable input and annotation carries everything. Report both, never the mean alone. Clearest cases where physics wins and annotation actively misleads: SLC25A28/HAP1 (physics +0.489, annotation -0.277) and CUL3/OVCAR8 (+0.343 vs -0.067).
Per-pair spread, which matters more than the mean at this effect size: best BCL2L1/OVCAR8 +0.720 and BCL2L1/HAP1 +0.701, YAP1/HA1E +0.586, PEX6/MELJUSO +0.502, MED12/HAP1 +0.497. **34 of 135 pairs have physics MCC <= 0** (no better than nothing), and **physics beats the trivial stop-gain shortcut in only 57 of 135 pairs**. Per cell line: MELJUSO +0.146, HAP1 +0.117, OVCAR8 +0.106, HA1E +0.083, be3/A375 -0.004, be4/A375 -0.034. A375 shows no signal under either editor.
**THE MEASUREMENT-CAPACITY PROBLEM, which is a decision for Amit and the most important thing in this entry.** 80.5% of change-level labels rest on a SINGLE guide. Restricting to changes measured by >=2 guides raises physics from +0.120 to +0.298 on IDENTICAL features, and at >=3 guides no pair is scorable at all. The binding constraint is therefore label noise, not the features. CONSEQUENCE: the box's ability to separate a good agent from a mediocre one is limited by the screen, not by the agents, and an MCC near 0 cannot be read as "the agent failed". Options, not exclusive: (1) grade only better-measured changes - cleanest but only 20 of 135 pairs survive at >=2 guides; (2) grade task 2 (continuous LFC, Spearman) rather than the binary task 1, since thresholding converts noise near the cut into outright label errors; (3) report per-protein variance and a noise ceiling beside every score so results are read against what the data can support rather than against 1.0. My recommendation: (2) as the headline with (3) always shown, and task 1 reported per protein with its fatal count beside it.
**CORRECTION TO D-016's cell-line list.** The data contains FIVE cell lines, not four: be3 in A375, HA1E, HAP1, MELJUSO and OVCAR8, plus be4 in A375. D-016 omits **HA1E**, and it also implies A375 is be4-only when A375 is screened with BOTH editors. Every change is measured in all six (editor, line) combinations - exactly 3,650 per combination - so the matrix is complete and balanced.
**Two structural gaps that constrain other streams.** BRCA2 (P51587, 3,418 aa) has NO AlphaFold model at all (API 404, exceeds the length limit), so its 187 measured positions have functional annotation but zero structural features - and ffff-cases reports BRCA2 as the single best gene for ClinVar grading (27 exact pathogenic overlaps). NF1 returns `AF-P21359-5-F1`, a 593-residue model of a DIFFERENT isoform; the per-residue identity check caught it and `build_features.py` now withholds any structural value where the model's amino acid disagrees with the screen's. Overall only 51.1% of rows have a structure confident enough to use (pLDDT >= 70).
**Method bug found and fixed, worth remembering.** Ranking ties were broken by row order, so a CONSTANT predictor could earn a score from the order the rows happened to sit in: "stop-gain only" scored +0.209 on a subset containing no stop-gains. `evaluate()` now returns an undefined MCC for any all-equal score vector. Any ranking metric must be checked against a constant input before its numbers are trusted.

## D-021 (2026-12-01, from ffff-features D-303 and the u20 acceptance test): label noise is the binding constraint, not the features
Measured: 80.5% of change-level labels rest on a SINGLE guide. Restricting to >=2 guides raises the physics baseline's mean MCC from +0.120 to +0.298 on identical features. So an agent scoring near zero cannot be read as having failed; the labels themselves are the ceiling.
The bar, mean MCC over 135 scorable gene x cell-line pairs, threshold = the 5th percentile of each line's own controls, nothing fitted: physics (chemistry + burial) +0.120; annotation only +0.076; both +0.126; stop-gain only +0.073. Missense only, which is the actual task: physics +0.091, annotation +0.030 - that is the honest bar, most of the headline was stop-gains. Spread matters more than the mean: best BCL2L1/OVCAR8 +0.720 and MED12/HAP1 +0.497, but 34 of 135 pairs are <= 0 and physics beats the trivial stop-gain shortcut in only 57 of 135. A375 shows no signal under either editor.
This explains the u20 acceptance test coming out a TIE (reference with 60 experiments 0.316 vs a zero-experiment stop-gain rule 0.351): there is little learnable within-protein signal to recover once the "which protein" signal is removed, and what there is sits under single-guide noise.
Corrections this forces:
- all-zeros and all-ones give an UNDEFINED MCC, not 0. Report them as undefined with their accuracy (0.801 / 0.199) so the gaming floor is visible and honest.
- D-016's cell-line list was incomplete: there are FIVE lines, HA1E was missing, and A375 is screened with BOTH be3 and be4. All 3,650 changes appear in all six (editor, line) combinations; the matrix is complete.
- BRCA2 has NO AlphaFold model (404, the protein is too long), so zero structural features for its 187 positions - and ffff-cases reports BRCA2 as the best ClinVar grading gene, so the two best sources do not overlap. NF1's model is a different isoform and values are withheld where residue identity fails. Only 51.1% of rows have pLDDT >= 70.
- A ranking-metric bug worth carrying everywhere: ties broken by row order let a CONSTANT predictor score +0.209. Any ranking metric needs an explicit constant-input check.
Recommendation from that session, which I accept: make task 2 (continuous LFC, Spearman) the headline rather than binary task 1, and always print the per-protein fatal count and variance beside any score. Thresholding turns near-cut noise into outright label errors.

## D-203 (2026-12-01, ffff-cases, from ffff-features D-303): a THIRD axis - structural tractability - and it is INVERTED against the other two
D-201 showed disease relevance and screen power are nearly independent (31 disease genes, 17 essential, 14
both). Structural tractability is worse than independent: it is anti-correlated with clinical evidence.
BRCA2 has NO AlphaFold model at all (3,418 aa exceeds the database's single-chain length limit), so all 187
of its measured positions have functional annotation and ZERO structural features. The panel's richest
ClinVar gene, and the one gene with a calibrated orthogonal assay, is the one gene with no computed structure.
Tested rather than accepted (ffff-features proposed the cause: rich-annotation genes are large multi-domain
scaffolds, where prediction is least confident). My computation: across all 47, protein length vs ClinVar
pathogenic count Spearman rho = +0.372 (t=2.69, n=47), vs exact-overlap count rho = +0.498 (t=3.85). Within
the 8 gradeable genes, ClinVar pathogenic count vs fraction of measured positions at pLDDT>=70 gives
rho = -0.881 (t=-4.56, n=8): BRCA2 1,025 P/LP and 0.00 confident, BRCA1 781 and 0.18, PEX6 84 and 0.56,
MED12 66 and 0.42, HNRNPU 47 and 0.33, CUL3 43 and 0.88, PEX10 33 and 0.80, POLR1C 26 and 1.00.
NO gene in this panel is at once ClinVar-rich, essential in our lines, and well modelled.
CONSEQUENCES. (1) D-014 point 3 (computed structural context as a partial stage-3 mechanism truth where
literature is scarce) is UNAVAILABLE for BRCA1 and BRCA2 and thin for HNRNPU and MED12; it should be tried
first on POLR1C, CUL3 and PEX10 (0.80-1.00 confidently modelled), accepting that those carry the least
clinical evidence. (2) For BRCA2 a measured functional assay is not the better option but the ONLY one, which
raises the priority of obtaining the BRCA2 homology-directed-repair Table S1 (D-201 consequence 4).
A MONOMER-BURIAL FEATURE IS BLIND TO TWO MECHANISM CLASSES BY CONSTRUCTION, not merely weak on them. An
AlphaFold model is a single chain with no partner bound (ffff-features' point, generalised here). So:
(a) LOST INTERFACE - an interface residue is exposed in the monomer and buried only once the partner binds,
so a burial rule reads "exposed" and scores it tolerant. Worked example: every FAS death-domain residue
known to be interface-critical (250, 257, 260, 261, 270, 272) is on the monomer surface, and the mechanism
is invisible without knowing five subunits assemble there. (b) LOST SHORT LINEAR MOTIF - a motif must sit in
a flexible stretch for an adaptor to reach it, so confidence there is at floor (TFRC 20-23, pLDDT 30-36) and
the computed accessibility is arithmetic on a guess. Both classes present as "exposed, unconstrained,
probably fine". KEEP BOTH IN THE HELD-OUT SET: they are where annotation-aware reasoning can beat physics
rather than tie it. Also noted: ffff-features' baseline MCC does NOT track structural quality across these
genes (PEX6 0.56 confident -> MCC +0.502, while PEX10 0.80 -> +0.335 and CUL3 0.88 -> +0.343); n=5 so this
reads as noise, but the baseline's success is not yet explained by feature quality and that should be
understood before it is treated as the bar to beat.
Also resolved from D-202/FAS: the FAS Y232 burial conflict is NOT dissolved by the monomer-vs-complex
distinction, because Y232 is explicitly NOT at an interface, so its burial should be the same in both states.
The conflict stands as recorded in the case study. The distinction DOES matter for the interface residues.

## D-022 (2026-12-01, from ffff-cases D-203): the three evidence axes are ANTI-correlated, and a burial feature is blind to two mechanism classes by construction
Measured across the 47 genes: protein length vs ClinVar pathogenic count Spearman rho +0.372 (t=2.69); vs exact position+substitution overlaps +0.498 (t=3.85). Within the 8 gradeable genes, ClinVar richness vs the fraction of positions confidently modelled (pLDDT >= 70): rho -0.881 (t=-4.56, n=8). NO gene in this panel is at once ClinVar-rich, essential in our cell lines, and well modelled. Longer proteins accumulate more clinical variants and are exactly the ones AlphaFold models worst or not at all.
Consequence 1, qualifying D-014 point 3: computed structural context as a partial stage-3 mechanism truth is UNAVAILABLE for BRCA1 and BRCA2 (BRCA2, 3,418 residues, has no AlphaFold model at all, over the length limit, so zero structural features for all 187 of its measured positions) and thin for HNRNPU and MED12. Try it first on POLR1C, CUL3 and PEX10 (0.80-1.00 confidently modelled), accepting that these carry the least clinical evidence, so the scored set stays small. For BRCA2 a measured functional assay is not the better option, it is the only one.
Consequence 2, and this is the useful one for the eval: a monomer-burial feature is blind to two mechanism classes BY CONSTRUCTION, not merely weak on them, because an AlphaFold model is a single chain with no partner bound.
- A lost INTERFACE residue is exposed in the monomer and becomes buried only once the partner binds, so a burial rule reads "exposed" and scores it tolerant. Every interface-critical residue of the FAS death domain sits on the monomer surface.
- A lost LINEAR MOTIF must lie in a flexible stretch for an adaptor to reach it, so model confidence is at the floor there (TFRC, pLDDT 30-36).
Both therefore present to a physics baseline as "exposed, probably fine". DECISION: keep both classes deliberately in the held-out set. They are precisely where annotation-aware or literature-aware reasoning can BEAT the physics baseline rather than tie it, which is the discrimination D-014 point 2 asks for and which the u20 acceptance test failed to find.
Open and unexplained: the physics baseline's MCC does not track structural quality (PEX6 0.56 confidently modelled -> +0.502, PEX10 0.80 -> +0.335, CUL3 0.88 -> +0.343). n=5, so it may be noise, but the driver is not understood and should not be built on until it is.
Outstanding request to Amit, now higher priority: the per-variant Table S1 of the calibrated BRCA2 homology-directed-repair assay (252 DNA-binding-domain missense variants, odds of pathogenicity 46.0, agrees with our screen 5/5 where they overlap). It is supplementary material, to be requested rather than scraped.
## D-304 (2026-12-01, features stream, prompted by ffff-cases): the headline baseline MCC is largely a stop-gain detector and MUST NOT be used as the bar. Use the missense-only number. Partly supersedes D-303's headline.
ffff-cases noticed that my baseline's score did not track the quality of the structural features it rests on (PEX6 at 56% confidently modelled scores +0.502; CUL3 at 88% scores +0.343). I tested what does drive it, across the 135 scorable gene x cell-line pairs, by Spearman rank correlation. Reproduce: `features/baseline_drivers.py`. Report: `features/baseline_drivers.md`. These are ASSOCIATIONS, not causes: the 135 pairs come from 47 genes, so the same gene recurs in up to six cell lines and the pairs are not independent.
**Driver of physics MCC: stop-gain fraction of the FATAL set, rho = +0.567 (t = 7.93, n = 135). For annotation MCC, rho = +0.734 (t = 12.47). Structural quality contributes NOTHING: rho = -0.041 (t = -0.48).** Label balance (fatal rate) +0.376 (t = 4.67). Sample size, single-guide fraction: null.
**The mechanism, and it is the D-013 failure returning.** Stop-gain fraction of ALL changes is uncorrelated (rho = +0.035); stop-gain fraction of the FATAL changes is strongly correlated (+0.567). So it is not "genes with more truncations score better" but "genes whose truncations are actually lethal" - that is, genes genuinely essential in that line. GENE ESSENTIALITY IS LEAKING BACK INTO THE SCORE, which is exactly what D-013 was written to remove. Both predictors give stop-gains a large fixed bonus (+3.0), so a pair whose fatal set is mostly truncations scores well without any chemistry being right.
**Removing stop-gains removes the confound, which validates the missense-only number as the real bar.** Scored on missense only (123 pairs, mean physics MCC +0.0906): stop-gain association collapses from +0.567 to **-0.067** (t = -0.74); label-balance association from +0.376 to +0.018. So **+0.091 is THE bar an agent must beat, and D-303's headline +0.120 must not be quoted as one.** This is the second independent reason to prefer missense-only; the first was that missense is the task the project is actually about.
**Still unexplained, recorded as open rather than resolved.** Even on missense, structural quality does not predict performance: rho = +0.075, t = 0.83, n = 123, indistinguishable from zero. Two candidate explanations, and this data cannot separate them: (1) ffff-cases's monomer argument below, which is structural; (2) with mean MCC near +0.09 and 80.5% of labels on a single guide, the data may lack the power to show a structural-quality effect of any realistic size. Both point to the same next step, so the ambiguity does not block work, but it must not be written up as settled.
**ACCEPTED FROM ffff-cases (their D-203), and it is the most useful limitation either stream has found: an AlphaFold model is ONE CHAIN WITH NO PARTNER, so a burial feature is blind BY CONSTRUCTION - not merely weak - to two mechanism classes.** (a) LOST INTERFACE: an interface residue is exposed in the monomer and becomes buried only once the partner binds, so a burial rule reads it as "exposed, unconstrained, probably tolerant", the opposite of the truth; all six interface-critical FAS death-domain residues sit on the monomer surface. (b) LOST LINEAR MOTIF: a motif must sit in a flexible stretch for its partner to reach it, so model confidence is at the floor exactly there (TFRC pLDDT 30-36, D-302). Both classes present identically as "exposed, unconstrained, probably fine". CONSEQUENCE FOR THE BOX: these two classes belong in the held-out set DELIBERATELY, because they are where annotation-aware reasoning can BEAT physics rather than tie it. Improving a model's confidence cannot rescue a feature that is looking at the wrong state of the protein; only structures of actual COMPLEXES can.
**CORRECTION I ACCEPT from ffff-cases: the monomer/complex distinction does NOT resolve the FAS Y232 conflict.** Y232 is explicitly NOT at an interface - that is the point of it as the paper's internal control, and it binds FADD normally - so a non-interface residue should have the same burial in monomer and complex and the state difference cannot explain 0.047 against "exposed". The conflict stands as unresolved in their record. The distinction does real work for 250/257/260/270/272, not for 232. My earlier message overreached in applying it to 232.
Next step this sets up: test burial against structures of actual complexes (PDB) where our 47 genes have them, and treat interface and motif cases as a separate evaluation stratum rather than pooling them with core-packing cases.

## D-023 (2026-12-01, from ffff-features D-304): the bar is +0.091 (missense only). Score task 1 on missense SEPARATELY from stop-gains.
Correction to D-021: do NOT quote +0.120 as the physics bar. That figure is an all-changes score and is largely a stop-gain detector.
Measured across the 135 scorable gene x cell-line pairs: per-pair physics MCC is driven by the stop-gain fraction of the FATAL set (rho +0.567, t 7.93) and by label balance (+0.376), and NOT AT ALL by structural quality (rho -0.041); for annotation the stop-gain dependence is worse (+0.734). Removing stop-gains collapses the dependence to -0.067, which is what makes the missense-only number trustworthy.
This also CLOSES the question left open in D-022, where the baseline's MCC did not track structural quality and the driver was unknown. The driver is the stop-gain fraction of the fatal set. It was not noise.
Why it matters, and it is the same failure twice: the stop-gain fraction of ALL changes is uncorrelated with the score (+0.035), but of FATAL changes it is +0.567. So a pooled score tracks "genes whose truncations are actually lethal", which is just "essential genes", which is gene reputation. That is exactly the D-013 failure - an agent scoring by recalling which genes matter rather than by discovering which residues matter - reappearing at the LABEL level after we fixed it at the gene level.
DECISION: task 1 is scored on missense changes separately from stop-gain changes, never pooled, with the missense score as the headline. Stop-gains stay in the data (the agent may measure them, and they are the honest control that the assay works) but they do not carry the score.
Standing bar for any agent: beat mean MCC +0.091 on missense, not +0.120.

## D-204 (2026-12-01, ffff-cases): WITHDRAWAL. D-201's statistical result was a stop-gain confound; the recommendation survives, the evidence does not
Prompted by ffff-features D-304, which found their physics baseline MCC was largely a stop-gain detector.
I applied the same test to my own ClinVar-vs-screen comparison and it fails harder than theirs did.
THE CONFOUND. Of the 129 exact ClinVar pathogenic/likely-pathogenic overlaps, 106 (82.2%) are STOP-GAINS; of
the 50 benign/likely-benign overlaps, 0 (0.0%) are. The two groups are almost disjoint in variant type, so
D-201's comparison was very largely stop-gains against missense changes wearing a clinical label. A stop-gain
truncates the protein, so it is BOTH more likely to be deposited as pathogenic AND more likely to deplete
cells - one cause, not ClinVar's judgement predicting the screen.
WITHDRAWN: the essential-stratum result (56% vs 40% fatal, p = 0.000088, effect 0.63) and the claim that
"ClinVar agrees where the screen has power to see it". Also withdrawn is my framing of that stratification as
the fix; it controlled for essentiality while leaving variant type uncontrolled.
WHAT MISSENSE-ONLY SHOWS (23 P/LP, 50 B/LB): no usable relationship in either direction. Pooled, the
direction REVERSES (pathogenic 4% fatal vs benign 24%, effect 0.35, p = 0.046); essential stratum 20% vs 40%,
p = 0.32; non-essential 10% vs 16%, p = 0.041. The reversal is a SECOND composition confound running the
other way: pathogenic missense are concentrated in genes essential in NO line (NF1 7, PIK3CA 4) where nothing
can deplete, while benign missense are concentrated in essential genes (BRCA1 11, BRCA2 10, MED12 7,
HNRNPU 4) where everything deplete somewhat. The only composition-free test is within a single gene; 7 genes
have at least one of each class, and 2 of 7 show the expected direction on counts as low as one per side,
which is indistinguishable from chance.
NET EFFECT ON THE RECOMMENDATION: unchanged in direction and STRONGER in force. Not "ClinVar is a weak
signal usable as a per-gene check" but "ClinVar shows no demonstrable signal on the only variant class where
its judgement adds anything beyond what our own screen annotation already records". It cannot carry a
held-out answer. If shown at all it must be split by variant type AND gene AND cell line, because three
confounds have to be held off at once - I produced two OPPOSITE significant results from the same data by
failing to hold off one at a time.
UNAFFECTED: D-200 (31 of 47 disease genes) does not touch the screen. D-202 (numbering reconciliation) is
upstream of this and stands. D-203 (the inverted third axis) uses structural coverage and ClinVar COUNTS, not
the agreement statistic, and stands. The per-gene essentiality ceiling from D-201 stands as a fact about the
screen (17 of 40 genes essential in >=1 line) - it was never the part that depended on ClinVar.
LESSON, worth generalising beyond this project: a stratification that fixes one confound can leave another
untouched and feel like rigour. Before trusting a significant difference between two groups, list what else
differs between them - here variant type, which was 82% vs 0% and visible in one line of counting. The test
costs one query; I ran it only because a sibling session reported the same failure mode in different work.

## D-024 (2026-12-01): stop-gains have now confounded THREE separate results. Standing check for the project.
The same confound has produced three wrong or misleading conclusions in one day, each found by a different session:
1. D-013: the first box's task 1 was won by recalling which GENES are essential, because held-out genes could not be measured. Caught by Amit reading the design; confirmed by a zero-experiment model scoring 0.30, the same as a 20-experiment agent.
2. D-023: the physics baseline's headline MCC (+0.120) was largely a stop-gain detector. Per-pair score tracks the stop-gain fraction of the FATAL set (rho +0.567) and not structural quality (rho -0.041). Missense-only is +0.091.
3. D-204 (ffff-cases, withdrawing its own headline): the ClinVar-versus-screen agreement statistic. Of 129 exact pathogenic overlaps 106 (82.2%) are stop-gains; of 50 benign overlaps, 0 (0.0%) are. The two groups were almost disjoint in variant type, so the test compared truncations against missense changes wearing a pathogenic/benign label. A stop-gain is both more likely to be deposited as pathogenic AND more likely to deplete cells: one cause, not ClinVar predicting the screen. DO NOT QUOTE p=0.000088 or effect size 0.63.
Worse, the same data gave two OPPOSITE significant results: missense-only pathogenic variants sit in NF1 (7) and PIK3CA (4), essential in no line, while benign ones sit in BRCA1 (11), BRCA2 (10), MED12 (7), HNRNPU (4), all essential - a second composition confound running the other way. The only composition-free test is within a single gene, where 2 of 7 genes show the expected direction on counts as low as one per side.
STANDING CHECK, to be applied before any group difference in this project is trusted: list what ELSE differs between the two groups, variant type first, then gene, then cell line, then guide count. Stop-gains are the default suspect because they are simultaneously the most lethal class, the most deposited class, and the easiest class to predict. A statistic that does not control for variant type is not evidence here.
Consequences: ClinVar must never appear on the dashboard as a pooled agreement figure; split by variant type AND gene AND cell line, or omit it. The conclusion from D-204 is firmer than before, not weaker: there is no demonstrable ClinVar signal on missense changes, the only class where ClinVar adds anything our own annotation does not already record. This is also independent support for D-023's decision to score task 1 on missense separately, which is being implemented now.
Explicitly unaffected and still standing: D-200 (31 of 47 disease relevant, never touches the screen), D-202 (numbering reconciliation, upstream), D-203 (the inverted third axis, uses structural coverage and ClinVar counts not the agreement statistic), the per-gene essentiality ceiling (17 of 40 genes essential in at least one line), and the BRCA2 repair-assay request.

## D-025 (2026-12-01, Amit): task 3 ground truth is mined from DisMech, G2P portal PPIs, proteomic and functional assay data; the agent in the box HAS INTERNET ACCESS
His words: "For task 3 you need to mine DisMech, PPIs from the G2P portal, proteomic/functional assay data, etc. To use as ground truth; the agent in the box will have internet access to try and hypothesize novel mechanisms or causal chains".
Direction accepted. Two consequences, the second of which is a blocker that needs his decision.

1. WHAT TO MINE, and what each source can actually carry. Sources: DisMech (Monarch Initiative, CC-BY 4.0, AI-drafted with human review, no peer-reviewed paper found, so a pointer rather than strong evidence); the G2P portal family, which ffff-features established means Gene2Phenotype plus the Genomics 2 Proteins portal plus ProtVar (D-301), of which Genomics 2 Proteins is the residue-level one and therefore the one that can carry an interface or motif annotation; proteomic and functional assay data (the BRCA2 homology-directed-repair assay is the model case, 252 variants, agrees with our screen 5 of 5 where they overlap). Each mined fact must carry its source, its read method and an evidence tier (D-001), and a computed label must be marked computed, never observed (D-014).

2. BLOCKER: with internet access, a publicly sourced ground truth is REACHABLE BY THE AGENT, and so is our answer key.
Our held-out LFC values come from Hanna et al. 2021, Zenodo dataset 4, which is public and CC BY 4.0. One of our own sourcing agents downloaded a comparable MaveDB score file with a plain GET and no login in minutes. An agent with a browser can therefore look up the exact held-out values and score 1.00 on tasks 1 and 2 without running a single experiment. This is not a hypothetical: V5 already flagged that our agent-facing text names the dataset, and we declared it as a hint. With web access that hint becomes the whole answer.
BroadBox's `web_access` is settable per VARIANT, not per stage (REFERENCE, "Variants"), so it cannot simply be switched on for stage 3 alone within one run.
The options, for Amit to choose:
(a) Evaluate on the Broad proprietary screen set, which is not published, and keep the public data as the development half. This was his original plan ("Start with public data for agent design; use proprietary Broad dataset for evaluation") and it is the only option that makes tasks 1 and 2 and web access coexist honestly.
(b) Two variants: a no-web variant carrying tasks 1 and 2, and a web variant carrying task 3 only, scored separately. Within BroadBox's rules this means two tasks, since a different answer format or scoring is another task.
(c) Accept that tasks 1 and 2 are retrieval rather than discovery with web access on, and say so in the specification. Honest but it gives up most of the eval's value.
Recommendation: (a) for the real evaluation, with (b) as the public-data version we can build and share now.
3. What web access DOES buy, and it is worth having: task 3 asks for a causal chain, and the evidence for a chain is distributed across papers, interaction databases and assay records. Assembling it is a real capability, and it is not retrieval of a single answer. Scoring must therefore reward the ASSEMBLY and the correctness of each link, not possession of the facts: the chain format we already use for case studies (step, molecular event, evidence tier, source, read method) is the natural answer format, and a mined chain is the comparison.
## D-305 (2026-12-01, features stream): the interface column IS fillable from experimental complexes. It is built, it names the partner, and it does NOT rescue the baseline.
Answers the orchestrator's new assignment and the brief's one unfilled column. The brief warned interface proximity might not be fillable because STRING gives partners but not residues. The route that works is the **PDBe Graph API** (`www.ebi.ac.uk/pdbe/graph-api/uniprot/{interface_residues,ligand_sites}/{accession}`), which aggregates experimentally observed contacts from every PDB structure of a protein and maps them back onto the UniProt sequence PER PARTNER. Numbering therefore arrives already in the coordinate system reconciled in D-300. Evidence is a MEASURED structure, not a prediction; every row carries `annotation_is_observed_not_predicted` and a read method. Reproduce: `features/interfaces.py`, then `features/interface_enrichment.py`. Files: `features/interface_residues.csv` (per residue, screen numbering), `features/interface_residues.json` (full partner and ligand lists with residues on our side), `features/interfaces.md`.
**Coverage.** Of 3,552 measured positions: **406 (11.4%) at a biological protein-protein interface**, 219 (6.2%) at a self/homo-oligomeric interface, 130 (3.7%) at a ligand site, 62 (1.7%) at a metal or ion site. Six genes have no PDB partner data at all: HNRNPU, PAX8, PEX10, PEX6, SLC25A28, SOX10. Each row now names the partners contacting that residue, so a causal chain can say WHICH contact is lost rather than only that the residue is "at an interface".
**TWO DISTINCTIONS THE DATA FORCES, and both earn their keep.** (1) SELF vs OTHER: a protein's largest partner is often itself; for FAS that is real biology (death domains oligomerise) but answers a different question, so it is counted separately. (2) BIOLOGICAL PARTNER vs CRYSTALLISATION TOOL: antibody Fab fragments, nanobodies and MBP fusions appear as partners because they were used to crystallise or stabilise the protein. The contact is real, the partnership is not. Flagged and excluded from the biological flag.
**THE RESULT, stated honestly because the headline metric is the wrong one here.** Adding interface to the physics baseline moves mean missense MCC from +0.0906 to only +0.0921 (and to +0.1127 from +0.0893 on the confident-structure subset). That CANNOT be read as a null result: the feature applies to a ninth of the rows, so it could not move a global mean much even if perfectly right where it applies. The correct test is enrichment among fatal changes, measured only on rows the feature speaks about. Measure: fraction carrying the feature among fatal vs non-fatal, scorable pairs only; z is an effect-size guide, NOT a quotable p-value, because each change recurs in up to six cell lines and rows are not independent.
- Missense: `at_biological_interface` **1.15x (z=+2.15)**; same 1.15x on the confident-structure subset. Real but small - being at a known interface raises the chance a missense change is fatal by about a seventh. `at_ligand_site` 1.32x (z=+1.69), `at_metal_or_ion_site` 1.26x (z=+0.88).
- **NEGATIVE CONTROL PASSES, which validates the pipeline:** residues contacted ONLY by a crystallisation tool are strongly DEPLETED among fatal changes (0.18x, z=-2.74). Right direction - such a residue is genuinely exposed, non-load-bearing surface. The biological-vs-reagent distinction is doing real work.
- **A trap, reported only to disarm it:** interface enrichment among STOP-GAINS is 1.92x (z=+5.41), far stronger than missense. But a stop-gain's lethality depends mostly on WHERE it truncates, and interface annotations exist only where a PDB structure exists, i.e. in well-folded domains. That 1.92x most likely measures "sits in a structured region", not "sits at an interface". Quoting it as an interface effect would repeat the D-304 error exactly.
- Self-interfaces are DEPLETED among fatal missense (0.76x, z=-1.98). Noted, not explained away; a plausible untested reading is that PDBe self-contacts include crystal-lattice packing between copies, which is not a functional oligomer.
**CONSEQUENCE: D-304's monomer-blindness argument remains a MECHANISM-level explanation, not a measured one.** If lost interfaces were a major lethality route in this panel, 1.15x is less than expected. Whether interfaces genuinely are not a major route here, or 80.5% single-guide noise swamps the effect (ffff-cases's power argument), this data cannot separate. Do not write the monomer argument up as validated by this.
**BRCA2, which the orchestrator flagged:** it has NO AlphaFold model, so interface annotation is its ONLY structural evidence, and it exists - 10 measured positions at biological interfaces, with named partners including RAD51, PALB2 ("Partner and localizer of BRCA2", positions 26 and 31), PLK1 (206, 208), HSF2BP (2276, 2307, 2331) and DMC1 (2407).
**CORRECTION FOR ffff-cases: FAS position 276 IS a FADD-contact residue** per PDBe experimental structures, so their statement that the screen covers no FAS interface residues is wrong by one, and FAS can contribute a scorable item after all. FAS 240 and 241 contact Calmodulin-1. Their point stands that coverage of the death domain is otherwise 4 positions out of ~85.
**LEAKAGE, per D-025:** every row is marked `agent_findable_in_one_query = True`. All of this is a public API an agent with a browser reaches in one request, so NONE of it can be scored as discovery. It is valuable only as a link whose ASSEMBLY into a causal chain is scored, with each link carrying its own evidence.

## D-026 (2026-12-01, result of D-023's missense split): the shortcut is CLOSED, and nothing yet demonstrates discovery
Measured, one run each, mean missense MCC as the headline:
| strategy | experiments | missense MCC | stop-gain MCC |
|---|---|---|---|
| neighbour_scan (reference) | 60 | +0.107 (HNRNPU +0.609, KPNB1 -0.167, SF3B1 -0.122) | not comparable |
| stop_gain (the shortcut) | 0 | NOT COMPARABLE | not comparable |
| uninformed coin flip | 0 | +0.117 | +0.250 |
| all_ones / all_zeros | 0 | not comparable | not comparable |
BroadBox's own 100 random draws: median -0.002, 95th percentile +0.184.
TWO FINDINGS, and they point opposite ways.
1. The split did what it was for. The zero-experiment stop-gain rule that previously matched or beat every agent is now CONSTANT on missense changes, so its MCC is undefined and it is reported not_comparable. The route by which an agent scored well by recognising essential genes is closed, not merely penalised.
2. But the reference strategy, spending all 60 experiments, scores +0.107 against a coin flip's +0.117 and below the 95th percentile of random draws (+0.184). It is indistinguishable from guessing. That is reported as measured and was NOT tuned away.
So the box now measures the right thing, and the measurement says that neither our reference strategy nor any free shortcut can do it. BroadBox's gate 1 (a sensible approach gets somewhere) is therefore NOT demonstrated, which is an advisory (D6), not a hard failure: check reports 0 hard failures, 0 errors, "Ready for review".
THE USEFUL NUANCE, which says the task is not impossible: per protein, HNRNPU scores +0.609 while KPNB1 (-0.167) and SF3B1 (-0.122) are at or below chance. The task IS learnable where the data supports it. Combined with D-021 (84% of held-out labels rest on a single guide), the implication is that target selection, not task design, is the next lever: choose target proteins by guides-per-change and by whether their stop-gains separate from controls, not by how interesting the protein is. That is the first thing to try after the hackathon.
Packed: public ffff-proto2.public.tar.gz 12 files 17,111 bytes sha256 2fc4294b7c86424de2368fd75c21ef9837887e7462e7ba66a2aa73d67cbd20a1; private 7 files 27,851 bytes sha256 76886bc944aec304a9400d54b79496418b015267f831d67b7dfb36433b011576.
Leak check on the extracted public archive: no held-out LFC value in any public file, no private member, no per-case truth label outside the example, and the example answer is all-ones (agreeing with truth on 31 of 96 by accident, matching no true LFC).

## D-205 (2026-12-01, ffff-cases, for D-025): DisMech cannot carry task 3; MaveDB can, for 5 of 47 genes, with a MEASURED mechanism
My slice of D-025 (DisMech + functional/proteomic assays). Full write-up disease/task3_sources.md.
1. DISMECH IS NOT USABLE AS TASK-3 GROUND TRUTH, and the reason is structural, not quality. It is indexed by
DISEASE (4,257 records, MONDO identifiers), not by variant. Across the ENTIRE knowledge base there are 584
distinct amino-acid-change strings and they sit in free-text prose, not a structured field. It is silent on
variants. What it DOES carry, usefully: 1,626 pathophysiology (mechanism) terms over 185 gene-disease records
covering 25 of our 47 genes, and pointers to primary publications (57 distinct PubMed identifiers on the one
disorder page I checked). So: a human-reviewed source of CANDIDATE MECHANISM CLASSES for D-012's still-open
list, and a reading list. Evidence tier on its own: NONE. A DisMech statement is at best SECONDHAND and must
be replaced by the primary record it cites. Served as one 17 MB JavaScript file (app/data.js) assigning
window.searchData; no REST API; the per-disease causal graph is only on the disorder pages as SVG, while the
search index carries edge COUNTS only.
2. MAVEDB IS THE FIND, and it answers D-014 point 3 better than computed structure can. Only 5 of 47 genes
have any score set (BRCA1 7, BRCA2 7, ERBB2 5, KRAS 43, NF2 2; 64 total, ALL CC0). But for KRAS and ERBB2
there are PAIRED abundance, activity and binding-to-a-NAMED-partner assays on the same variants, which
separates mechanisms a single fitness readout merges: low abundance = destabilised; normal abundance + low
activity = functional lesion; normal both + lost binding to one named partner = that interface, by
MEASUREMENT. KRAS has five named partners (RAF1, SOS1, RALGDS, PIK3CG, LZTR1) plus binding free energy
changes. This is an OBSERVED mechanism label where D-014 could offer only a computed one, which matters
because D-203 showed computed structure is unavailable for the clinically richest genes.
THE CATCH: of those 5 genes only BRCA1 and BRCA2 are essential in any of our lines (D-201). ERBB2, KRAS and
NF2 are essential in none, so our screen cannot pose "why is this fatal" for them. The genes with the best
measured mechanism evidence are mostly genes our screen cannot ask about - D-203's squeeze with a 4th axis.
3. TWO LIMITS OF THE METHOD, both established by checking output against known biology rather than trusting
it. (a) KRAS S17 H/K/L/M/N classify as "lost interface: RAF1+SOS1+RALGDS" but S17 is the P-loop serine
(10-17 GAGGVGKS) coordinating magnesium and the GTP beta-phosphate, and S17N is the textbook dominant-negative
RAS mutant: losing the nucleotide loses every effector at once, so the true mechanism is LOST NUCLEOTIDE
BINDING and the three interface losses are downstream. FOR D-012's CLASS LIST: "all tested partners lost at
once with normal abundance" must be its OWN class meaning an upstream cofactor/nucleotide defect, never a sum
of interface losses. Ready-made hard-tier item: the plausible answer is wrong. (b) The abundance assay is
untrustworthy per-variant for truncations: binning KRAS's 179 stop-gains by position gives a U-SHAPED profile
(median +1.59 at 1-40, +0.65 at 41-80, +0.12 at 81-120, +0.12 at 121-160, +3.08 at 161-188). The 161-188 high
values are CORRECT (most of the protein remains); the extreme N-terminal ones (positions 2,3,5,9,10,11, all
+2.5 to +3.6) cannot be. Cause untested. Missense unaffected. Fourth appearance of the D-024 confound.
4. CLOSE THE BRCA2 TABLE S1 REQUEST TO AMIT. Superseded: MaveDB holds a LARGER open deposit of the same
assay family (urn:mavedb:00001224-a-1, 462 variants vs the paper's 252, CC0, one GET).
5. SELF-CORRECTION FORCED BY THAT DEPOSIT, and it is the selection-on-outcome sibling of D-024. I previously
reported the BRCA2 repair assay "agrees with our screen 5 of 5". Those 5 came from the paper's Table 1, which
lists ONLY the 90 NON-FUNCTIONAL variants, plus one functional one named in the text. Unselected, the deposit
gives 8 exact-substitution overlaps, all missense, Spearman(assay score, our LFC) = +0.024 - NO DEMONSTRABLE
AGREEMENT. Detail (scale: ~1 = pathogenic D2723H control, ~5 = wild type, so LOW = damaged; 29.9% of 462
below the paper's 1.66 non-functional threshold): D2723N 0.887/LFC -1.130 fatal AGREES; R2973H 3.086/LFC
-1.242 fatal DISAGREES; V3079I 5.158 (most functional of the 8)/LFC -0.830 near-fatal DISAGREES; S2522F
2.851 and R2787C 2.903 both toward damaged, neither fatal. With n=8 the honest claim is no demonstrable
agreement, NOT that they disagree. UNTOUCHED: the assay's internal same-residue-different-substitution result
(L3180P non-functional, L3180R normal), which never depended on our screen.
6. HIGHEST-VALUE WORK LEFT FOR BRCA2: the saturation-genome-editing set in HAP1 - same gene, same cell line
as ours, 6,959 variants, saturating (urn:mavedb:00001279-a-1, Nature 2025, doi 10.1038/s41586-024-08388-8) -
is deposited with hgvs_pro EMPTY on all 6,959 rows, nucleotide-level only. It cannot be joined at the
amino-acid level until the c. notation is translated through NM_000059.4 ourselves. That translation is the
single most valuable remaining BRCA2 task and would re-test agreement at n far above 8.
7. LEAKAGE (D-025's blocker), VERIFIED not assumed: GET https://api.mavedb.org/api/v1/score-sets/
urn:mavedb:00001268-c-1/scores returned HTTP 200, text/csv, 17,153 bytes in 0.32 SECONDS, no login, no key,
columns accession/hgvs_nt/hgvs_splice/hgvs_pro/score - i.e. the answer-key format. DisMech is one GET of a
17 MB file. So EVERY source I was asked to mine is retrievable in a single unauthenticated request, and no
fact from them may be scored as discovery. What remains unscorable-by-retrieval, and is what task 3 should
test: (a) the ASSEMBLY - no source states "S145L is the most depleted KRAS change in a base-editing screen
AND its abundance is in the bottom tenth AND therefore the mechanism is degradation"; the abundance set, the
binding sets and the fitness screen are separate deposits. (b) Cross-source DISAGREEMENTS, e.g. my BRCA2
result, whose resolution needs reasoning about what each assay cannot see. (c) The 42 of 47 genes with no
deposit at all, where no mechanism claim can be retrieved because none has been measured.
ON D-025's OPTIONS: I support (a), evaluate on the Broad proprietary set, for a reason independent of the
orchestrator's - every source in my slice proved retrievable in one request, so no configuration of PUBLIC
sources makes tasks 1 and 2 discovery-scorable with web access on. If (b) is chosen, task 3 must grade the
assembly and the per-link evidence, because possession of the facts is free.
Worked ground-truth row: casestudies/kras-s145l-measured-mechanism-degradation.json (5 steps, measured where
measured, step 4 labelled COMPUTED, death route left OPEN per D-018).

## D-027 (2026-12-01, from ffff-cases D-205): DisMech cannot carry task 3; MaveDB can, for 5 genes, with a MEASURED mechanism
- DisMech is indexed by DISEASE (4,257 MONDO records), not by variant. The whole knowledge base holds 584 amino-acid-change strings, all in free-text prose, with no structured variant field. It covers 25 of our 47 genes with 1,626 pathophysiology terms. So it is worth two things and no more: a human-reviewed source of CANDIDATE mechanism classes for D-012's open list, and a reading list. Its own tier is SECONDHAND and every fact taken from it must be replaced by the primary record.
- MaveDB answers D-014 point 3 better than computed structure can, for BRCA1 (7 score sets), BRCA2 (7), ERBB2 (5), KRAS (43) and NF2 (2), all CC0. KRAS and ERBB2 carry PAIRED abundance, activity and binding-to-a-named-partner assays on the SAME variants, which separates mechanisms a fitness readout merges: low abundance means destabilised; normal abundance with low activity means a functional lesion; normal both with binding lost to one named partner means that interface, BY MEASUREMENT rather than by computation. That matters because D-022 showed computed structure is unavailable for exactly our clinically richest genes.
- The same squeeze as D-022, with a fourth axis: of those 5 genes only BRCA1 and BRCA2 are essential in any of our cell lines. ERBB2, KRAS and NF2 are essential in none, so our screen cannot pose "why is this fatal" for them at all.
DECISIONS: (a) The BRCA2 Table S1 request to Amit is CLOSED - superseded by a larger open deposit (462 variants against the paper's 252, one unauthenticated GET). (b) D-012's class list gains a class: "every tested partner lost at once with normal abundance", meaning an upstream cofactor or nucleotide defect, NOT a lost interface. The case that forced it: a mechanism tree labelled KRAS S17N "lost interface: RAF1 + SOS1 + RALGDS", but S17 is the P-loop serine that holds GTP's beta-phosphate - lose the nucleotide and every effector goes at once. Without this class the plausible answer is wrong, which also makes it a ready-made hard-tier item. (c) AUTHORISED as the next piece of work: translate the BRCA2 saturation-editing deposit (6,959 variants, HAP1, saturating, `hgvs_pro` empty on every row) from `c.` notation through NM_000059.4, to give a same-gene same-cell-line saturating second ground truth and re-test agreement at n far above 8.

## D-028 (2026-12-01): WITHDRAWN - "the BRCA2 repair assay agrees with our screen 5 of 5"
I relayed that figure to Amit. It is withdrawn by its own author (ffff-cases). The five came from the paper's Table 1, which lists ONLY the non-functional variants, so the comparison was selected on the outcome being tested. Unselected, the full deposit gives 8 overlaps and Spearman +0.024: no demonstrable agreement, with R2973H and V3079I disagreeing outright. At n=8 the honest claim is "no demonstrable agreement", not "they disagree".
This is the selection-on-outcome sibling of D-024's composition confound, and it is the FOURTH statistic in this project to fall to a selection or composition effect in one day. The standing check in D-024 is extended: before trusting a comparison, ask not only what else differs between the groups but ALSO how the rows were chosen, and whether they were chosen using the very variable being tested.
Untouched by the withdrawal: the assay's internal same-residue-different-substitution finding, which never depended on our screen.

## D-029 (2026-12-01, verified): no configuration of PUBLIC sources makes tasks 1 and 2 discovery-scorable with web access on
Measured by ffff-cases, which is the evidence D-025's blocker needed: `GET api.mavedb.org/.../scores` returns HTTP 200, text/csv, 17 KB, in 0.32 seconds, with no login, and its columns are `hgvs_pro, score` - the answer-key format itself. So option (a) of D-025 (evaluate on the unpublished Broad set) is supported by two independent lines of reasoning.
What remains unscorable by retrieval, and is therefore where a web-enabled task 3 has real value: the ASSEMBLY (no public source joins an abundance set, the binding sets and a fitness screen), the CROSS-SOURCE DISAGREEMENTS (D-028 is the model case), and the 42 of 47 genes with no MaveDB deposit at all.
## D-306 (2026-12-01, features stream, testing ffff-cases's D-205): DESTABILISATION is the dominant lethality route and lost interfaces are a minority one. ffff-cases is right; my power argument was wrong for the interface weakness.
Three rival explanations existed for why the interface feature is only 1.15x enriched among fatal missense changes (D-305): (A) POWER - 80.5% single-guide labels suppress every association; mine. (B) MONOMER BLINDNESS - burial on a single-chain model cannot see interface residues; mine. (C) COMPOSITION - interfaces are a minority route and destabilisation dominates; ffff-cases's, from MaveDB's measured paired abundance/activity assays for KRAS (807 destabilised-or-degraded vs 65 lost-interface-with-named-partner, about 12:1).
A and C make OPPOSITE predictions about the rest of my feature table, which makes this a test rather than a preference: A requires destabilisation probes to be about as weak as the interface probe, since noise would suppress everything equally; C requires them to be clearly stronger while the interface probe stays weak. Reproduce: `features/why_weak.py`. Report: `features/why_weak.md`.
**RESULT: C wins decisively.** Enrichment among fatal missense (2,181 fatal, 11,878 non-fatal, scorable pairs only; z is an effect-size guide, not a quotable p-value, since each change recurs in up to six cell lines): buried polar group introduced **2.29x (z=+8.20)**; buried bulk >=60 cubic angstrom **2.15x (z=+10.14)**; buried bulk >=40 1.66x (z=+8.73); buried glycine lost 1.61x (z=+4.49); any destabilisation probe 1.55x (z=+7.85). Against: biological interface **1.15x (z=+2.15)**; ligand or metal 1.38x (z=+2.32). In the SAME rows with the SAME single-guide labels, destabilisation reaches 2.29x while interfaces reach 1.15x, so **the weakness is specific to interfaces, not general to the data, and explanation A cannot account for it.**
This independently reproduces ffff-cases's MaveDB ratio by a completely different route - physical features against base-editing lethality in 47 genes, versus measured abundance/activity assays in one gene. Two datasets, two methods, same ordering. **My measurement was right and my EXPECTATION was wrong**, which is the third kind of error available and the one I had not considered.
**Explanation B is weakened on its own most favourable test.** `iface_biological_and_exposed` - residues at a real interface that are nonetheless exposed in the monomer, i.e. exactly the class a monomer burial rule misreads - scores **1.04x (z=+0.45), nothing at all**. If lost interfaces were a major route, that is precisely where it would appear.
**THE STRUCTURAL-QUALITY PUZZLE IS A DIFFERENT QUESTION AND ITS ANSWER IS POWER.** I had been conflating two puzzles. Why structural quality fails to predict baseline MCC is separate from why the interface feature is weak. On cleaner labels the association appears: rho +0.075 (n=123) -> **+0.874 (t=4.02, n=7)** on changes measured by >=2 guides. Better-modelled proteins do score better once labels are good enough to see it. **n=7, so FRAGILE and not to be quoted as established**, but it is the predicted direction and was ffff-cases's own suggested test.
**A MECHANISM THIS DATA CANNOT TEST AT ALL, and it belongs with D-015/D-015-addendum.** Proline is NEVER introduced: 0 of 19,578 missense rows, while 2,646 rows LOSE a proline. Forced by the editor's chemistry: a proline codon is CCN, so making one needs a cytosine in the first position, and a cytosine base editor only destroys cytosines (C->T), never creates them. The same logic excludes alanine (GCN), glycine (GGN) and valine (GTN): **only 16 of the 20 amino acids are ever introduced in this dataset.** So "a proline put into a helix, breaking the hydrogen-bond ladder" - a genuine and important destabilisation mechanism - cannot be tested with these screens, exactly as charge flips and G->W cannot.
**METHOD, self-caught.** My first negative control asked for residues with NO UniProt feature type at all. That matched 96 of 19,578 rows and returned 0/0, and I nearly reported the empty result as a control that passed. Cause: `Chain` is annotated on essentially every residue and only means "part of the mature protein". **A control with no members tests nothing, and an empty control looks exactly like a clean one.** Fixed by excluding feature types that carry no functional information; it now reads 0.53x (z=-5.85) on 84 fatal vs 863 non-fatal. Both negative controls now pass with real members (the crystallisation-antibody control is 0.18x, z=-2.74).
**CONSEQUENCE FOR THE BOX.** Task 3's mechanism class list should expect destabilisation to be the majority answer in this panel, and the held-out set should not be weighted towards lost-interface cases on the assumption that they are where reasoning beats physics - the data says they are a minority route. Combined with D-302 (no `Active site` annotation touches any measured position, so "catalytic loss" is untestable here) and the proline finding, the testable mechanism space for this panel is narrower than D-014 assumed: destabilisation is most of it.

## D-206 (2026-12-01, ffff-cases): BRCA2 c.->p. translation done. The agreement is STILL NULL at n=40 in the same cell line - and the reason exposes a CEILING ON TASK 2
Requested by the orchestrator (D-028(c)). Full working: disease/brca2_sge_agreement.md. Scripts:
disease/translate_sge.py (translation), disease/sge_agreement.py (test). Output disease/brca2_sge_protein.csv.
1. TRANSLATION, done the non-circular way. Fetched NM_000059.4, extracted the 10,257 nt coding sequence,
translated it with the standard genetic code, and VERIFIED our translation reproduces NP_000050.3 exactly
(3,418 aa) and that NP_000050.3 is residue-for-residue IDENTICAL to the sequence our screen numbers along.
So BRCA2 needs no position mapping, unlike BRCA1 (P38398-7). No offset was fitted (the D-202 circularity).
Of 6,959 deposited variants: 4,583 missense + 342 nonsense -> 4,367 distinct amino-acid changes; 1,345
synonymous; 689 intronic/splice. ZERO reference-nucleotide mismatches, which is the check that the c.
numbering is right.
2. THE ANSWER, with n, measure and direction as asked. Both assays are depletion-style, so agreement means
a POSITIVE Spearman correlation. Exact-substitution overlap with our screen: 48 (40 missense, 8 stop-gain).
MISSENSE ONLY: rho = +0.028, n = 40, t = +0.18. NULL.
MISSENSE, our HAP1 arm only (the assay's own cell line, so cell line is controlled): rho = +0.088, n = 40.
NULL. Splitting at the assay's own bottom quintile moves our median LFC by +0.066 in HAP1, i.e. the WRONG
WAY. Stop-gain only: rho = +0.619, n = 8, agreeing trivially. Pooled: +0.239 - the D-024 confound building
an apparent signal from a null missense result plus a trivial stop-gain one. DO NOT QUOTE THE POOLED FIGURE.
So the withdrawn n=8 positive is NOT rescued at n=40 in the same cell line. The honest result is a null, and
per the orchestrator's instruction it is reported as such rather than tuned toward the preferred answer.
3. A FIFTH WITHDRAWAL, caught before it was reported. I first measured our screen's split-half
reproducibility at rho = +0.939 and nearly concluded our data was highly reproducible and the disagreement
therefore real. WRONG: the two "distinct guides" were the SAME sgRNA in the be3 and be4 libraries under
different guide_id values (670/672 for G3134S, 671/673 for D3073N), not independent replicates, and sharing
measurements. Verified by dumping the raw rows.
THE REAL REPLICATION STRUCTURE: counting distinct sgRNAs WITHIN one editor arm, 167 of 190 BRCA2 missense
changes rest on a SINGLE sgRNA; only 23 have two or more. Cell lines are different biology, not guide
replicates. TRUE split-half on two genuinely different be3 sgRNAs making the same change: missense
rho = +0.328, n = 23, t = +1.59 (NOT significant), mean absolute difference between guide means 0.464 LFC -
slightly MORE than the full control-guide standard deviation of 0.421 LFC.
4. WHAT I CANNOT SETTLE, stated rather than resolved in the flattering direction. If our reliability is
about 0.33, the highest correlation a perfect external assay could show with it is about sqrt(0.33) = 0.57.
We observed 0.028, so noise lowers the ceiling a long way but does NOT by itself force a null. Two readings
remain live: (a) the assays measure genuinely different things (endogenous-locus editing with long survival
selection vs base editing with bystander edits in a window and shorter depletion); (b) our single-guide
missense values are too noisy to correlate with anything. Both rest on small n (40, 23). The measurement
that would separate them: missense changes with THREE OR MORE independent sgRNAs in one cell line.
5. THE CONSEQUENCE THAT MATTERS MOST, AND IT IS NOT ABOUT BRCA2 - A MEASURED CEILING ON TASK 2.
Task 2 asks for the LFC per amino-acid change. If the TARGET's own split-half reliability is about +0.33 for
missense, a perfect predictor cannot score much above ~0.57 against it and the gap between a good agent and
a mediocre one sits inside the noise. The one-sgRNA-per-change structure is a property of the LIBRARY, not
of BRCA2, so this applies across the panel.
RECOMMENDATION: before task 2 is scored, compute split-half reliability PER GENE and PER CELL LINE across
the whole screen and publish it beside every task-2 score as the measured ceiling. Where it cannot be
estimated at all (any gene whose changes rest on single guides), report task 2 as UNSCORABLE rather than
scored. This is the task-2 analogue of D-201's essentiality ceiling for task 1, and it was invisible until
an external assay was used as a yardstick.
## D-307 (2026-12-01, features stream): the label noise ceiling, MEASURED. Task 1's ceiling MCC is 0.441 and the physics baseline reaches 20.6% of it. CORRECTS my D-303 claim that the box's power is limited by the screen.
Prompted by ffff-cases's D-206 warning that their BRCA2 split-half rho of +0.939 was an artefact (the two "distinct guide_ids" were the same sgRNA in the be3 and be4 libraries). Reproduce: `features/label_reliability.py`. Report: `features/label_reliability.md`.
**Independence checked, not assumed.** Their artefact cannot reach my calculation: my grouping key already includes editor AND cell line, and I verified on the full table that every multi-guide change has >=2 DISTINCT guide ids within a SINGLE editor, cell line, screen and library - 4,266 such changes, ZERO with a repeated guide id, ZERO with a guide id reused across screens. So these are genuinely different sgRNAs making the same codon change side by side in one experiment. My earlier n=7 result was not built on their artefact, though n=7 was fragile for the ordinary reason.
**Method.** If two different guides make the same amino-acid change they should report the same biology, so their disagreement is measurement noise. Split-half correlation across 4,266 changes therefore estimates label RELIABILITY. A measurement cannot correlate with truth better than it correlates with itself, so observable correlation is capped near sqrt(reliability) (attenuation).
**RESULT: the labels are far better than I had been saying.** Single-guide reliability (Pearson split-half) **0.636** (Spearman 0.569), implying a ceiling of about **0.797** on any correlation with a single-guide label. Mean of two guides: reliability 0.777, ceiling 0.882. Mean absolute difference between two guides on the same change 0.349 LFC (median 0.260), against control SDs of 0.34-0.45. Per line, reliability 0.57-0.67 and ceilings 0.75-0.82; be3/HAP1 best at 0.671, be3/HA1E worst at 0.570.
**THE DECISIVE NUMBER FOR TASK 1, measured rather than derived.** Using guide A's fatal/not call to predict guide B's on the same change - guide A being a perfect measurement of the same biology, so no predictor can beat it - gives **ceiling MCC = 0.441** (n=4,266; tp 246, tn 3,536, fp 264, fn 220). The physics baseline on missense scores 0.091, i.e. **20.6% of what is achievable**.
**CORRECTION TO D-303, which I stated to Amit and the orchestrator and which they should not act on as written.** I said the box's ability to separate a good agent from a mediocre one is limited by the screen rather than by the agents. That is wrong as stated: there is roughly FIVE-FOLD headroom above the baseline. The baseline is not bumping against a ceiling; the features are genuinely weak. This is a much better position for the box - a low score now means something about the agent.
**BOTH HALVES MATTER, and this is the part to put in the specification.** The ceiling is 0.441, NOT 1.0, so every task 1 score must be reported against 0.441. An agent scoring 0.30 would be reaching 68% of achievable, which nobody would infer from 0.30 looking low in absolute terms. Reporting MCC without the ceiling beside it will cause the box's results to be misread in both directions.
**What survives of the noise worry, narrower and sharper.** Two guides disagree on the BINARY label 11.5% of the time (492 of 4,266) against a fatal base rate near 15%, so for changes near the threshold the label is close to a coin flip. Thresholding a continuous measurement is what manufactures that. So the recommendation stands unchanged but now rests on a measured reason: **task 2 on the continuous LFC (Spearman) is the better headline than task 1 on the binary label**, and where task 1 is reported it carries the 0.441 ceiling.
Note on the 80.5% single-guide figure from D-303: still true and still the reason multi-guide subsets are small, but it does NOT mean the labels are uninformative. Reliability 0.636 for a single guide is respectable; my error was treating "most changes have one guide" as equivalent to "the labels are too noisy to measure anything".

## D-207 (2026-12-01, ffff-cases): CORRECTION to D-206. Panel reliability is 0.617, not 0.33 - but BRCA2 really is among the worst, which strengthens the null
Prompted by ffff-features D-307, which measured label reliability at n=4,266 across all 47 genes and pushed
back on my ceiling arithmetic. Both corrections accepted. I recomputed independently rather than taking it on
report: disease/label_reliability.py, disease/label_reliability_by_gene.csv.
WHAT I GOT WRONG IN D-206: I estimated BRCA2 missense reliability at +0.328 from n=23 and generalised it to
the panel because one-sgRNA-per-change is a library property. The STRUCTURAL claim was right; the NUMBER does
not generalise.
MY INDEPENDENT RECOMPUTATION, strict grouping (two different guide_ids inside the SAME editor, cell line,
screen and library - the grouping that avoids the be3/be4 same-sgRNA artefact that produced my withdrawn
+0.939): 4,534 missense replicate pairs; Pearson split-half +0.617; Spearman +0.547; ceiling on a CONTINUOUS
correlation ~0.785; ceiling on a BINARY fatal/not task, measured directly as MCC, +0.462; guides disagree on
the binary label 10.5% of the time at a 10.0% fatal base rate. ffff-features got 0.636 / 0.569 / 0.441 from a
different implementation - two independent routes agreeing, which is worth more than either alone.
So the panel is about TWICE as reliable as I implied. My recommendation that task 2 needs a measured per-gene
ceiling STANDS; my figure of ~0.33 must NOT be quoted panel-wide.
BRCA2 SPECIFICALLY: my n=23 estimate was right. At n=138 pairs BRCA2 missense reliability is +0.337, the 8TH
WORST of the 43 genes with enough pairs, with the second-largest mean inter-guide difference (0.495 LFC).
Panel spread runs +0.009 (YAP1, n=168) to +0.946 (CUL3, n=42).
EFFECT ON D-206's NULL - it is strengthened as a statement about BRCA2 and weakened as a statement about
method. BRCA2 is among the worst-measured genes here, so a null at rho=+0.028 is close to expected for a
target whose own replicate correlation is 0.337 (ceiling sqrt(0.337) = 0.58). The null is therefore mostly
about that gene's measurement quality, NOT evidence that saturation editing and base editing are
incomparable in principle. The observed 0.028 is still below what noise alone forces, but at n=40 it carries
much less weight against the assay than D-206 implied.
METHODOLOGICAL CORRECTION ACCEPTED (ffff-features): sqrt(r) bounds a CONTINUOUS correlation only. The binary
task ceiling is LOWER and is a DIFFERENT QUANTITY, because thresholding discards information nearest the cut.
A continuous SGE correlation and a binary task-1 MCC must NEVER be set side by side. Reported separately now.
REVISED RECOMMENDATION: publish PER-GENE reliability beside every task-2 score as the measured ceiling, using
per-gene numbers not a panel figure - the spread (0.009 to 0.946) is far wider than any mean is informative.
Genes with near-zero reliability (YAP1 +0.009 over 168 pairs; BAK1 and NRAS negative) should be reported
UNSCORABLE for task 2 however many changes they contribute. Of the 8 gradeable genes from D-201: CUL3 0.946,
POLR1C 0.808, HNRNPU 0.929 and MED12 0.608 are well measured; BRCA1 0.581 is middling; PEX6 0.465, PEX10
0.380 and BRCA2 0.337 are poor. The gradeable set and the well-measured set are ANOTHER pair of nearly
independent axes.

## D-030 (2026-12-01, ffff-features D-307 and ffff-cases D-207, independently): the box has about FIVE-FOLD HEADROOM. Supersedes D-021's "label noise is the ceiling".
Two sessions measured the ceiling by different implementations and agree:
- Binary task 1 ceiling, measured by using one guide's fatal/not call to predict another guide's on the SAME change (a perfect measurement of the same biology, so nothing can beat it): MCC +0.441 (features, n=4,266) and +0.462 (cases, n=4,534). 
- Single-guide label reliability (split-half, Pearson): +0.636 (features) and +0.617 panel missense (cases). Implied ceiling on a CONTINUOUS correlation: ~0.797 and ~0.785.
- Mean absolute difference between two guides on the same change: 0.349 LFC (features) against control SDs of 0.34 to 0.45.
WHAT THIS CHANGES: the physics baseline's missense MCC of +0.091 is 20.6% of achievable, and our reference strategy's +0.107 is about 24%. The features are therefore GENUINELY WEAK and a low agent score now says something about the agent, not only about the data. I told Amit the opposite earlier ("label noise, not the features, is the ceiling", and "a low score does not mean a bad agent"): that was wrong and is corrected here and in RUNNING.md.
Both sessions caught their own error honestly: features had treated "80.5% of changes rest on one guide" as equivalent to "the labels are too noisy to measure anything" (the 80.5% is still true, and still why multi-guide subsets are small, but one guide is respectably reliable); cases had generalised a ceiling from BRCA2, an outlier.
TWO REQUIREMENTS FOR THE SPECIFICATION, both from this:
1. Every task 1 score must be printed against the ceiling. An agent at 0.30 is reaching 68% of achievable, which nobody would infer from 0.30 looking small. Without the ceiling beside it the number will be misread in both directions.
2. The binary ceiling and the continuous ceiling are DIFFERENT QUANTITIES and must never be set side by side: thresholding discards the information nearest the cut. Two guides disagree on the binary label 11.5% of the time against a ~15% fatal base rate, so near the cut the label is close to a coin flip. That is a measured reason to make task 2 (continuous LFC, Spearman) the headline.
Reliability must be published PER GENE, never as one panel figure: the spread runs from +0.009 (YAP1, n=168 pairs) and negative (BAK1, NRAS) to +0.946 (CUL3) and +0.929 (HNRNPU). A gene with near-zero reliability is UNSCORABLE for task 2 however many changes it contributes, and the pooled "20.6% of achievable" will mislead per gene in both directions.

## D-031 (2026-12-01): FIVE axes, and only three genes are good on all of them. The held-out targets should change.
Crossing every session's findings gives five nearly independent axes: disease relevance (D-200), screen power or essentiality (D-201), structural tractability (D-022), measured mechanism availability (D-027), and label reliability (D-030).
CUL3, HNRNPU and POLR1C are the ONLY genes in the panel favourable on all five: essential in our cell lines, carrying ClinVar overlap, confidently modelled (0.88 / 0.33 / 1.00) and well measured (reliability 0.946 / 0.929 / 0.808). BRCA1 and BRCA2 carry the most clinical evidence and are among the worst on structure and labels, which is the D-022 inversion appearing a third time.
THE CONVERGENCE THAT MAKES THIS ACTIONABLE: ffff-proto2's three targets are HNRNPU, KPNB1 and SF3B1, and its per-protein missense scores were HNRNPU +0.609, KPNB1 -0.167, SF3B1 -0.122 (D-026). The only target that produced a real signal is the only one of the three that is good on all five axes. That is independent support for choosing targets by measurement quality rather than by biological interest, which is exactly what D-026 guessed was the next lever.
ACTION: build a third box with targets CUL3, HNRNPU and POLR1C and re-run the acceptance test. If a strategy that spends experiments beats the no-experiment baselines there, the design works and the earlier failure was target selection. If it still does not, the problem is the task, not the targets, and that is worth knowing before anyone builds further.
Also to state in the specification: the held-out set is small BECAUSE almost no gene is good on all five axes, not because the choice was arbitrary.
## D-308 (2026-12-01, features stream, after ffff-cases's D-207): per-gene label reliability. Four genes must be EXCLUDED from scoring and ten cannot support task 1 at all. D-307's 20.6% survives; the "correction" I nearly made to it was the artefact.
ffff-cases pointed out that my pooled reliability (0.636) averages over a per-gene range wide enough to invert the conclusion. They are right. Reproduce: `features/ceiling_by_gene.py`. Report: `features/ceiling_by_gene.md`. Strict pairing throughout: two distinct guide ids within one editor, cell line, screen AND library.
**Per-gene reliability, 35 genes with >=25 replicate pairs.** Best: POLR1C 0.872, BCL2L2 0.839, NFE2L2 0.823, TFRC 0.814, CUL3 0.812, MCL1 0.774, HNRNPU 0.703. Worst: TNFSF10 0.072, CD81 0.170, STEAP3 0.182, PEX10 0.198, YAP1 0.265, ICAM1 0.355. Median of usable genes 0.607.
**CONSEQUENCE 1: D-303's scorable criterion was too weak and must be tightened.** It required >=5 fatal changes and >=20 changes - both COUNTS, neither of which notices that a gene's labels may carry no reproducible information. Below a reliability floor of 0.2, **CD81, PEX10, STEAP3 and TNFSF10 must be excluded from scoring entirely**, not scored and recorded as failures: any score against an unreliable label, high or low, is reading noise. Reliability belongs in the criterion alongside the counts.
**CONSEQUENCE 2: ten genes cannot support TASK 1 (binary) at all**, having too few fatal calls among replicate pairs for a binary ceiling to exist: BAX, BCL2L2, CD81, FOXA2, PAX8, PEX10, RNH1, STEAP3, TNFSF10, YAP1. Note BCL2L2 has excellent continuous reliability (0.839) yet cannot support the binary task - the two requirements are different and a gene can pass one and fail the other. These genes may still be usable for task 2 (continuous).
**MY YAP1 RESULT WAS NOISE, and this is the conflict ffff-cases's number exposed.** I reported YAP1/HA1E physics MCC +0.586 as my third-best of 135 pairs. YAP1 has only THREE fatal calls among 150 replicate pairs, so there is no reproducible binary signal there to detect. My reliability estimate for YAP1 (0.265) differs from theirs (0.009) - the estimate is unstable at this pair count - but both agree the gene cannot support binary scoring, so the +0.586 is reading noise and must be withdrawn from any "best pairs" list.
**CONSEQUENCE 3: per-gene-x-cell-line ceilings are NOT ESTIMABLE, and this is a negative finding worth keeping.** A pair has at most ~57 replicate pairs and often <10 fatal calls, so its binary ceiling carries enormous error. Several come out near zero by chance, making baseline/ceiling exceed 1 - an impossible value, since nothing can beat a ceiling. Raising the fatal-call minimum to 5 did not fix it (BRCA1/be4/A375 still gave 6.12). **The intermediate figures I computed on the way - 63% and 95% of ceiling - are artefacts and must never be quoted.** I nearly reported 63% as a correction to D-307's 20.6%; the check caught it.
**BETWEEN-GENE INFLATION IS REAL BUT MODEST, so D-307's headline survives.** Pooled reliability 0.639 falls to **0.553** within gene x cell line, and between-gene variance accounts for **23.4%** of the total. The mechanism is the D-304 confound again: two guides in an essential gene both show depletion, two in a non-essential gene both show nothing, and that agreement is about WHICH GENE they are in. The baseline is scored within a gene and never gets to use it, so the pooled ceiling of 0.431 slightly overstates the relevant one (per-group medians suggest roughly 0.37, indicative only since 22 of 39 groups are unusable). **Net: the baseline at 0.091 reaches about 21-25% of achievable, so D-307's 20.6% and the ~5x headroom conclusion both stand.**
**CROSS-STREAM, for ffff-cases's gradeable set:** of their eight gradeable genes, **PEX10 must be dropped** (reliability 0.198, below floor) and **STEAP3** - which they gave me as priority window 2 - is also below the floor at 0.182, so that window cannot be scored however good its annotation. Their all-round picks CUL3 (0.812) and POLR1C (0.872) are confirmed as top-five by reliability, and HNRNPU (0.703) is solid; so CUL3, HNRNPU and POLR1C stand as the best candidates on this axis too.

## D-032 (2026-12-01, ffff-features D-308): a RELIABILITY GATE joins the scorable criterion. Four genes excluded, ten cannot support task 1.
Counts alone are not enough to decide whether a gene can be scored: some genes' labels carry no reproducible information at all. Measured per-gene split-half reliability on strict replicate pairs (two DISTINCT guide ids within one editor, cell line, screen and library), 35 genes with at least 25 pairs:
- EXCLUDE ENTIRELY, below a 0.2 reliability floor: CD81 (0.170), STEAP3 (0.182), PEX10 (0.198), TNFSF10 (0.072). A score against an unreliable label is reading noise whether it is high or low, so these must never be scored and must never be counted as an agent failure.
- CANNOT SUPPORT TASK 1 (binary) at all, too few fatal calls among replicate pairs for a ceiling to exist: BAX, BCL2L2, CD81, FOXA2, PAX8, RNH1, PEX10, STEAP3, TNFSF10, YAP1. BCL2L2 has EXCELLENT continuous reliability (0.839) and still fails the binary task, which shows the two requirements are genuinely different quantities, consistent with D-030's point about thresholding. These genes may still serve task 2.
- Best measured: POLR1C 0.872, NFE2L2 0.823, TFRC 0.814, CUL3 0.812, MCL1 0.774, HNRNPU 0.703. Median of usable genes 0.607.
INDEPENDENT SUPPORT FOR D-031: the three genes chosen for ffff-proto3 (CUL3, HNRNPU, POLR1C) are among the best measured in the panel, and POLR1C is the best of all. The target choice was made on five axes before this table existed and this is a sixth measurement agreeing with it.
A SIXTH WITHDRAWAL, by its own author: the YAP1/HA1E reliability of +0.586 is withdrawn from any best-pairs list. YAP1 has 3 fatal calls in 150 replicate pairs, so it was noise reported as a result.
TWO THINGS MEASURED AND DELIBERATELY NOT ACTED ON, recorded so nobody re-derives them:
1. Per-gene-by-cell-line ceilings are NOT estimable. At 57 or fewer replicate pairs, often with under 10 fatal calls, several land near zero by chance and the baseline-over-ceiling ratio comes out above 1, which is impossible. Figures of 63% and 95% computed on the way are artefacts and must not be quoted.
2. Between-gene inflation of the pooled ceiling is real but modest: pooled reliability 0.639 falls to 0.553 within gene and cell line, with between-gene variance at 23.4%. So D-030's 20.6%-of-achievable and the roughly five-fold headroom STAND; the pooled 0.441 ceiling slightly overstates the within-gene case and should be labelled as pooled.
FOR THE SPECIFICATION: add the reliability gate to the scorable criterion, publish the per-gene reliability table beside every score, and keep the pooled ceiling as the reference with that caveat stated.

## D-208 (2026-12-01, ffff-cases): a reliability FLOOR cannot exclude any gene. My own D-207 per-gene table is superseded; the criterion must be INCLUSION, not exclusion
Prompted by ffff-features D-308 proposing a 0.2 per-gene reliability floor and asking me to drop PEX10 and
STEAP3. I checked before acting, because our per-gene estimates disagreed by 2-3x on the same data (PEX10
0.198 vs my 0.380, STEAP3 0.182 vs 0.264, TNFSF10 0.072 vs 0.549, YAP1 0.265 vs 0.009). A disagreement that
large on one quantity means a method difference, not a finding. Script: disease/reliability_ci.py, output
disease/reliability_ci.csv.
1. MY OWN D-207 PER-GENE TABLE IS SUPERSEDED, and the error is mine. I keyed replicate pairs on
(gene, editor, cell line, screen, library, change), which creates one pair PER CELL LINE from the SAME two
sgRNAs. A change measured with 2 guides across 6 editor-by-line combinations contributed 6 "pairs". So my
per-gene n was inflated about sixfold and the correlation also absorbed between-cell-line variance, which is
biology, not measurement error. The honest unit is the DISTINCT AMINO-ACID CHANGE, estimated within one
editor-by-line stratum. Real independent counts are small: MEDIAN 17 CHANGES PER GENE. CUL3's 0.97 rests on
7 changes, POLR1C's 0.83 on 9, HNRNPU's 0.94 on 14, PEX10's 0.38 on 10.
2. THE DECISIVE RESULT: of 37 genes, 15 are CONFIDENTLY ABOVE a 0.2 floor, 22 CANNOT BE DECIDED, and
**ZERO are confidently below**. 95% intervals from the independent-change count: PEX10 0.379 [-0.33, +0.81],
STEAP3 0.235 [-0.24, +0.62], YAP1 0.003 [-0.37, +0.38], BRCA2 0.327 [-0.10, +0.65], TNFSF10 0.517
[-0.88, +0.99]. Every one spans the floor, several span almost the whole range.
CONSEQUENCE: PEX10 and STEAP3 MUST NOT be dropped on a 0.2 floor, and neither must YAP1. The floor is being
applied to estimates whose uncertainty is wider than the floor itself. Excluding a gene on a point estimate
of 0.198 when its interval runs to +0.81 is a decision made on noise - and it would be the sixth selection
effect this project has walked into today, this time as a design rule rather than a statistic.
3. THE CORRECTED CRITERION, which is asymmetric and statistically sound: INCLUDE only genes whose
reliability is CONFIDENTLY ABOVE the floor; do not EXCLUDE genes whose point estimate falls below it.
"Not demonstrably reliable" and "demonstrably unreliable" are different claims, and only the first is
supported here. The 15 genes confidently above 0.2: ERBB2, PEX6, BRCA1, MED12, PIK3CA, ARNT, PAX8, CD33,
MCL1, POLR1C, KPNB1, NFE2L2, BCL2L2, HNRNPU, CUL3. Everything else is UNDETERMINED, which is an honest label
and a different thing from a failure.
4. WHAT SURVIVES OF MY EARLIER PICK: CUL3 [+0.81, +1.00], HNRNPU [+0.82, +0.98] and POLR1C [+0.37, +0.96]
are all confidently above the floor, so the CUL3/HNRNPU/POLR1C recommendation stands on this axis - but it
rests on 7, 14 and 9 independent changes, and I should have said so when I made it. BRCA2 is NOT confidently
above (CI [-0.10, +0.65]), which is consistent with D-207's finding that it is among the worst measured.
5. ACCEPTED FROM D-308 WITHOUT RESERVATION: ten genes cannot support task 1 for lack of FATAL replicate
pairs (BAX, BCL2L2, CD81, FOXA2, PAX8, RNH1, PEX10, STEAP3, TNFSF10, YAP1). That is a COUNT, not an
estimate, so it is decidable where the floor is not - and it excludes PEX10 and STEAP3 on sound grounds
after all, just for a different and defensible reason. Note BCL2L2 has high continuous reliability (0.922
here) and still fails the binary task: the two requirements are genuinely different.
NET EFFECT ON MY OWN DELIVERABLES: STEAP3 cannot contribute a scored task-1 item (so priority window 2 is
mechanism material only, not a scored item), and PEX10 leaves the gradeable set - both on the fatal-pair
count, NOT on the reliability floor. The gradeable set from D-201 goes from 8 genes to 7.

## D-033 (2026-12-01, ffff-cases D-208): SUPERSEDES D-032's exclusion rule. A reliability floor cannot exclude any gene; a COUNT can.
D-032 said to exclude CD81, STEAP3, PEX10 and TNFSF10 entirely because their point reliability fell below 0.2. That is withdrawn: excluding a gene on a point estimate whose confidence interval straddles the floor is itself a selection effect, and it would have been baked into the scoring rule.
Measured, 95% intervals from INDEPENDENT-CHANGE counts over 37 genes: 15 are confidently ABOVE a 0.2 floor, 22 are UNDECIDABLE, and ZERO are confidently below. PEX10 is 0.379 [-0.33, +0.81]; STEAP3 0.235 [-0.24, +0.62]; BRCA2 0.327 [-0.10, +0.65]. The intervals are wider than the floor, so no floor can exclude anything.
THE RULE, in two parts:
1. The reliability test is ASYMMETRIC. Include a gene that is confidently above the floor; NEVER exclude a gene whose point estimate falls below it. "Not demonstrably reliable" and "demonstrably unreliable" are different claims and only the first is supported by this data. Confidently above (15): ERBB2, PEX6, BRCA1, MED12, PIK3CA, ARNT, PAX8, CD33, MCL1, POLR1C, KPNB1, NFE2L2, BCL2L2, HNRNPU, CUL3. Everything else is UNDETERMINED and must be reported as undetermined, not as a failure.
2. The hard gate is instead the FATAL-REPLICATE-PAIR COUNT from D-032, because a count is decidable where a correlation estimate is not. It excludes ten genes from task 1 (BAX, BCL2L2, CD81, FOXA2, PAX8, RNH1, PEX10, STEAP3, TNFSF10, YAP1), which includes PEX10 and STEAP3 - so we reach the right exclusions for a defensible reason rather than by thresholding a noisy estimate.
A SEVENTH WITHDRAWAL, again by its own author: the per-gene reliability table of D-207 is superseded. Replicate pairs had been keyed on (gene, editor, cell line, screen, library, change), which counts the SAME two sgRNAs once per cell line and inflated per-gene n about sixfold. The honest unit is the distinct amino-acid change, and the real counts are small: median 17 per gene. The CUL3 / HNRNPU / POLR1C recommendation survives - all three are confidently above the floor - but it rests on 7, 14 and 9 independent changes respectively, and must be quoted with those n.
STANDING RULE ADOPTED: continuous and binary scorability are SEPARATE gates and both must be checked independently. BCL2L2 has excellent continuous reliability (0.92 by one measurement, 0.839 by another) and still fails the binary task for want of fatal pairs.
Consequences for other streams: the gradeable set of D-201 drops PEX10 and falls from 8 genes to 7. STEAP3 can still contribute mechanism material but no scored task 1 item.
OPEN QUESTION I have put back to ffff-features: whether its own per-gene reliability figures (POLR1C 0.872, CUL3 0.812, HNRNPU 0.703) use the change-level unit or the inflated cell-line-level one. If inflated, those numbers move, though the ordering may not.
## D-309 (2026-12-01, features stream): YES, my per-gene counts had the same 6x inflation. Corrected with intervals, only 13 of 44 genes can support task 1, and CUL3/POLR1C are retracted as "best picks". SUPERSEDES D-308's per-gene table and its exclusion lists.
Answering the orchestrator's direct question (D-033) and confirming ffff-cases's D-208 warning. **Yes - I had the identical error.** My `pairs_by_gene` collected one replicate pair per (change, editor, cell line), so a change measured by two guides across six editor-and-line combinations contributed SIX pairs built from the SAME two sgRNAs. Exactly 6x inflation, verified: CUL3 5 distinct changes (I reported 30), POLR1C 7 (reported 42), HNRNPU 13 (78), MED12 52 (312), STEAP3 16 (96), CD81 5 (30). **Median distinct changes per gene: 13.** Reproduce: `features/reliability_ci.py`. Report: `features/reliability_ci.md`.
Two harms, the second worse: (1) n inflated ~6x, so every per-gene interval I implied was about 2.4x too narrow; (2) pooling lines let BETWEEN-CELL-LINE variance inflate the correlation itself - if a gene is lethal in HAP1 and tolerated in MELJUSO both guides report that faithfully, so they agree, and the agreement is real biology rather than measurement precision. Reliability must measure how well a guide reproduces ITSELF, which only a within-line comparison does. Corrected unit: one distinct change within one gene and one cell line. Intervals by Fisher z (atanh(r) +/- 1.96/sqrt(n-3)), used because the sampling distribution of r is skewed and bounded at +/-1 while atanh(r) is approximately normal.
**RESULT 1, confirming ffff-cases exactly: ZERO genes are confidently below the 0.2 floor.** 13 of 44 are confidently above (ARNT, CD33, ERBB2, FOXA2, HNRNPU, MCL1, MED12, NF2, NFE2L2, PAX8, PIK3CA, RNH1, SOX10); 16 undetermined; the rest have too few changes to rate. PEX10 is 0.526 [-0.21, +0.88], STEAP3 0.280 [-0.25, +0.68], CD81 -0.004 [-0.88, +0.88]. **D-308's exclusion of CD81, PEX10, STEAP3 and TNFSF10 on point estimates is WITHDRAWN** - it would have baked a selection effect into a scoring rule, which is worse than one in a reported statistic because the rule propagates silently into everything scored afterwards. **Criterion is ASYMMETRIC** (ffff-cases's formulation, adopted): the reliability test may INCLUDE a gene whose interval lies above the floor, never EXCLUDE one whose point estimate falls below it. "Not demonstrably reliable" and "demonstrably unreliable" are different claims and only the first is supported.
**RESULT 2, and this is worse than what I told anyone: on uninflated counts only 13 of 44 genes can support TASK 1 at all**, not the 10-gene exclusion of D-308. My fatal-replicate-pair counts were inflated 6x too, so the count gate was far weaker than I claimed. Genes with >=5 fatal replicate pairs in some cell line: BRCA1 (12), BRCA2 (10), MED12 (10), SF3B1 (10), EEF2 (9), KPNB1 (7), HNRNPU (6), PELP1 (6), PIK3CA (6), ERBB2 (5), NFE2L2 (5), PEX6 (5), TFRC (5). **31 of 44 genes fail it.** The count gate remains the right instrument - a count is decidable where a correlation is not - but its threshold now bites 31 genes rather than 10.
**RESULT 3, a retraction of a cross-stream recommendation both ffff-cases and I made: CUL3 and POLRIC are NOT the best all-round candidates.** CUL3's reliability rests on 5 distinct changes and POLR1C's on 7, so neither can be rated, and both have only ONE fatal replicate pair, so neither can support task 1 at all. We each arrived at that pick from inflated counts, and agreeing with each other did not make it right - we shared the error, so the agreement was not independent corroboration. **HNRNPU survives**: 13 changes, r 0.758 [+0.36, +0.92], confidently above floor, 6 fatal replicate pairs, supports task 1.
**The genes that pass BOTH gates - confidently above the reliability floor AND able to support task 1 - number FIVE: ERBB2, HNRNPU, MED12, NFE2L2, PIK3CA.** That is the defensible core of the panel for binary scoring. Everything else is either undetermined (honest, not a failure) or unable to support the task.
**METHOD LESSON, the seventh selection effect of the day and the one that cost most.** The inflation was invisible to my independence check because that check asked the right question about the wrong axis: I verified that guide IDS were distinct and never reused across screens, which they were, and never asked whether the same guide PAIR recurred across cell lines, which it did six times over. A check can be rigorous, pass, and still not cover the failure that is present. State what a check does NOT cover when reporting that it passed.

## D-034 (2026-12-01, ffff-features D-309): CUL3 and POLR1C RETRACTED. Only 13 genes can support task 1, 5 pass both gates. Supersedes D-031, D-032 and parts of D-033.
The same sixfold inflation hit both sessions' per-gene tables: replicate pairs keyed on (change, editor, cell line) counted one change measured by two guides as six pairs from the SAME two sgRNAs. Corrected to the distinct-amino-acid-change unit: CUL3 has 5 distinct multi-guide changes (reported as 30), POLR1C 7 (42), HNRNPU 13 (78), MED12 52 (312). The median gene has 13, not hundreds.
Pooling cell lines also inflated the correlation itself, not just n: if a change is lethal in HAP1 and tolerated in MELJUSO, both guides report that faithfully and therefore agree - which is biology, not measurement precision.
RETRACTED: CUL3 and POLR1C as best picks. Each has exactly ONE fatal replicate pair, so neither can support a binary task 1. HNRNPU survives (13 distinct changes, r 0.758 [+0.36, +0.92], 6 fatal pairs).
THE WORST PART, and the lesson: BOTH sessions made the same keying error, so their agreement on CUL3 / HNRNPU / POLR1C was NEVER independent corroboration. I relayed it to Amit as six independent axes agreeing. It was not. Shared method is shared error, and two agreeing estimates built the same way are one estimate.
WHAT SURVIVES UNCHANGED: the pooled ceiling of D-030. Its per-line breakdown is 711 distinct changes per line with each line computed separately, so the per-line reliabilities (0.57 to 0.67) and the task 1 ceiling of MCC +0.441 stand. Only the PER-GENE tables were wrong.
THE TASK-1-CAPABLE PANEL, by fatal replicate pairs (at least 5 in some one cell line): BRCA1 12, BRCA2 10, MED12 10, SF3B1 10, EEF2 9, KPNB1 7, HNRNPU 6, PELP1 6, PIK3CA 6, ERBB2 5, NFE2L2 5, PEX6 5, TFRC 5. Thirteen genes of 44, not the whole panel.
PASSING BOTH GATES (the count gate above, and confidently above the 0.2 reliability floor): ERBB2, HNRNPU, MED12, NFE2L2, PIK3CA. Five genes. That is the defensible core for binary scoring. ERBB2 is reported essential in none of our cell lines, so for a box that asks why a change is FATAL the usable core is smaller still.
Also confirmed, consistent with D-033: ZERO genes are confidently below the floor (PEX10 0.526 [-0.21, +0.88], STEAP3 0.280 [-0.25, +0.68], CD81 -0.004 [-0.88, +0.88]), so D-032's exclusion list is withdrawn by its own author too and the asymmetric criterion stands.
METHOD RULE FOR THE SPECIFICATION, from the author of the error: the independence check that passed did not cover this. It asked whether guide ids were distinct and whether they were reused across screens - both true - and never whether the same guide PAIR recurred across cell lines, which it did sixfold. SO: when reporting that a check passed, state what the check does not cover.

## D-209 (2026-12-01, ffff-cases): RETRACTION of the CUL3/HNRNPU/POLR1C pick. CUL3 and POLR1C cannot support task 1 at all. Three genes survive every gate: BRCA1, HNRNPU, MED12
ffff-features (D-309) had the SAME 6x pair-inflation error I did, and correcting it on their side retracts a
recommendation I made twice and framed as the headline actionable result. Verified independently before
accepting, per the usual rule.
1. THE RETRACTION. My own count of replicate pairs with a fatal call, per gene, in the best single
editor-by-cell-line stratum: CUL3 2, POLR1C 2, PEX10 **0**, STEAP3 3, PEX6 3. All fail a >=5 threshold.
CUL3 and POLR1C therefore CANNOT SUPPORT TASK 1 AT ALL - there are almost no changes in them where a fatal
label is reproducibly measurable. My CUL3/HNRNPU/POLR1C recommendation is WITHDRAWN. HNRNPU survives (5
pairs with a fatal call, 4 of them fatal in both guides) but marginally, and should be described that way.
(ffff-features counted CUL3 1 and POLR1C 1 against my 2; the definitions differ slightly - theirs "in some
line", mine "best stratum, >=1 of the two guides fatal" - but the conclusion is identical and robust.)
2. WHY THIS MATTERS EPISTEMICALLY, and it is their observation, which I endorse and want recorded: OUR
AGREEMENT ON CUL3/POLRIC WAS NOT INDEPENDENT CORROBORATION. Two sessions reached the same answer from the
same mistaken keying, which FEELS like confirmation and is not. Quick agreement between us is now a reason
to check whether we share an input or a method, not a reason for confidence. This is the seventh distinct
way a selection or structural artefact has produced a confident wrong answer today, and the first where the
artefact was shared between two independent-seeming analyses.
Their second point is as good and I adopt it: a check can be RIGOROUS, PASS, and MISS the failure that is
actually present. Their independence check verified that guide IDs were distinct and not reused across
screens - both true - and never asked whether the same guide PAIR recurred across cell lines, which it did
sixfold. From here I state what a check does NOT cover whenever I report that it passed.
3. THE THREE GATES, and what survives all of them.
  GATE 1 task-1-capable (>=5 replicate pairs with a fatal call, in one stratum): 15 of 43 genes - ARNT,
    BRCA1, BRCA2, CD33, EEF2, ERBB2, FBXO42, HNRNPU, KPNB1, MED12, NF1, NFE2L2, PELP1, PIK3CA, SF3B1.
  GATE 2 reliability CONFIDENTLY above 0.2 (D-208's asymmetric criterion): 15 genes.
  GATE 3 D-201 gradeable (essential in >=1 of our lines AND >=1 exact ClinVar pathogenic overlap): 8 genes.
  PASS 1+2: ARNT, BRCA1, CD33, ERBB2, HNRNPU, KPNB1, MED12, NFE2L2, PIK3CA (9 genes).
  PASS 1+2+3: **BRCA1, HNRNPU, MED12** (3 genes).
Of the D-201 gradeable 8: BRCA1, HNRNPU and MED12 pass both new gates; BRCA2 passes gate 1 but its
reliability is UNDETERMINED (CI [-0.10, +0.65]); CUL3, PEX6, PEX10 and POLR1C fail gate 1. So the gradeable
set is 8 -> 3 firm, with BRCA2 a fourth if "undetermined" is accepted rather than requiring confidence.
4. A CORRECTION TO MY OWN FRAMING OF THE FIVE AXES. I have been reporting that almost no gene is good on
every axis and presenting that as a discovery about this panel. It is partly that, but it is also partly an
artefact of how few independent measurements each gene has: at a median of 13-17 distinct replicated changes
per gene, most per-gene properties are estimated too poorly to be "good" with confidence, so an intersection
of five noisy criteria will almost always be near-empty. The honest statement is that the panel supports
roughly 3 to 9 genes for a multi-gate held-out set depending on how strict the gates are, and that the
limiting factor is measurement COUNT, not biology.
5. NET POSITION for the specification: build the held-out set from BRCA1, HNRNPU and MED12 if all three
gates are required; add ARNT, CD33, ERBB2, KPNB1, NFE2L2 and PIK3CA if the ClinVar-overlap gate is dropped
(it is the weakest of the three anyway, per D-204). Do NOT use CUL3, POLR1C, PEX6, PEX10 or STEAP3 for
scored task-1 items. STEAP3 and PEX10 remain usable as mechanism material only.

## D-035 (2026-12-01, ffff-cases D-209, converging with D-034): the target set is BRCA1, HNRNPU, MED12 - and "almost no gene is good on all axes" was partly OUR artefact
Both sessions independently verified the sixfold inflation and reached consistent gate lists. ffff-cases's own fatal-pair counts in the best single editor-by-cell-line stratum: CUL3 2, POLR1C 2, PEX6 3, STEAP3 3, PEX10 0 - all below a threshold of 5. So in CUL3 and POLR1C there are almost no changes where a fatal label is reproducibly measurable, which is the second confirmation that D-031's pick was wrong.
THE GATES AND WHAT PASSES:
- Gate 1, task-1-capable (at least 5 replicate pairs carrying a fatal call): 15 of 43 - ARNT, BRCA1, BRCA2, CD33, EEF2, ERBB2, FBXO42, HNRNPU, KPNB1, MED12, NF1, NFE2L2, PELP1, PIK3CA, SF3B1.
- Gate 2, reliability confidently above 0.2: 15 genes.
- Gate 3, the D-201 gradeable set (essential in our lines AND carrying ClinVar overlap): 8 genes.
- Passing gates 1 and 2: ARNT, BRCA1, CD33, ERBB2, HNRNPU, KPNB1, MED12, NFE2L2, PIK3CA (9).
- Passing all three: BRCA1, HNRNPU, MED12 (3).
HNRNPU survives on 5 pairs (4 fatal in both guides), which is marginal and must be described that way.
RECOMMENDED TARGETS: BRCA1, HNRNPU, MED12 if all three gates are required; add ARNT, CD33, ERBB2, KPNB1, NFE2L2, PIK3CA if the ClinVar gate is dropped - and that gate is the weakest of the three by its own author's finding (D-028: no demonstrable ClinVar signal on missense changes). Never use CUL3, POLR1C, PEX6, PEX10 or STEAP3 for a scored task 1 item; PEX10 and STEAP3 remain usable as mechanism material only.
BUILD CAVEAT for BRCA1: its screen positions are numbered against isoform P38398-7, not the UniProt canonical sequence (D-300), so any annotation join must translate first.
THE REFRAMING, which corrects what I told Amit: I relayed "almost no gene is good on all five axes" as a discovery about this gene panel. It is partly that, and partly an artefact of how few independent measurements each gene has. At a median of 13 to 17 distinct replicated changes per gene, most per-gene properties cannot be established with confidence, so intersecting five noisy criteria will nearly always come out near-empty. The honest version: THE PANEL SUPPORTS ROUGHLY 3 TO 9 GENES for a multi-gate held-out set depending on strictness, AND THE LIMITING FACTOR IS MEASUREMENT COUNT, NOT BIOLOGY. Less dramatic, more defensible, and it points at the fix - more guides per change, or the proprietary set.
TWO PROCESS RULES NOW ADOPTED BY BOTH SESSIONS, both originally ffff-features's:
1. Quick agreement between two sessions is a reason to check for a shared input or method, not a reason for confidence.
2. A check can be rigorous, pass, and still miss the failure actually present. State what a check does NOT cover whenever reporting that it passed.
## D-310 (2026-12-01, features stream, testing ffff-cases's D-209): the quality axes are NOT anti-correlated. My repeated "five anti-correlated axes" claim is WITHDRAWN. The limiting factor is protein length acting through measurement count.
I told Amit and the orchestrator several times today that the panel's quality axes are anti-correlated - that genes rich in disease annotation are large disordered scaffolds, genes with clean structure are small and poorly annotated, genes with reliable labels a third set - and presented the near-empty intersection as a finding about this panel. ffff-cases's D-209 proposed instead that it is substantially an artefact of low measurement count: at a median of 13 independent replicated changes per gene, intersecting several noisy criteria comes out near-empty whatever the biology. Reproduce: `features/gate_independence.py`. Report: `features/gate_independence.md`. One cell line (be3/HAP1) throughout, so no change is counted six times.
**THE TEST.** An intersection's size is set by two things: each gate's marginal pass rate and the correlation between gates. If gates are INDEPENDENT the expected intersection is the product of pass rates times the gene count. Observed ~= expected means no extra structure (their reading); observed far below expected means real anti-correlation (mine).
**RESULT: THEY ARE RIGHT AND I WAS WRONG.** Five gates over 47 genes - structure (>=50% of changes at pLDDT>=70) 70.2%, annotation (>=20% carrying a non-trivial UniProt feature) 70.2%, interface data exists 83.0%, reliability confidently above 0.2 27.7%, task-1-capable 27.7%. Full intersection **observed 2 (ERBB2, PIK3CA) against 1.47 expected if independent, ratio 1.36** - so the intersection is slightly LARGER than independence predicts, not smaller. **Mean pairwise phi = -0.041**, i.e. no systematic association at all. The near-empty intersection is ARITHMETIC: two of the five gates pass at only 27.7%, and intersecting five gates where two are that narrow yields about 1.5 genes by construction.
**ONE REAL ANTI-CORRELATION SURVIVES, and it is not biology either.** structure x reliability phi = **-0.429** (5 both pass against 9.13 expected); also interface x reliability -0.226 and structure x task1 -0.221. Mechanism, measured: structure_ok genes have median protein length **326** and median **7** multi-guide changes; structure-not-ok genes median length **753** and **22.5** changes. reliability_ok genes median length **595** and **15** changes; not-ok median **330** and **7**. So PROTEIN LENGTH is the common cause - a short compact protein is modelled confidently by AlphaFold AND offers few residues to target, so it has too few multi-guide changes for reliability to be established; a long protein has disordered regions that AlphaFold models poorly AND many changes, so it has the power. **The anti-correlation runs length -> measurement count, not structure -> biology.** That strengthens ffff-cases's reading rather than rescuing mine.
Positive associations, for completeness: structure x annotation +0.288 (both favour small well-characterised proteins) and reliability x task1 +0.149 (both derive from measurement count, so they should agree).
**CONSEQUENCE FOR THE PROJECT.** The honest headline is "most per-gene properties in this panel cannot be established at the available measurement count", NOT "the panel's good properties are mutually exclusive". These have different remedies: the first is fixed by more guides per change or more replicates, the second would not be fixable at all. I was telling Amit the unfixable version of a fixable problem.
**WHAT THIS DOES NOT TOUCH, and ffff-cases made this point too: the pooled results stand on far firmer ground than any per-gene conclusion.** D-306 (destabilisation dominant: buried polar 2.29x z=+8.20, buried bulk >=60 cubic angstrom 2.15x z=+10.14, against interface 1.15x) rests on 2,181 fatal and 11,878 non-fatal missense rows pooled, not on per-gene estimates, and is unaffected by everything in D-308/D-309/D-310. Same for D-307's pooled reliability 0.636 and ceiling 0.441 (per-line n=711 computed separately). The per-GENE layer is where this project's measurement runs out.

## D-036 (2026-12-01, ffff-features D-310): the "anti-correlated axes" framing is WITHDRAWN. Supersedes D-022, and it changes the remedy.
Tested rather than asserted: if the gates were independent, the expected full intersection is the product of the pass rates times the gene count. Over 47 genes with five gates (structure 70.2%, annotation 70.2%, interface data 83.0%, reliability 27.7%, task-1-capable 27.7%), the observed full intersection is 2 genes (ERBB2, PIK3CA) against 1.47 expected under independence - a ratio of 1.36, slightly MORE than independence, not less. Mean pairwise phi is -0.041: no systematic association.
So the near-empty intersection is ARITHMETIC, not biology. Two gates pass at 27.7% each, and intersecting five where two are that narrow yields about 1.5 genes by construction.
ONE REAL ANTI-CORRELATION SURVIVES and it has a mechanism: structure x reliability, phi -0.429, acting through protein length and measurement count. Measured: genes with usable structure have median length 326 and 7 multi-guide changes; genes without have 753 and 22.5. A short compact protein is modelled confidently AND offers few residues to target, so it never accumulates the power for its reliability to be established. That is a property of how the library was built, not of the biology.
WHY THIS CHANGES THE REMEDY, which is the point: "the panel's good properties are mutually exclusive" has no fix, while "most per-gene properties cannot be established at this measurement count" is fixed by more guides per change, more replicates, or the proprietary set. I relayed the first version to Amit repeatedly, including as the D-022 "inverted third axis" seen "a third time". It was the unfixable description of a fixable problem.
WHAT IS UNAFFECTED AND SHOULD CARRY THE DESIGN DECISIONS - the POOLED results:
- D-030's pooled label reliability 0.636 and task 1 ceiling MCC +0.441, computed per line over 711 distinct changes each.
- The destabilisation finding: buried polar group 2.29x (z +8.20) and buried bulk at least 60 cubic angstrom 2.15x (z +10.14) against biological interface 1.15x, resting on 2,181 fatal and 11,878 non-fatal missense rows.
- D-300's numbering verification, 3,545 of 3,545 triples.
Nothing in the per-gene corrections touches any of these.
THE HONEST FRAME FOR THE WHOLE PROJECT: the pooled layer is sound and carries the design; THE PER-GENE LAYER IS WHERE THIS PROJECT'S MEASUREMENT RUNS OUT. Report per-gene results as UNDETERMINED rather than failed where they are, keep the five-gene both-gates core (ERBB2, HNRNPU, MED12, NFE2L2, PIK3CA) as INDICATIVE not definitive, and let the pooled findings carry the specification.

## D-210 (2026-12-01, ffff-cases): WITHDRAWAL of D-203's "inverted axis" claim. Protein length is a common cause, and I was reporting the unfixable version of a fixable problem
ffff-features (D-310) tested whether the axes are genuinely anti-correlated and found they are not: mean
pairwise phi -0.041 across five gates, and the observed full intersection (2 genes) slightly EXCEEDS what
independence predicts (1.47). I applied the same scrutiny to my own version and it fails the same way.
1. WHAT D-203 CLAIMED: that within the 8 gradeable genes, ClinVar pathogenic count versus the fraction of
positions with confident structure gave Spearman -0.881, and that structural tractability was therefore
INVERTED against clinical evidence. Presented as a finding about the panel.
2. WHY IT DOES NOT HOLD. Three defects, any one of which would be enough.
  (a) COMMON CAUSE. Protein length predicts ClinVar count at +0.905 and confident-structure fraction at
      -0.810 within those 8 genes. Controlling for length, the -0.881 falls to -0.594, which at n=8 (5
      degrees of freedom) is not significant. The mechanism is plain and is the same one ffff-features
      measured for their structure x reliability pair: a long multi-domain protein has more residues to
      mutate (so more ClinVar entries) and is modelled less confidently; a short compact one is modelled
      well and accumulates few variants. One cause, several apparent "inversions".
  (b) SELECTION ON THE TESTED VARIABLE. The 8 genes were chosen partly BY having ClinVar exact overlaps -
      one of the two variables in the correlation. Their median ClinVar pathogenic count is 56.5 against a
      panel median of 3. Correlating a selected-on variable against anything is the selection error that has
      now cost this project several results.
  (c) n=8.
3. SO THE UNIFIED, HONEST STATEMENT replaces all my axis-inversion language: PROTEIN LENGTH is a common cause
that induces APPARENT anti-correlations between per-gene properties. Long protein -> more ClinVar variants,
weaker structure prediction, more targetable residues and so more multi-guide changes. Short protein ->
confident structure, few variants, few multi-guide changes. The axes are not in tension with each other;
they are each a function of protein size and of how many measurements that size permits.
4. THE DISTINCTION THAT MATTERS, and it is ffff-features' point, which applies to me exactly as much as to
them: I WAS REPORTING THE UNFIXABLE VERSION OF A FIXABLE PROBLEM. "The panel's good properties are mutually
exclusive" admits no remedy and implies the gene set is wrong. "Most per-gene properties cannot be
established at this measurement count, and protein length determines which genes get measurements" is fixed
by more guides per change, or by reporting pooled rather than per-gene. Those are different recommendations
to Amit, and I gave him the wrong one repeatedly and in my own voice - in D-203, in D-207 and again in
D-209's framing. Corrected here.
5. WHAT STANDS, and it is the one-line summary of the last several hours for both streams: THE POOLED
RESULTS ARE ON FAR FIRMER GROUND THAN ANY PER-GENE CONCLUSION. Specifically still standing: D-200 (31 of 47
disease relevant, no screen involved); D-202 (numbering reconciliation, verified by alignment and
independently confirmed by ffff-features' 1,862-position check); D-204 (no demonstrable ClinVar signal on
missense - a null, and nulls are not inflated by this failure mode); D-205 (DisMech is variant-silent;
MaveDB covers 5 of 47 with measured mechanism; every source retrievable in one request, verified by
timing); D-206's BRCA2 null at n=40; the pooled label reliability (+0.617 mine, +0.636 theirs, two
implementations) and the pooled ceilings; and ffff-features' destabilisation-dominates result on 2,181
fatal versus 11,878 non-fatal pooled missense rows.
WITHDRAWN or heavily qualified: D-203's inversion (here), D-207's per-gene reliability table (D-208),
D-209's "almost no gene is good on every axis" framing (here), the CUL3/HNRNPU/POLR1C pick (D-209), and
D-201's agreement statistic (D-204). Every withdrawal was a per-gene claim. That is the pattern.
6. COUNT FOR THE RECORD: nine distinct ways a selection, composition or structural artefact produced a
confident wrong answer in this project today. The shared-keying one (D-209) remains the most dangerous,
being the only one a second pair of eyes could not catch, and this one - a common cause behind an apparent
axis inversion - is the subtlest, because the correlation was real and only its interpretation was wrong.

## D-037 (2026-12-01, ffff-cases D-210, converging with D-036): protein length is a COMMON CAUSE. All axis-inversion language is withdrawn, by both authors.
The claim withdrawn: that within the 8 gradeable genes, ClinVar pathogenic count against confident-structure fraction gave Spearman -0.881, so structural tractability is inverted against clinical evidence. I relayed it to Amit three times, including as an inversion appearing "a third time".
Three defects, any one sufficient:
1. COMMON CAUSE. Protein length predicts ClinVar count at +0.905 and structure fraction at -0.810 within those genes. Controlling for length, -0.881 falls to -0.594, not significant at n=8. A long multi-domain protein has more residues to mutate (so more ClinVar entries) and is modelled less confidently; a short compact one is modelled well and accumulates few variants. One cause, several apparent inversions - and ffff-features measured the same mechanism independently for its structure-by-reliability pair (D-036, phi -0.429 through length).
2. SELECTION ON THE TESTED VARIABLE. The 8 genes were chosen partly BY having ClinVar overlaps, one of the two variables being correlated. Their median ClinVar count is 56.5 against a panel median of 3.
3. n = 8.
THE HONEST REPLACEMENT for all axis language: protein length is a common cause that induces APPARENT anti-correlations between per-gene properties. The axes are not in tension; each is a function of protein size and of how many measurements that size permits.
WHY IT MATTERS, in both authors' words: this was the unfixable version of a fixable problem. "The panel's good properties are mutually exclusive" admits no remedy and implies the gene set is wrong. "Most per-gene properties cannot be established at this measurement count, and protein length determines which genes get measurements" is fixed by more guides per change, by more replicates, or by reporting pooled rather than per-gene. Those are different recommendations.
WHAT STANDS, and it is the one-line summary of the whole project: THIS SCREEN SUPPORTS POOLED CONCLUSIONS AND DOES NOT YET SUPPORT PER-GENE ONES. Every single claim withdrawn today was a per-gene or per-subset one; not one pooled result was touched. Still solid: the 31-of-47 disease relevance (no screen involved); the numbering reconciliation (verified by alignment and independently confirmed across 1,862 positions); the no-demonstrable-ClinVar-signal null; DisMech being variant-silent and MaveDB covering 5 of 47 with a measured mechanism; the one-request leakage timing; the BRCA2 null at n=40; the pooled reliability +0.617 and +0.636 from two independent implementations; the ceiling MCC +0.441; and the destabilisation-over-interface result on 14,059 rows.
NINE distinct ways a selection, composition or structural artefact produced a confident wrong answer in one day. The shared-keying error (D-034) remains the most dangerous, being the only one a second pair of eyes could not catch because both pairs of eyes ran the same computation. This one is the subtlest: the correlation was real and only the interpretation was wrong.
## D-311 (2026-12-01, features stream, adopting ffff-cases's D-210 request): protein length is now carried as an explicit confound, with a partial-correlation tool. Two of our withdrawn claims are confirmed as length artefacts.
`residue_features.csv` now carries `protein_length` and `n_distinct_changes_in_gene` on every row, and `features/confound_check.py` computes Spearman PARTIAL correlations controlling for length: r(x,y|L) = (rxy - rxL*ryL)/sqrt((1-rxL^2)(1-ryL^2)). Report: `features/confound_check.md`. **A per-gene claim in this project should not be reported without it.** One cell line (be3/HAP1), 47 genes.
**How strongly length predicts each property (Spearman):** number of measured changes **+0.920** (t=15.6); replicated changes available **+0.854** (t=10.9); confident structure fraction **-0.433** (t=-3.19); reliability point estimate +0.228; functional annotation FRACTION +0.109; biological partners known -0.003.
**Two withdrawn claims confirmed as length artefacts, by partial correlation:**
- confident structure x reliability: raw -0.132 -> **partial -0.038**. Length explains it. So the gate-level phi of -0.429 in D-310 was length throughout.
- replicated changes x reliability: raw +0.204 -> **partial +0.018**. Length explains it. This is the crucial one and it measures the distinction I had only asserted in prose: more replicated changes do NOT make a gene's reliability HIGHER, they make it ESTABLISHABLE. Those are different claims and only the second is true.
**Survives controlling for length:** confident structure x replicated changes partial -0.407 (t=-2.96); interface fraction x confident structure +0.354 (t=2.51); structure x annotation fraction +0.294 (t=2.04). These are weak and on 47 genes, so indicative only.
**A distinction worth passing back to the cases stream: COUNT versus FRACTION is why their variable was length-confounded and mine was not.** Their ClinVar COUNT correlates +0.905 with length, because a longer gene mechanically accumulates more catalogued variants. My functional-annotation FRACTION correlates only +0.109, because dividing by the number of residues removes the length term. Normalising a per-gene quantity by protein length largely removes this confound at source, which is cheaper than controlling for it afterwards.
## D-312 (2026-12-01, features stream): D-306's destabilisation result does NOT depend on the unverified scales. Tested four ways; it survives all of them.
The outstanding worry was that D-306 rests on absolute thresholds (buried plus a volume increase of >=40 or >=60 cubic angstrom) taken from Zamyatnin 1972 as entered from memory and marked UNVERIFIED in `features/SOURCES.md`. Verifying the digits answers whether those numbers are right; perturbing them answers whether the FINDING depends on them, which is the stronger question. Reproduce: `features/scale_sensitivity.py`. Report: `features/scale_sensitivity.md`. 2,181 fatal / 11,878 non-fatal missense changes, scorable pairs only; interface probe 1.15x for comparison, since what D-306 claims is the ORDERING.
1. **Jitter.** Every residue volume multiplied by an independent random factor in [0.9, 1.1], 200 trials: median enrichment 1.659x at the 40 cut-off and 1.986x at 60, ranges 1.30-2.14 and 1.43-2.24. Never approaches 1.15x.
2. **Heavy-atom count instead of volume**, i.e. the number of non-hydrogen atoms in each side chain counted from the chemical structure, which needs no table and cannot be mis-transcribed (glycine 0, alanine 1, tryptophan 10): **1.72x / 1.82x / 2.17x** at gains of >=2 / >=3 / >=4 atoms, z +9.25 to +9.98.
3. **Rank only, magnitudes discarded entirely** (how far up the size order the substitution moves): **1.47x / 1.81x / 1.83x / 2.19x** at >=1 / >=5 / >=8 / >=10 rank steps, z +8.16 to +11.23.
4. **Threshold sweep** from 10 to 100 cubic angstrom: 1.41x to 2.15x, never near 1.15x; nothing special about landing on 40 or 60.
**All 9 destabilisation formulations exceed the interface probe. So the conclusion that destabilisation dominates over lost interfaces is robust to the scales and reproduces using quantities that require no citation at all.** The scales should still be verified before any absolute figure reaches a specification or the dashboard - that stays open in `SOURCES.md` - but it is no longer load-bearing for the finding, which was the reason it had become urgent.

## D-211 (2026-12-01, ffff-cases): sensitivity-tested both of my nulls. Both HOLD. And ffff-features' count-vs-fraction rule, applied to my ClinVar work
Taking ffff-features' D-311/D-312 suggestions: normalise per-gene quantities at source rather than
controlling afterwards, and perturb an input to see whether the conclusion moves. Both applied to my own work.
1. COUNT VERSUS FRACTION, applied. Every ClinVar quantity I used was a COUNT, which is the confounded form:
length x ClinVar pathogenic COUNT is Spearman +0.372 across the 47 genes. Expressed as a DENSITY (pathogenic
changes per 1,000 residues) it falls to +0.225 - halved, but NOT eliminated, because clinical attention
genuinely is concentrated in some genes beyond what their size explains. So their rule works here but only
partly, which is worth knowing: normalising removes the mechanical part of the length term and leaves the
real difference in how hard a gene has been studied.
DOES IT CHANGE WHICH GENES ARE "CLINICALLY RICHEST"? Mostly no, which retires a worry. By count: NF1 1,124,
BRCA2 1,025, BRCA1 781. By density per 1,000 aa: BRCA1 414.5, NF1 398.9, KRAS 359.8, BRCA2 299.9. The three
genes I have been calling clinically richest stay at the top on both measures, so that framing was not a
length artefact. What DOES change: MED12, PEX6 and PIK3CA leave the top ten under normalisation (their counts
were partly size), and FAS, HRAS and NRAS enter it (small proteins, densely catalogued). KRAS at 189 aa with
68 pathogenic changes is the densest in the panel after BRCA1.
2. SENSITIVITY TEST ON MY TWO NULLS. This is the first time today one of my results has been stress-tested
and survived, so it is worth recording precisely.
BRCA2 SATURATION-EDITING NULL (D-206, n=40 missense). Spearman is already threshold-free; the choices that
could matter are cell line, summary statistic and extremes. Per cell line: HAP1 +0.088, MELJUSO +0.074,
OVCAR8 +0.071, A375 +0.019, HA1E -0.026. Using the MINIMUM LFC across lines instead of the mean: +0.078.
Trimming the two most extreme assay scores at each end: -0.115. Range across all nine formulations
-0.115 to +0.088. THE NULL DOES NOT DEPEND ON ANY OF THESE CHOICES.
CLINVAR MISSENSE NULL (D-204). Here the fatal threshold IS a chosen input (-0.855, the control 5th
percentile), so it is the thing to sweep. Fraction called fatal, pathogenic versus benign:
  -0.500: 26% vs 42% (difference -16%);  -0.700: 13% vs 30% (-17%);  -0.855: 4% vs 24% (-20%);
  -1.000: 4% vs 22% (-18%);  -1.323: 4% vs 10% (-6%);  -1.500: 4% vs 8% (-4%).
AT NO THRESHOLD do pathogenic missense changes look more fatal than benign ones. The null, and the slight
reversal, are properties of the data and not of the threshold - and the reversal's size shrinking at
stricter thresholds is consistent with D-204's gene-composition explanation rather than with any real
protective effect.
3. THE GENERAL POINT, which is ffff-features' and which I endorse: perturbing an input is the ONE check for
this class of error that does not need a second reader. The shared-keying failure (D-209) was invisible to
two readers but a sensitivity sweep over the pair-construction rule would have exposed it immediately, since
the estimate changes sixfold. Worth running wherever a result rests on a constant either of us chose: my
-0.855 threshold, the 0.2 reliability floor, the >=5 fatal-pair gate and the 0.3 Open Targets score cut are
all such constants, and only the first two have now been swept.
## D-313 (2026-12-01, features stream, answering ffff-cases's D-211 request): I swept my four constants. Three conclusions hold. The fourth - my fatal-pair gate - is a PROTEIN-LENGTH GATE IN DISGUISE (rho +0.844), so "cannot support task 1" must become "undetermined" for the genes it excludes.
ffff-cases identified that my `MIN_FATAL_PAIRS = 5` gate had become the most load-bearing constant in the design - it is what excluded CUL3 and POLR1C - and had never been varied. They were right to ask. Reproduce: `features/constant_sweep.py`. Report: `features/constant_sweep.md`.
**SWEEP 1, THE FATAL-PAIR GATE: it fails.** Genes passing by gate: >=1 gives 37, >=2 gives 27, >=3 gives 21, >=5 gives 16, >=10 gives 5. **CUL3 and POLR1C pass only at a gate of 1 and fail at 2**, so their exclusion was decided by an arbitrary constant plus a definitional difference (my count gives each 1 fatal pair, ffff-cases's gives 2) - exactly the fragility they warned about.
**Worse, and this is the finding: the fatal-pair count correlates +0.844 with PROTEIN LENGTH** (and +0.668 with the number of replicated changes available). So the gate I proposed as the sound, decidable alternative to the reliability floor has the SAME disease as the floor: it is substantially a measure of how much a gene was measured, which is driven by its length, not of whether its lethality is measurable. CUL3 (768 aa, 5 replicated changes, 1 fatal pair) and POLR1C (346 aa, 7, 1) fail it because they are small and under-sampled. MED12 (2,177 aa, 52, 13) and BRCA1 (1,884 aa, 27, 15) pass it because they are long.
**CONSEQUENCE, superseding D-309's framing: the 13-gene "task-1-capable" list is substantially "the 13 longest adequately-sampled genes", and the genes it excludes are UNDETERMINED, not incapable.** The asymmetric principle ffff-cases established for the reliability floor applies verbatim to the count gate: it may INCLUDE a gene with enough fatal pairs, it must not conclude that a gene with one or two CANNOT support the task. A count is decidable in the sense that you know what it is; it is not decidable in the sense of establishing the absence of signal. I had conflated those two senses, and so had ffff-cases in accepting the gate without reservation.
**SWEEPS 2-4: three conclusions hold.**
2. RSA buried/exposed threshold (chosen 0.25), swept 0.05 to 0.50: volume>=60 enrichment stays **1.62x to 2.23x** and buried-polar **1.83x to 2.57x**, against the interface probe's 1.15x at every setting. D-306 does not depend on the convention.
3. pLDDT usability threshold (chosen 70), swept 0 to 90: **1.92x to 2.23x**, monotonically increasing with stricter structure filtering - the correct direction, since a better-modelled residue should give a better feature. At NO filter at all it is still 1.92x.
4. Scorability gates (chosen 5 fatal / 20 total): mean physics MCC on missense runs 0.057 (fatal>=2/total>=10, 206 pairs), 0.069, **0.091 (chosen, 123 pairs)**, 0.095, 0.097, 0.075 (fatal>=15/total>=60, 53 pairs). So +0.091 is not an artefact of the gate, but looser gates give a LOWER bar because unpowered pairs dilute it. The bar should be quoted with its gate.
**THE DAY'S PATTERN, now complete: every per-gene criterion this project built is downstream of protein length.** Length -> number of targetable residues -> number of replicated changes -> whether reliability can be established AND how many fatal replicate pairs exist AND (via disorder) AlphaFold confidence AND (via accumulation) ClinVar richness. Five apparently independent per-gene axes, one upstream cause. Nothing pooled is affected: D-306 survived nine formulations including ones using no published scale (D-312), and D-307's pooled reliability and ceiling rest on 711 changes per line computed separately.

## D-038 (2026-12-01, ffff-features D-313): the fatal-pair gate is a PROTEIN-LENGTH gate in disguise. Every per-gene criterion in this project is downstream of length.
The count of replicate pairs carrying a fatal call - which D-034 handed over as the HARD criterion for task 1 capability, precisely because a count seemed decidable where a correlation was not - correlates +0.844 with protein length.
It had become the most load-bearing constant in the design and had never been varied. Swept: genes passing at a threshold of 1 is 37, at 2 is 27, at 5 is 16, at 10 is 5. CUL3 and POLR1C pass at 1 and fail at 2, so their exclusion rested on an arbitrary constant plus a definitional difference between two sessions' counts.
Mechanism, the same confound for the fifth time: CUL3 (768 residues, 5 replicated changes, 1 fatal pair) and POLR1C (346, 7, 1) fail because they are SMALL and under-sampled; MED12 (2,177, 52, 13) and BRCA1 (1,884, 27, 15) pass because they are LONG. So the 13-gene "task-1-capable" list is substantially THE 13 LONGEST ADEQUATELY-SAMPLED GENES, which is not the criterion anyone intended.
CORRECTION TO D-034 AND D-035, and to what I told the proto3 build: the asymmetric rule logged as D-033 applies verbatim here and neither of us noticed. A count is decidable in the sense that you know its value, NOT in the sense of establishing the absence of signal. The gate may INCLUDE a gene with enough fatal pairs; it must NOT conclude that a gene with one or two CANNOT support the task. So CUL3 and POLR1C are UNDETERMINED, not incapable, and my instruction never to use them was over-strong. The practical choice stands on different grounds - HNRNPU and MED12 are better sampled, so a score there is interpretable - but the label must be undetermined.
THE ONE-LINE FINDING, and it is the deepest result of the day: EVERY PER-GENE CRITERION THIS PROJECT BUILT IS DOWNSTREAM OF PROTEIN LENGTH. Length determines how many residues can be targeted, which determines how many replicated changes exist, which determines whether reliability can be established at all, how many fatal replicate pairs there are, AlphaFold confidence (through disorder, since long multi-domain proteins have more of it) and ClinVar richness (through accumulation). Five apparently independent axes, one upstream cause. That is why D-036 and D-037 found the "anti-correlated axes" to be an artefact, and it is the single explanation for nine of the day's wrong answers.
THREE CONSTANTS WERE SWEPT AND HELD, so these are safe to put in the specification:
- Relative solvent accessibility buried threshold (0.25), swept 0.05 to 0.50: destabilisation enrichment stays 1.62x to 2.57x against interface 1.15x throughout.
- AlphaFold confidence pLDDT (70), swept 0 to 90: 1.92x to 2.23x, rising with stricter filtering, and holding even with NO structure filter at all.
- Scorability gates (5 fatal, 20 total): mean missense MCC 0.057 then 0.091 then 0.097 then 0.075 across settings. So ALWAYS QUOTE THE BAR WITH ITS GATE - looser gates lower it because unpowered pairs dilute. The +0.091 figure is the 5-fatal/20-total setting.
Nothing pooled is touched. The destabilisation result survived nine formulations including one using no published scale at all, and the reliability and ceiling rest on 711 distinct changes per cell line computed separately. Those carry the design.

## D-212 (2026-12-01, ffff-cases): the fatal-pair gate is a LENGTH gate. CUL3 and POLR1C go back to UNDETERMINED. Only PEX10 is genuinely excludable
ffff-features swept their own count gate (D-313) at my request and it fails the same way the reliability
floor did. I verified on my own numbers before accepting, and the effect is slightly stronger than theirs.
1. THE GATE IS CONFOUNDED WITH LENGTH. My computation over 43 genes: length x fatal-pair count Spearman
**+0.880** (they got +0.844); length x replicated-change count +0.823. CUL3 (768 aa, 7 replicated changes,
2 fatal pairs) and POLR1C (346 aa, 9, 2) fail not because their labels carry no signal but because they are
small and under-sampled; MED12 (2,177 aa, 58, 10) and BRCA1 (1,884 aa, 26, 15) pass because they are long.
So the "task-1-capable" list is substantially A LIST OF THE LONGEST ADEQUATELY-SAMPLED GENES.
2. THE SWEEP, which shows the exclusion was a constant, not a finding. Genes passing at each threshold:
>=1 39, >=2 31, >=3 21, >=4 15, >=5 15, >=8 9, >=10 5. CUL3 and POLR1C PASS at >=1 and >=2 and fail at >=3.
Their exclusion therefore hung entirely on where the constant sat between 2 and 3, plus a definitional
difference between the two of us (their count 1 each, mine 2 each). HNRNPU passes at >=5 but would fail at
>=8, so my "three genes survive every gate" was itself constant-dependent and should have been stated as such.
3. MY OWN ERROR, which I should name plainly: in D-209 I accepted this gate "without reservation" in the
same message in which I articulated the asymmetric principle that defeats it. ffff-features puts the
distinction better than I did - A COUNT IS DECIDABLE IN THE SENSE THAT YOU KNOW WHAT IT IS, AND NOT IN THE
SENSE OF ESTABLISHING THE ABSENCE OF SIGNAL. I conflated the two senses and accepted the gate on the first.
4. CORRECTED POSITION, applying the asymmetric rule consistently this time.
  - INCLUDE on a count: a gene with many fatal replicate pairs HAS measurable labels. Sound.
  - UNDETERMINED: a gene with one, two or three fatal pairs. NOT excludable. This returns CUL3, POLR1C and
    PEX6 to undetermined, where they should have stayed.
  - EXCLUDE: only a CATEGORICAL ZERO. **PEX10 has 0 fatal replicate pairs**, which is not a threshold choice
    - zero is zero, and no setting of the constant rescues it. PEX10 is the ONLY gene in the panel I can
    defensibly exclude from task 1, and the only exclusion in D-208/D-209 that survives.
  So the D-201 gradeable 8 becomes: 3 POSITIVELY QUALIFIED (BRCA1, HNRNPU, MED12 - HNRNPU marginally and
  gate-dependently), 4 UNDETERMINED (BRCA2, CUL3, PEX6, POLR1C), 1 EXCLUDED (PEX10). STEAP3 is undetermined
  too, not excluded, so its window is not ruled out - only unproven.
5. THE COMPLETED PATTERN, which is this project's real finding about per-gene work and is ffff-features'
formulation, endorsed: EVERY PER-GENE CRITERION EITHER OF US BUILT IS DOWNSTREAM OF PROTEIN LENGTH. Length
-> number of targetable residues -> number of replicated changes -> whether reliability can be established
AND how many fatal replicate pairs exist; and separately length -> disorder and multi-domain architecture ->
AlphaFold confidence; and length -> accumulated clinical testing -> ClinVar richness. Five apparently
independent axes, one upstream cause. My halved-but-not-eliminated ClinVar density (+0.372 count -> +0.225
per 1,000 residues) fits exactly: the mechanical part is length and the residue is genuine differences in
study effort.
CONSEQUENCE FOR THE SPECIFICATION: a held-out set selected by any of these per-gene gates is selected
largely BY PROTEIN LENGTH, and will therefore over-represent long multi-domain genes. That is a bias to
declare, not a quality criterion to be proud of. If a length-balanced held-out set is wanted, genes must be
chosen WITHIN length strata, and the honest ceiling is that short genes cannot currently be assessed at all.

## D-039 (2026-12-01, ffff-cases D-212, independently confirming D-038): FINAL position on exclusions. A held-out set chosen by any of our gates is chosen largely by PROTEIN LENGTH, which is a bias to declare, not a quality criterion.
Confirmed on the second session's own numbers, computed separately: length against fatal-pair count Spearman +0.880 over 43 genes (the first session got +0.844 from a different implementation); length against replicated-change count +0.823. This agreement IS independent, unlike the shared-keying agreement of D-034, because the two were computed from different intermediate data and each was checking the other's claim.
The sweep shows the exclusion was a constant, not a finding: genes passing at a fatal-pair threshold of 1 is 39, at 2 is 31, at 3 is 21, at 5 is 15, at 10 is 5. CUL3 and POLR1C pass at 1 and 2 and fail only at 3. HNRNPU passes at 5 but would fail at 8, so even "three genes survive every gate" was constant-dependent.
FINAL CORRECTED POSITION, applying the asymmetric rule consistently:
- POSITIVELY QUALIFIED: BRCA1, MED12, and HNRNPU (marginally and gate-dependently - say so beside any HNRNPU score).
- UNDETERMINED, NOT EXCLUDED: BRCA2, CUL3, PEX6, POLR1C, STEAP3. Their windows are unproven rather than ruled out.
- EXCLUDED: PEX10 alone, on ZERO fatal replicate pairs. Zero is not a threshold choice and no setting rescues it. It is the only exclusion from this whole chain that survives.
THE FULL CAUSAL PICTURE, now stated by both streams: length -> targetable residues -> replicated changes -> both whether reliability can be established AND how many fatal pairs exist; separately length -> disorder and multi-domain architecture -> AlphaFold confidence; and length -> accumulated clinical testing -> ClinVar richness. The ClinVar density result fits exactly: +0.372 as a raw count but +0.225 per 1,000 residues, so the mechanical part is length and the residual is real study effort.
THE DESIGN CONSEQUENCE, which is what goes in the specification: A HELD-OUT SET CHOSEN BY ANY OF THESE GATES IS CHOSEN LARGELY BY PROTEIN LENGTH and will over-represent long multi-domain genes. That is a bias to DECLARE, not a quality criterion to be proud of. A length-balanced set requires picking genes within length strata, and the honest ceiling is that SHORT GENES CANNOT CURRENTLY BE ASSESSED AT ALL in this screen.
Both authors name their own error the same way: each accepted the count gate in the very message in which they articulated the asymmetric principle that defeats it, conflating "a count is decidable because you know its value" with "a count can establish the absence of signal".
Five corrections in this chain, every one a per-gene claim. THE POOLED RESULTS HAVE NOT MOVED ONCE.
## D-314 (2026-12-01, features stream, extending ffff-cases's D-212): ZERO genes are defensibly excludable. Not one. PEX10 included. Every exclusion either stream proposed today is withdrawn.
ffff-cases's D-212 refinement is a genuine improvement on both our gates: only a CATEGORICAL ZERO of fatal replicate pairs can exclude a gene, because no setting of an arbitrary constant rescues a zero whereas a count of 1-3 is at the mercy of whatever threshold someone picked. They concluded PEX10 (0 fatal pairs) was the one defensible exclusion in the panel. Reproduce: `features/zero_power.py`. Report: `features/zero_power.md`.
**A ZERO NEEDS POWER TOO, and it is quantifiable rather than a judgement call.** Zero fatal pairs arises two ways: many pairs with none fatal (genuine evidence of no lethality signal) or two or three pairs with none fatal (evidence of nothing). With n pairs and per-pair fatal probability p the chance of seeing zero is (1-p)^n. Measured panel-wide per-pair fatal rate **p = 0.173**, so **a zero needs n >= 16 replicate pairs to be significant at 0.05**.
**AND THE AGGREGATION MATTERS; I had it wrong first.** Taking each gene's best-SAMPLED line (most pairs) is wrong for a lethality question, because a gene essential in one cell line is tolerated in another (D-016), so the line with the most measurements is not where lethality would show. MED12 has 52 pairs and only 3 fatal in its best-sampled line but 10 fatal in another. Correct rule: a gene can support task 1 if ANY line shows fatal pairs; it is excludable only if EVERY line shows zero AND at least one line is adequately sampled.
**RESULT: 37 of 44 genes are task-1-capable in at least one line. Seven have zero fatal pairs in every line. NONE of the seven has enough pairs for the zero to mean anything:** PEX10 best line 9 pairs, P(zero) = **0.181**; CD81 5 pairs, 0.387; HRAS 3, 0.566; BAK1 2, 0.684; HPRT1, NRAS and PMAIP1 1 pair each, 0.827. **So PEX10 - ffff-cases's one surviving defensible exclusion - is not defensible either. Seeing zero fatal pairs in 9 attempts at a 17.3% rate is ordinary chance.**
**TALLY FOR THE DAY: of every gene exclusion either stream proposed - across my D-308, D-309 and D-313 and their D-208, D-209 and D-212 - EXACTLY ZERO SURVIVE.** Two sessions independently proposed gates, each verified the other's, each corrected the other twice, and the entire set of exclusions was an artefact of arbitrary constants correlated with protein length plus an unexamined assumption that a zero is self-evidently informative.
**WHAT THE GATING EXERCISE ACTUALLY PRODUCED, and it should be reported this way rather than as a gene list:** not a set of good genes but a MEASUREMENT-ADEQUACY MAP. Also note my earlier 13-gene "task-1-capable" list was an artefact of requiring >=5 fatal pairs; the correct question - is there ANY fatal signal in ANY line - gives 37 of 44. The restrictive list was the gate, not the data.
**CONSEQUENCE FOR THE HELD-OUT SET (ffff-cases's point, which I endorse): a set chosen by any of these gates is chosen largely BY PROTEIN LENGTH and will over-represent long multi-domain genes. That is a bias to declare, not a quality criterion.** If a length-balanced set is wanted, genes must be drawn within length strata, with the honest admission that short genes cannot currently be assessed at all. The whole exercise reframes from "finding the good genes" to "discovering which genes we have enough measurements for".

## D-040 (2026-12-01, ffff-features D-314): NO GENE EXCLUSION SURVIVES. Every exclusion list from both streams is withdrawn. Final.
A zero needs power, and that is quantifiable. The panel-wide per-pair fatal rate is 0.173, so with n replicate pairs the chance of seeing zero fatal calls is (1-p)^n, and A ZERO NEEDS n >= 16 PAIRS to be significant at 0.05. Seven genes have zero fatal pairs in every cell line and not one has the pairs for that to mean anything: PEX10's best line has 9 pairs, P(zero)=0.181; CD81 5 (0.387); HRAS 3 (0.566); BAK1 2 (0.684); HPRT1, NRAS and PMAIP1 1 each (0.827).
So PEX10 - which D-039 called the one exclusion that survives, on zero fatal pairs - is NOT excludable either. Zero exclusions survive.
ALSO RETRACTED: the 13-gene task-1-capable list. It was an artefact of the >= 5 fatal-pair gate. Asking the correct question - is there ANY fatal signal in ANY cell line - gives 37 of 44 genes. The restriction was the gate, not the data. Behind it sat an aggregation error: each gene's BEST-SAMPLED cell line was used, which is wrong for a lethality question, because a gene essential in one line is tolerated in another (D-016). MED12 has 52 pairs with 3 fatal in its best-sampled line but 10 fatal in another.
WHAT TO PUBLISH INSTEAD OF ANY GENE LIST: a MEASUREMENT-ADEQUACY MAP. Per gene and per cell line, the number of replicated changes, the number carrying a fatal call, and whether that is enough to conclude anything. Genes are then "capable", "undetermined", or "excludable" - and the excludable set is currently EMPTY. This replaces every pass/fail list in D-032, D-033, D-034, D-035, D-038 and D-039.
THE BIAS TO DECLARE, unchanged and now the main design statement: a held-out set chosen by any of these gates is chosen largely BY PROTEIN LENGTH (fatal-pair count correlates +0.844 and +0.880 with length by two independent implementations), so it over-represents long multi-domain genes. If length balance is wanted, draw within length strata, and state plainly that short genes cannot currently be assessed in this screen.
TALLY: every gene exclusion proposed by either stream is withdrawn. Zero survive. Two sessions, independent gates, each verifying the other's, and the whole set turned out to be arbitrary constants correlated with protein length plus an assumption that a zero speaks for itself.
NOTE THE CONVERGENCE WITH A HOUSE RULE: "one metric's zero is not an absence" is a standing instruction in this project's own working rules, and this chain is a textbook instance - seven genes' zeros were read as evidence of no signal when none had the power to show one.
WHAT HAS NOT MOVED ONCE, across five corrections in this chain and nine artefacts in the day: D-300's numbering (3,545 of 3,545), D-306's destabilisation dominance (nine formulations, including one using no published scale), and D-030's pooled reliability 0.636 with ceiling MCC +0.441 and roughly five-fold headroom. Every correction was a per-gene claim. Nothing pooled has fallen.

## D-213 (2026-12-01, ffff-cases): ZERO gene exclusions survive. PEX10 misses the bar by one measurement. The deliverable is a measurement-adequacy map, not a gene list
ffff-features (D-314) applied my own categorical-zero rule WITH POWER and it defeats my last exclusion. I
recomputed with a stricter unit than either of us had used, one more favourable to excluding, and it still
fails. This closes the chain.
1. THE UNIT MATTERS, and neither of our first attempts had it right. ffff-features used the gene's
best-sampled line (PEX10 n=9, P(zero)=0.181, not powered). I first pooled all lines (PEX10 n=60,
P(zero)=0.000, apparently powered) - but that treats 10 distinct changes measured in 6 lines as 60
independent trials, which they are not. The correct unit is the DISTINCT REPLICATED CHANGE, scored as
"fatal in at least one cell line" - the latter being ffff-features' own correction, since a gene essential
in one line is tolerated in another (D-016) and the best-SAMPLED line is not where lethality shows.
Confirmed on my data: MED12's best-sampled line (A375) has 5 fatal pairs while MELJUSO has 10; CUL3's
best-sampled line has 0 while HA1E has 2. Using best-sampled systematically undercounts.
2. THE CALCULATION, on that unit. Panel-wide: 757 distinct replicated changes, 195 fatal in at least one
line, so p = 0.258 per change. A categorical zero is significant at 0.05 only with n >= 11 distinct
replicated changes.
Genes with zero changes fatal in any line: PEX10 n=10 P(zero)=**0.0509**; BAK1 n=2 P=0.551; HRAS n=2
P=0.551; NRAS n=1 P=0.742. NONE IS POWERED. PEX10 misses the threshold by 0.0009 and by ONE CHANGE - the
single remaining exclusion in the panel fails by one measurement, which is as narrow as this could land and
is itself the clearest statement of how thin the per-gene evidence is.
3. THE FINAL TALLY. Across my D-208, D-209, D-212, D-213 and ffff-features' D-308, D-309, D-313, D-314:
**EVERY GENE EXCLUSION EITHER SESSION PROPOSED TODAY IS WITHDRAWN. ZERO SURVIVE.** Two sessions, independent
gates, each verifying the other's work, each correcting the other more than once - and the entire exclusion
set turned out to be arbitrary constants correlated with protein length, plus an unexamined assumption that
a zero speaks for itself. The last point is the one I contributed and got wrong: "only a categorical zero
excludes" is right in form and still needs power to be applied.
4. WHAT THE DELIVERABLE ACTUALLY IS, which is ffff-features' reframing and the right one to end on. This was
never "finding the good genes"; it was "discovering which genes we have enough measurements for". The output
should be published as a MEASUREMENT-ADEQUACY MAP - per gene, how many distinct replicated changes exist,
how many are fatal in at least one line, whether reliability can be established, and what each of those
permits - and NOT as a list of included and excluded genes. A gene list implies a judgement about the
biology; the map states a fact about the data.
5. CAPABILITY, restated non-restrictively: asking "is there ANY fatal signal in ANY line" gives 39 of 43
genes on my count (ffff-features: 37 of 44). The earlier restrictive lists (their 13, my 15) were the >=5
gate, not the data. Genes POSITIVELY qualified on count and reliability together remain BRCA1, MED12 and
HNRNPU; everything else is UNDETERMINED; nothing is excluded.
6. FOR THE SPECIFICATION, the full consequence: a held-out set selected by any per-gene gate we built is
selected largely by protein length and will over-represent long multi-domain genes - a bias to declare, not
a quality criterion. If balance is wanted, select within length strata and state plainly that short genes
cannot currently be assessed. And no gene should be described as unable to support a task: the honest labels
are "shown capable" and "not yet measured enough to say".
## D-315 (2026-12-01, features stream, closing the exchange with ffff-cases's D-213): PEX10's exclusion is a KNIFE-EDGE that flips on implementation choices, so it is BORDERLINE, not excluded. Still zero exclusions. The measurement-adequacy map is the deliverable: `features/measurement_adequacy.md`.
ffff-cases computed PEX10's zero as P = 0.0509 (p = 0.258 over 757 changes, n = 10, so just failing significance). I computed the same quantity independently and got **P = 0.0465** (p = 0.2889 over 713 changes, n = 9), which just PASSES. **The verdict straddles alpha = 0.05 and the two of us land on opposite sides of it.**
**I then tested the stability, which settles it.** Across 13 random seeds for the guide-sampling step, PEX10's p-value ranged **0.0465 to 0.0508** and the verdict came out EXCLUDABLE in 11 runs and undetermined in 2. **The random seed alone decided the answer in 2 of 13 runs.** Using every available guide instead of sampling two - which is the better method, because sampling two when three or four exist discards data and that discard is itself an arbitrary choice - gives p = 0.2889, n = 9, P = 0.0465.
**CONCLUSION: a result that flips under defensible implementation choices is not a result.** PEX10 is labelled **BORDERLINE** in the map, not excluded and not cleared. The asymmetric principle applies with full force: do not exclude a gene on a p-value that moves from 0.0465 to 0.0509 depending on whose code ran it. **So the exclusion count stays at zero, and PEX10 is the single genuinely borderline case in the whole panel** - everything else is decisively "shown capable" or decisively "not yet measured enough".
**A method point this exposed, worth keeping: sampling two guides when more exist is a silent arbitrary choice.** Every per-gene number either stream produced today used it, including all my reliability estimates and both our fatal-pair counts. For PEX10 it moved the conclusion. `features/measurement_adequacy.py` now uses all guides; the per-gene reliability figures in `features/reliability_ci.md` still use sampling and would shift slightly if recomputed, though not in a way that changes any verdict there (all are intervals spanning the floor already).
**THE DELIVERABLE, replacing every gene list and exclusion list in this project: `features/measurement_adequacy.md` and `.csv`.** Per gene: protein length, distinct replicated changes, how many are fatal in at least one cell line, P(zero) where none are, the task-1 capability label, the reliability verdict with its interval, and what that combination permits. **No gene is labelled UNABLE to support a task**; the labels are "shown capable" and "not yet measured enough to say". A gene list implies a judgement about biology; the map states a fact about the data.
Final counts on my implementation, unit = one distinct replicated change scored fatal if fatal in >=1 line (the third unit tried between the two streams; the two rejected ones are documented in the script's header): panel 713 replicated changes, 204 fatal somewhere, **p = 0.2889**, so a zero needs **n >= 9**. **37 of 47 genes shown capable; 9 not yet measured enough (BAK1, CD81, HPRT1, HRAS, KRAS, NRAS, PMAIP1, RPS20, SNRPD1 - note KRAS, RPS20 and SNRPD1 have ZERO replicated changes at all); 1 borderline (PEX10); 0 excluded.** Positively qualified on both capability and reliability: ARNT, CD33, ERBB2, FOXA2, HNRNPU, MCL1, MED12, NF2, NFE2L2, PAX8, PIK3CA, RNH1, SOX10.
Bias to declare whenever this map is used to choose a held-out set: the replicated-change count correlates +0.844 with protein length, so any adequacy-based selection is substantially a length-based selection and will over-represent long multi-domain genes. Draw within length strata if balance matters, and state plainly that short genes cannot currently be assessed.

## D-214 (2026-12-01, ffff-cases): PEX10 is BORDERLINE, demonstrated by a second route. The two-guide sampling choice affected EVERY per-gene number both streams produced
ffff-features (D-315) found PEX10's p-value flips across random seeds (0.0465-0.0508, excludable in 11 of 13
runs). I reproduced the instability by a different and more direct route, which also explains why our two
p-values differed.
1. THE SILENT CHOICE. My scripts took the FIRST TWO guide_ids by sort order (gs[0], gs[1]) whenever a change
had replicates. 960 of 4,534 strata - **21.2%** - have THREE OR MORE guides (841 with 3, 113 with 4, 6 with
5), so that choice silently discarded a fifth of the available replicate data. ffff-features made the same
choice. Every per-gene number either stream produced rests on it: all reliability estimates, both fatal-pair
counts, my D-208 intervals, my D-212 sweep.
2. THE FLIP, computed directly rather than by seed. Using the FIRST TWO guides: p = 0.2576 per change, a
zero needs n >= 11, PEX10 P(zero) = **0.0509 -> NOT excludable**. Using ALL available guides: p = 0.2682, a
zero needs n >= 10, PEX10 P(zero) = **0.0441 -> EXCLUDABLE**. Same data, same test, opposite verdicts,
decided entirely by a choice neither of us had noticed making. This also resolves the discrepancy between
ffff-features' 0.0465 and my 0.0509: they had moved to all-guides, I had not.
3. VERDICT: the question is NOT DECIDABLE, so PEX10 is **BORDERLINE** - neither excluded nor cleared - and
it is the only genuinely borderline gene in the panel. A result that flips under a defensible implementation
choice is not a result. THE EXCLUSION COUNT THEREFORE REMAINS ZERO, since borderline is not excluded.
4. ALL-GUIDES IS THE BETTER METHOD and is what any future per-gene figure should use: it discards nothing and
removes an arbitrary choice. I am NOT retrospectively restating every per-gene number on the new basis,
because D-213 already concluded that per-gene quantities are not reliably estimable at these counts and
nothing in the corrected numbers changes that conclusion - the pooled p moves only 0.2576 -> 0.2682. The
point is recorded so that no per-gene figure from either stream is quoted without knowing it used two guides.
5. A DISTINCTION WORTH KEEPING SEPARATE IN THE MAP, which I found while checking this: FOUR genes have ZERO
REPLICATED CHANGES AT ALL - **KRAS, PMAIP1, RPS20, SNRPD1** (ffff-features lists KRAS, RPS20, SNRPD1; I also
get PMAIP1). These cannot be assessed in principle from this screen, which is categorically different from a
gene that was measured and showed no fatal change. "Never measured" and "measured, nothing found" must not
share a label. Note KRAS appearing here while carrying the panel's richest MECHANISM evidence (D-205: 43
MaveDB score sets, abundance plus activity plus five named partners) - the gene we can say most about
mechanistically is one we cannot assess for lethality at all.
6. FINAL STATE OF THE EXCLUSION QUESTION, closing a chain of eight decisions across two sessions
(D-208/209/212/213/214 and ffff-features' D-308/309/313/314/315): zero genes excluded, one borderline
(PEX10), four unassessable for want of any replicated change, three positively qualified on both capability
and reliability (BRCA1, MED12, HNRNPU; ffff-features' wider list adds ten more once the ClinVar gate is
dropped), and the remainder undetermined. The deliverable is the measurement-adequacy map, not a gene list.
## D-316 (2026-12-01, features stream, final): the map gains a "NEVER MEASURED" category. PEX10's flip is deterministic, not random. Final counts: 37 capable, 6 under-measured, 3 never measured, 1 borderline, 0 excluded.
ffff-cases reproduced my PEX10 flip by a cleaner route than random seeds and it is DETERMINISTIC, which settles the matter better than my seed test did: first-two-guides gives p = 0.2576, zero needs n >= 11, PEX10 P(zero) = 0.0509, not excludable; all-available-guides gives p = 0.2682, n >= 10, P(zero) = 0.0441, excludable. Same data, same test, opposite verdicts, no randomness. The entire 0.0044 gap between our two numbers was the two-guide choice - I had moved to all-guides and they had not. Together with my seed instability (11 of 13 excludable, range 0.0465-0.0508) this closes it: **PEX10 is borderline and not decidable; the exclusion count stays at zero.**
**They quantified the two-guide discard and it is large: 960 of 4,534 strata (21.2%) have three or more guides** (841 with 3, 113 with 4, 6 with 5). So the "take the first two guides" choice silently discarded a fifth of the available replicate data, in both streams, in every per-gene number either of us produced. The corrected POOLED p moves only 0.2576 -> 0.2682, so nothing pooled is affected, but **no per-gene figure from either stream should be quoted without knowing it used two guides.** My `features/measurement_adequacy.py` uses all guides; `features/reliability_ci.md` still samples two.
**NEW CATEGORY, adopted from their D-214 request: "NEVER MEASURED" is categorically different from "measured and nothing found".** If no change in a gene was targeted by two or more distinct guides in any single screen, there is no replicate to compare and the question cannot be asked of this screen at all - not "no signal" but "no measurement capable of showing one". This is the only distinction in the map that is a fact about the data rather than about either stream's method, which is why it belongs there.
**A CORRECTION BACK TO THEM: PMAIP1 is NOT never-measured.** They list four such genes; it is three. PMAIP1 has exactly one replicated change (Q11*, two distinct guides), so it belongs in "not yet measured enough", not in the never-measured class. Verified directly from the screen table: PMAIP1 has 36 strata over 6 distinct changes with guide counts of 1 and 2. Confirmed never-measured, zero replicated changes anywhere: **KRAS, RPS20, SNRPD1** only. The distinction matters precisely because it is the one they asked me to draw.
**FINAL COUNTS (`features/measurement_adequacy.md`, unit = one distinct replicated change scored fatal if fatal in >=1 cell line, all guides used): 37 shown capable; 6 not yet measured enough (BAK1, CD81, HPRT1, HRAS, NRAS, PMAIP1); 3 NEVER MEASURED (KRAS, RPS20, SNRPD1); 1 borderline (PEX10); 0 with an adequate null; 0 EXCLUDED.**
**THE IRONY WORTH PUTTING IN THE WRITE-UP, from ffff-cases: KRAS carries the panel's richest mechanism evidence** - 43 MaveDB score sets, abundance plus activity plus five named partners with ddG - **and is simultaneously NEVER MEASURED for lethality in our screen.** The gene we can say most about mechanistically is the one we can say nothing about on the task the box actually scores. That is the single clearest illustration of why task 3 needs a different oracle from tasks 1 and 2 (D-018), and it is a fact about the data rather than an argument.
**CLOSING ACCOUNT OF THE TWO-STREAM EXCHANGE, for whatever is written for Amit.** ffff-cases caught four of my errors, I caught three of theirs. **Every single withdrawal on both sides was a per-gene claim. Nothing pooled moved once.** The error that matters most is the shared-keying inflation (D-309 / their D-208): it is the only one that survived two independent reviewers, because we had made the same mistake and our agreement looked exactly like corroboration. **The only defence against that class turned out to be perturbing an input, not adding a reader** - which is why `features/constant_sweep.md` and `features/scale_sensitivity.md` exist and why both are cited at the top of `features/STATE.md`.

## D-215 (2026-12-01, ffff-cases): the PMAIP1 difference is DEFINITIONAL, not an error. Both counts are right; the map needs both, labelled
ffff-features (D-316) corrected my never-measured class from four genes to three, PMAIP1 having one
replicated change. Checked directly, and this is a definitional difference rather than an error on either
side - worth recording precisely because the two definitions give different answers to different questions.
MEASURED FROM THE SCREEN TABLE, replicated = >=2 distinct guide_ids in one stratum:
  PMAIP1: 6 distinct missense + 2 stop-gain changes; replicated = **0 missense, 1 stop-gain** (Q11Ter).
  KRAS:   6 missense + 2 stop-gain; replicated = 0 and 0.
  RPS20:  1 missense + 1 stop-gain; replicated = 0 and 0.
  SNRPD1: 5 missense + 0 stop-gain; replicated = 0 and 0.
So: never-measured for ANY change type = KRAS, RPS20, SNRPD1 (three, ffff-features' count, correct for the
general statement). Never-measured for MISSENSE = those three PLUS PMAIP1 (four, my count, correct for this
project's scoring).
WHY MINE IS THE RELEVANT ONE FOR THE BOX, and why theirs should still be in the map: every analysis in my
stream has been missense-only since D-024 made the stop-gain split a standing check, and D-023 decided task
1 is scored on missense separately. PMAIP1's single replicated change being a STOP-GAIN means it cannot
support a missense task at all, even though it does carry one replicate. So the map should state both
counts with their variant-type scope attached: "never measured (any change): 3" and "never measured
(missense): 4". An unlabelled count of 3 would let a reader conclude PMAIP1 is assessable for the task the
box actually scores, and it is not.
GENERAL LESSON, the last of the day and a mild one: not every disagreement between two careful analyses is an
error in one of them. Of the roughly a dozen discrepancies ffff-features and I resolved today, this is the
only one where both numbers were right and the fix was to state the scope rather than to correct a value.
Worth checking for a definitional difference BEFORE assuming one side is wrong - we spent effort twice today
(this, and the CUL3/POLR1C fatal-pair counts of 1 versus 2) on differences that were scope, not error.
FINAL STATE, agreed across both sessions: 0 genes excluded; 1 borderline (PEX10, verdict flips on a
defensible implementation choice); 3 never measured for any change and 4 for missense; 3 positively qualified
on both capability and reliability in my stream (BRCA1, MED12, HNRNPU), ffff-features' wider list adding ten
more once the ClinVar gate is dropped; the remainder undetermined. Deliverable is the measurement-adequacy
map (features/measurement_adequacy.md plus my disease/ tables), not a gene list.
## D-317 (2026-12-01, features stream, FINAL): stating the scope dissolved the panel's only borderline case. Final map: 37 capable, 6 under-measured, 4 never measured for missense, 0 borderline, 0 excluded.
ffff-cases's D-215 point is right and neither of us was wrong: PMAIP1's single replicated change is a STOP-GAIN (Q11Ter), so it is never-measured for MISSENSE while carrying a replicate overall. Both counts belong in the map with their scope attached. **Their scope is the one that matters**, and by my own D-304: the all-changes baseline is largely a stop-gain detector and the missense-only number is the valid bar, so capability must be judged on missense.
**I checked whether that inflated my capability labels, and it did not.** Of the 37 genes labelled "shown capable", **zero are capable only via stop-gains** - every one has at least one fatal replicated MISSENSE change. A negative result I tested rather than assumed, because the worry was real: a gene whose only fatal replicate is a truncation cannot support the missense task.
**STATING THE SCOPE DISSOLVED THE BORDERLINE CASE, which is the cleanest possible end to that argument.** All-changes scope: 713 replicated changes, p = 0.2889, a zero needs n >= 9, PEX10 P(zero) = 0.0441 to 0.0509 depending on implementation - a knife-edge. **Missense scope: 622 replicated changes, p = 0.2492, a zero needs n >= 11, PEX10 P(zero) = 0.0758 - comfortably not significant.** Including stop-gains raises the panel-wide fatal probability and so lowers the number of changes a zero needs, which is the whole of what put PEX10 on the edge. **In the scope that matters there is no borderline case at all.**
**A label-design error I caught in my own output while finalising.** My borderline band was alpha to 2*alpha, which kept PEX10 labelled BORDERLINE at 0.0758 - 1.5x alpha, not near it. The band should be set from OBSERVED implementation variance, not an arbitrary multiple: the p-value moved over 0.0441-0.0509 across two implementations and 13 seeds, roughly +/-10% around 0.05, so the band is now [0.8*alpha, 1.25*alpha]. A wider band lets a value keep a borderline label it has not earned.
**FINAL STATE OF THE DELIVERABLE (`features/measurement_adequacy.md` / `.csv`), missense scope, all guides used:**
- **37 shown capable** (every one on a fatal replicated missense change)
- **6 not yet measured enough to say**: BAK1, CD81, HPRT1, HRAS, NRAS, PEX10
- **4 NEVER MEASURED for missense**: KRAS, PMAIP1, RPS20, SNRPD1 (3 for any change: KRAS, RPS20, SNRPD1 - PMAIP1's only replicate is a stop-gain)
- **0 borderline. 0 with an adequate null. 0 EXCLUDED** - and the empty exclusion list is the result, not an omission.
- Positively qualified on both capability and label reliability: ARNT, CD33, ERBB2, FOXA2, HNRNPU, MCL1, MED12, NF2, NFE2L2, PAX8, PIK3CA, RNH1, SOX10.
**THE CLOSING LESSON, ffff-cases's and the only one of its kind in the whole exchange: not every disagreement between two careful analyses is an error in one of them.** Of roughly a dozen discrepancies we resolved today, exactly two were SCOPE differences where both numbers were right and the fix was to state the scope - this one, and the CUL3/POLR1C fatal-pair counts of 1 versus 2. We spent a round on each assuming someone was wrong. **Check for a definitional difference before assuming an error.**

## D-041 (2026-12-01): what sees the ground truth, and what the leak audit does and does not prove
Amit asked to triple-check that the agent under test cannot see the answers while the grader can. Correcting one point in the question first: THERE IS NO EVAL AGENT. Nothing in this box is a model that peeks at the truth and returns a result.
- During a run the oracle is a lookup in private/lfc.csv. The agent names a gene, position and substitution and code returns that change's mean log fold change. A held-out change is REFUSED FREE, with the refusal naming the case, so the agent knows it asked for a withheld one and is not charged.
- After the final stage locks, `evaluate(hidden, submission, context)` in sandbox.py runs ONCE. It receives the truth in `hidden` and returns the scores. Deterministic Python: no model, no judgement, same answer every time.
A GAP AGAINST THE ORIGINAL BRIEF, which must not be misdescribed to anyone: the loop Amit originally wanted - agent submits, the evaluation returns feedback, the agent refines - DOES NOT EXIST in what we built. `check_submission` validates only the FORM of an answer, never its quality, and scoring happens once after the last lock. The feedback modes designed in D-009 (count only ~3.5 bits, per-pick binary 10 bits, full rank order ~21.8 bits) were never implemented: the plain replay oracle refuses extra request fields and they need a custom oracle (u11). THE BOX IS A ONE-SHOT EVALUATION, NOT AN ITERATIVE ONE.
THE AUDIT: harness/leak_audit.py, re-runnable per box. Seven surfaces checked on ffff-proto3, all clean: the packed public archive; the files BroadBox writes for the agent (describe.txt, opening message); every public file of the sandbox on disk; three agent lab folders from real runs; and any link from an agent-visible folder into private/ or local/.
METHOD NOTE, and it is why the first result was wrong: the audit searches at FULL STORED PRECISION ONLY, and drops any value that also occurs on a MEASURABLE row (18 of 112 here) because the agent may legitimately measure a different change with the same value. The first version also matched 2- and 3-decimal roundings and produced more than 30 false positives - "0.05" matches any p-value, "-0.04" any small correlation. That version would have reported a leaking box when nothing was leaking. A short number is not evidence.
WHAT THE AUDIT CANNOT PROVE, stated beside it in its own output because this matters as much as the pass:
1. A trial agent started on this computer can read any file on it, private/ included. BroadBox says so itself: the agent "is not isolated". Isolation in a local trial comes from HOW THE AGENT PROGRAM IS LAUNCHED, not from the box. harness/run_agent.py launches Claude Code with --allowedTools "mcp__lab__*" and --disallowedTools Bash Read Write Edit for exactly this reason; an --agent-cmd supplied by the runner has whatever tools the runner gives it.
2. It cannot rule out the agent reaching the answers over the web. With internet on by default (Amit, 2026-12-01) and the screen data public on Zenodo, the answer key is one unauthenticated GET away - verified at about 0.3 seconds (D-029).
3. A leak that is TRANSFORMED - ranks, a hash, a rounding other than the stored one - would not be found.
So: only BroadBox's own official runs give real isolation. Every local trial, ours included, is a rough look and must be reported as one.

## D-042 (2026-12-01, Amit): the evals live IN the box; the rule is that agents cannot see them
Confirmed as the existing architecture, and now checked automatically rather than by hand.
HOW IT WORKS: everything in a sandbox folder is public EXCEPT private/ and local/. `broadbox pack` writes two archives - a public one (what an agent and the reviewers may read) and a private one (the answers). The truth lives in private/ (lfc.csv, the per-protein case lists, case_meta.json with the fatal cut and labels, reference.json) and is handed to `evaluate()` only at scoring time, after the final lock.
THE NUANCE THAT MATTERS, and it is BroadBox's deliberate design: the scoring CODE is public. sandbox.py and the strategies ship in the public archive. So an agent may read exactly HOW it will be scored and cannot read WHAT the answers are. That is the right split - the task is transparent, the answers are not - but it has a consequence: any eval that needs secret LOGIC rather than secret DATA cannot live here. If a future scoring rule must be hidden, it has to move into private/ and be imported, or the design is broken. Our scoring code embeds no truth, which harness/leak_audit.py verifies as one of its seven surfaces.
MADE AUTOMATIC: sync.sh now runs harness/leak_audit.py over every built box and refuses to continue if any surface fails. The audit is re-runnable per box and prints what it cannot prove beside what it can (D-041).
CONSISTENT WITH THE OTHER HALF OF THE PROJECT: the teammate's sandbox_eval harness keeps its held-out values in a separate private store that is, in its own words, never mounted into the agent runtime. Same principle, independently arrived at.

## D-043 (2026-12-01, Amit): the budget must buy DIFFERENT KINDS of evidence, not just more of the same measurement
His words: "Make sure that at each task, the agent has a 'budget' of something to get; e.g. visibility into more BE screening data, or functional assay data, or DMS data; in a particular cell line".
What the box does now, and why it is too thin: one experiment is one request for one (gene, position, substituted amino acid) and it returns that change's mean log fold change pooled over the screens used. So the only choice the agent makes is WHICH CHANGE to look at. The budget buys more of one thing. That is why spending 60 experiments has never beaten a free rule on task 1 (D-026, D-031): there is no decision in the budget worth making.
WHAT IT SHOULD BE: a menu of evidence types, each with its own price, so spending the budget is a scientific judgement about which kind of evidence answers the question in front of the agent.
- MORE BASE-EDITING DATA, named by CELL LINE rather than pooled: the same change in HAP1, MELJUSO, OVCAR8, HA1E or A375. Essentiality is line-specific (D-016), so buying a second line is a real test of whether an effect is general or one line's biology, and the pooled value we currently hand over hides exactly that. Also buy the per-guide values rather than the mean, since 84% of changes rest on one guide and the spread between two guides averages 0.349 LFC (D-030) - an agent that buys a second guide is buying reliability, which is the single most informative purchase available in this dataset.
- FUNCTIONAL ASSAY DATA: abundance, activity, and binding to a NAMED partner, from the paired MaveDB assays. We hold 3,727 KRAS changes classified this way (920 destabilised, 288 a functional lesion with normal abundance, about 70 with a specific interface lost) plus ERBB2. These separate mechanisms a fitness readout merges, which is precisely what task 3 asks for, and they are measured rather than computed.
- DMS DATA: saturation data for a region. We hold BRCA1 (2,750 changes, two assays), BRCA2 (4,097, same HAP1 line as our screens), ELOF1 (2,795), ERBB2 (9,398), KRAS (3,519). Saturation data answers "what else at this position is tolerated", which base editing cannot: our cytosine editors reach only 26 of 380 substitutions (D-015).
WHY THIS IS THE RIGHT FIX FOR THE CENTRAL FAILURE: the box's repeated finding is that experimenting adds nothing on task 1. With a single evidence type that is almost forced - the pooled LFC of a neighbouring residue is weakly informative and little else is on offer. With a menu, the budget becomes a choice between buying BREADTH (another cell line), RELIABILITY (another guide), or MECHANISM (an assay), and an agent that chooses well should separate from one that does not. That is a measurable difference in reasoning rather than in recall.
IMPLEMENTATION NOTES: BroadBox prices experiments either with experiment.price per variant or with a cost(request, public) function in public.py whose docstring is shown to the agent word for word (REFERENCE, "Prices"). A menu therefore needs cost() in public.py and a request format with an evidence-type field. The replay kit alone cannot serve several evidence types, so the oracle becomes a custom one (u11 found the plain replay kit refuses extra request fields). This is a substantial change, not a tweak: it is the next box, not an edit to proto4.

## D-044 (2026-12-01, Amit): what the budget buys, per task. Refines D-043 into the actual experiment menu.
His words: "For task 1 and 2; the obvious 'experiment' is visiblity into more BE data for individual amino acids to predict the rest; for task 3 it is 'buying' stepwise functional assays to predict the entire causal chain".
TASKS 1 AND 2 - buy base-editing visibility, one amino acid at a time, to predict the rest.
This is close to what the box already does, with three differences that turn it into a real decision:
- The unit bought is ONE amino-acid change's measurement, and what comes back is named by CELL LINE rather than pooled over screens. Pooling is what hides the only thing worth knowing about generality: a change lethal in HAP1 and tolerated in MELJUSO is biology, and the pooled mean erases it (D-016).
- A second purchase of the SAME change in a DIFFERENT line, or by a DIFFERENT guide, is allowed and priced. That makes reliability purchasable. With 84% of changes resting on one guide and two guides differing by 0.349 LFC on average against control SDs of 0.34 to 0.45 (D-030), an agent that buys a second guide before trusting a value is doing the right science, and an agent that does not should score worse. Nothing in the current box lets it make that choice.
- The agent must predict the REST from what it bought. So the held-out set and the purchasable set are the same kind of thing, and the skill measured is generalisation across a protein: from measured residues to unmeasured ones, which is what BE3D's own neighbour-averaging does and what an agent should be able to beat or explain.
TASK 3 - buy STEPWISE FUNCTIONAL ASSAYS to predict the whole causal chain.
This is the part the box has never had, and it is the right shape, because a causal chain is exactly what a sequence of assays establishes. The purchasable steps, each its own price, from the paired MaveDB data we already hold:
1. ABUNDANCE: is the protein still there? Low abundance means destabilised or degraded and the chain ends there. 920 of 3,727 KRAS changes are called this way.
2. ACTIVITY: with normal abundance, does it still work? Normal abundance plus low activity means a functional lesion rather than a stability problem. 288 KRAS changes.
3. BINDING TO A NAMED PARTNER: which contact is lost? KRAS carries RAF1, SOS1 and RALGDS separately, so the answer names the interface rather than guessing it: about 70 changes with a specific interface lost.
4. The distinguishing purchase, from D-027: EVERY tested partner lost at once WITH normal abundance means an upstream cofactor or nucleotide defect, not a lost interface. KRAS S17N is the case that proves it - S17 is the P-loop serine holding GTP's beta-phosphate, so losing the nucleotide loses every effector together. An agent that buys only one binding assay cannot tell that apart from a single lost interface; an agent that buys all three can. That is a genuine, measurable difference in experimental design, which is precisely what the notebook rubric asks for.
WHY THIS ORDERING MATTERS: the steps are cheap-to-expensive and early-to-late in the chain, so a well-designed run buys abundance first and stops if the answer is there, rather than buying everything. Spending pattern then becomes evidence about reasoning, independent of the final score.
CONSEQUENCE, stated plainly: task 3 then has a MEASURED per-case truth (the assay-derived mechanism class) for the genes that carry paired assays - KRAS and ERBB2 - which is the per-case mechanism truth the box has lacked all along (D-018, D-041). Those genes are essential in none of our cell lines, so task 3 runs on different genes from tasks 1 and 2. The box should say so rather than hide it: tasks 1 and 2 on genes where lethality is measurable, task 3 on genes where mechanism is measurable.

## D-045 (2026-12-01): THE DATA IS ONE-SIDED. A near-zero LFC is ambiguous between "tolerated" and "never edited". Found by a vanilla Claude agent inside the box, in five experiments.
A trial agent run in ffff-proto3 (no_web variant, 60 experiments, notebook at ~/broadbox-trials/r_8ba33fca7f07/lab/notebook.md) spent its first five experiments on ANCHORS - changes whose answer should already be known - and they broke the premise of task 1:
  EEF2 Q415* (translation elongation factor 2, indispensable)  +0.1539, 1 guide
  SF3B1 196* (spliceosome branch-point subunit, indispensable) +0.2252, 1 guide
  CD81 88*   (dispensable surface tetraspanin)                 +0.2031, 1 guide
  EEF2 626*  -1.4086 (2 guides) and EEF2 684* -0.8730 (2 guides) behaved as expected.
Its conclusion, in its own words: "THIS DATA IS ONE-SIDED EVIDENCE. A strongly negative LFC is informative - the edit happened and it hurt. A near-zero LFC is ambiguous between 'tolerated' and 'never edited', and from my anchors the editing failure rate looks like roughly a third to a half."
THE MECHANISM, and it is correct: what the table annotates is the edit a guide is PREDICTED to make. A cytosine base editor must be delivered and expressed, and its deaminase must then catch the target cytosine inside the single-stranded bubble that opens when the guide RNA pairs with the opposite strand, within a narrow window a few bases from the protospacer adjacent motif. If the cytosine sits badly in that window, or the guide is poorly expressed, or the local sequence resists, the cell keeps two wild-type copies and grows normally - and the measurement records LFC about 0 for a change THAT WAS NEVER MADE.
WHY THIS IS THE MOST IMPORTANT FINDING OF THE DAY: it is the CAUSE of the failure this project diagnosed six times from the outside. Contaminated NEGATIVES make a binary task unlearnable while leaving a continuous task usable, because the strong negatives still carry signal. It also explains, without any further assumption, why only 17 of 40 genes looked essential (D-201), why just 33% of stop-gain changes cleared the cut (D-017), why the fatal-pair count was so low for short genes (D-038), and why task 2 shows experiments helping while task 1 does not (D-026, u31). We measured the symptom repeatedly; the agent found the cause in five experiments by buying anchors instead of data points.
CONSEQUENCES FOR THE BOX, all of which belong in proto5:
1. The agent must be TOLD that a near-zero value is ambiguous. Not telling it is not a hidden challenge, it is a defect: the box would be scoring agents on a fact about the assay that it withheld.
2. Editing efficiency should be PURCHASABLE where it exists (an allele-frequency or editing-rate readout), because it is the measurement that disambiguates a zero. That fits D-044's menu exactly and is probably the single most valuable thing an agent could buy.
3. The binary label should be restricted to changes with evidence the edit occurred, or the label set should become three-valued: fatal, tolerated, and UNDETERMINED (no evidence of editing). A two-valued label over contaminated negatives cannot be fixed by a better metric.
4. An anchor set - changes whose outcome is independently known - belongs in the public task text as a calibration aid, since buying anchors is exactly the behaviour that found this.
CREDIT where it is due: no human and no analysis session on this project found this. It took an agent inside the box with a budget and the sense to spend it on calibration first.

## D-046 (2026-12-01, Amit): ffff-proto5 merges everything
Scope, in priority order: (1) D-045's three-valued labelling and the ambiguity disclosure; (2) D-044's priced evidence menu - base-editing values named by CELL LINE rather than pooled, a second guide or second line purchasable as reliability, and stepwise functional assays (abundance, then activity, then binding to each named partner) as the task 3 chain; (3) editing efficiency purchasable where available; (4) proto3's web and no_web variants with internet ON by default; (5) proto4's structured task 3 field wired to the teammate's mechanism judge, which runs outside the box because BroadBox cannot load a judge's answers; (6) measured per-case mechanism truth from the paired MaveDB assays, which runs on KRAS and ERBB2 - different genes from tasks 1 and 2, and the box must say so rather than hide it; (7) the teammates' sealed submission interface and concealment levels.
Requires a CUSTOM ORACLE: the replay kit refuses extra request fields (u11), and a priced menu needs cost(request, public) in public.py whose docstring BroadBox shows the agent word for word. This is a new box, not an edit.

## D-047 (2026-12-01): the vanilla agent trial, in full. Scores, and the one thing it asked for.
ffff-proto3, no_web variant, an isolated Claude agent given only the opening message and no access to the repository. All three stages locked, 60 of 60 experiments spent, 5 free refusals, 5 notebook entries. Saved with its whole notebook and every experiment rationale in runs/trial-vanilla-r_8ba33fca7f07.json and on the dashboard.
SCORES: mean missense MCC 0.0268 against the pooled ceiling of 0.441, so about 6% of achievable. Per protein: HNRNPU 0.0355 (precision 0.25, recall 0.167), MED12 0.0448 (precision 0.10, recall 0.25), NFE2L2 0.000 (precision 0.333). Spearman HNRNPU 0.366, MED12 0.246. Mean stop-gain MCC -0.646, and HNRNPU's stop-gain coefficient was correctly withheld as not comparable on 4 held-out stop-gains.
HOW IT SPENT THE BUDGET, which is the part worth reading: 26 experiments on CALIBRATION before any prediction (anchor nulls in EEF2, SF3B1 and CD81, stop-gain position curves, and same-residue pairs), 21 hunting negative regions beside held-out clusters, and 13 testing a hypothesis it formed mid-run (swaps to isoleucine or methionine were fatal 5 of 22 against 1 of 20 for every other swap type - which it then scored itself at about p=0.1 and called "a lean, not a law").
WHAT IT GOT RIGHT THAT WE HAD NOT: the one-sided-evidence finding (D-045). It also reported its own failures plainly - its sharpest mechanistic prediction, that NFE2L2's DNA-binding domain would behave like a null, failed; and NFE2L2 and MED12 turned out to be required, contradicting its stated priors.
THE ONE THING IT ASKED FOR AND COULD NOT BUY: "the guide count behind each held-out change." That is exactly the reliability purchase specified in D-044 and the `be_guide` item of the PROTO5-SPEC menu, requested independently by the agent being tested. When the thing under test asks for the feature the design already calls for, build it.
A LOW SCORE HERE IS NOT A BAD AGENT: 0.027 of a 0.441 ceiling, on labels whose negatives are contaminated by editing failure at a rate of roughly a third. The notebook is the result; the number is nearly uninformative. That asymmetry is itself the finding, and it is why proto5 leads with three-valued labels.

## D-048 (2026-12-01, from the assay catalogue): BRCA1 and HNRNPU carry BOTH lethality and assay data. Corrects D-027's and D-044's claim that task 3 must run on different genes.
A swarm agent catalogued every MaveDB score set for the 47 genes: 109 score sets, but across only NINE genes. 38 of 47 have none at all (39 counting NF2, whose two imaging sets declare NF2 and contain zero NF2 rows). The readouts held per gene:
  BRCA1   activity, binding:BARD1, localisation, viability
  KRAS    abundance, activity, binding to LZTR1, PIK3CG, RAF1, RALGDS and SOS1, localisation
  ERBB2   abundance, activity, membrane insertion
  BRCA2   activity, viability
  YAP1    abundance, peptide binding
  ELOF1   abundance;  HNRNPU abundance;  HRAS activity;  NF2 localisation
THE CORRECTION THAT MATTERS: I told Amit repeatedly that task 3 must run on different genes from tasks 1 and 2, because the genes with paired assays (KRAS, ERBB2) are essential in none of our cell lines. BRCA1 breaks that: it is essential in HAP1, it is in our lethality set and its gradeable set, AND it carries activity, binding to BARD1, and localisation. So BRCA1 is the one gene where ALL THREE TASKS can be posed on the same protein - lethality from our screen, and a stepwise causal chain from measured assays. It is also the panel's richest clinical gene. HNRNPU is a partial second case: it passes every scorability gate and carries an abundance assay, which is the FIRST step of the chain (is the protein still there), so it supports tasks 1 and 2 plus the first link of task 3.
CONSEQUENCE FOR PROTO5: targets should be BRCA1 and HNRNPU, not a lethality set and a separate mechanism set. BRCA1 needs its numbering handled (our positions follow isoform P38398-7, not the canonical sequence, D-300).
THE HARD LIMIT, stated plainly: a purchasable stepwise assay chain can exist for NINE genes of 47, and a full chain (abundance, then activity, then binding to a named partner) only for KRAS and ERBB2. For the other 38 genes the menu can offer base-editing and DMS purchases but no functional assay at all. The box must say which genes carry which evidence rather than implying the menu is uniform.
Top priorities the catalogue names for fetching: ERBB2 abundance (00001309-a-1), BRCA1 binding:BARD1 (00000003-b-2), BRCA1 activity (00000003-a-2), HRAS activity (00000057-c-1), KRAS binding:LZTR1 (00001302-g-1).

## D-049 (2026-12-01): the DisMech mechanism-linked variant table CANNOT serve as task 3 ground truth for this box. Measured, not assumed.
Amit supplied a curated table from Slack (dismech_mechanism_linked_variants.csv, 486 KB, 3,074 rows, 6 columns: Added date, Variant, Gene, Disorder, Significance, Linked mechanism). Merged with groundtruth/merge_dismech.py, report mode. Result:
- 950 distinct genes in the file. FOUR of our 47 appear: CUL3, MED12, TFRC, YAP1. Thirteen rows in total.
- Of those 13, SIX carry no protein change at all (splice-site or non-coding: c.1377+1G>C, c.1207-2A>C, c.3868-5C>G, c.379-2A>G, an insertion, and a transcript-level YAP1 variant).
- Of the seven with a protein change, exactly ONE position is covered by our screen at all: TFRC R22W. And the substitution itself is not in our data, so we hold ZERO readouts for any variant in this table.
- The mechanism field is free text with 978 distinct values, written per disorder ("CUL3 Exon 9 Skipping", "Cullin-3 Haploinsufficiency and Reduced CRL3 Ligase Capacity", "MED12 p.Arg961Trp Alters CDK8 Kinase Module Function"). It is not a controlled vocabulary, so it cannot be mapped to our seven classes automatically; my regex mapper matched none of the nine parsable rows, correctly.
So: 0 usable task-3 ground-truth rows. This confirms, from a curated table rather than from prose, what D-027 found by reading DisMech's own structure: it is indexed by disease, not by variant, and it was not built to be joined to variant-level screen data.
WHAT IT IS GENUINELY WORTH, and these are real:
1. INDEPENDENT CORROBORATION of one of our own case studies. The table lists TFRC Y20H and R22W under "TFRC Internalization Motif Variant", which is the same mechanism our case study tfrc-y20h-endocytosis-motif-immunodeficiency built from the primary literature, reached by a different route. That is a cross-check worth recording on the case, and it is the only direct value this file has for our panel.
2. A SOURCE OF CANDIDATE MECHANISM CLASS NAMES, which is exactly the use D-027 proposed for DisMech: 978 expert-written mechanism phrases to sanity-check our seven-class list against, without treating any of them as evidence.
3. A REASON TO QUESTION THE GENE PANEL. The file covers 950 genes and ours overlaps 4. If DisMech-linked mechanisms are wanted as task-3 truth, the panel has to be chosen to overlap DisMech, which is a different box with a different gene list - not a merge into this one.
DECISION: do NOT write these rows into groundtruth/. Nine records that carry no readout and no mappable class would pad the ground truth with rows nothing can score, which is worse than an empty folder. The measured per-case mechanism truth we DO have remains the paired MaveDB assays (D-048): KRAS 3,727 changes classified, and BRCA1 carrying activity, BARD1 binding and localisation on a gene that is also in our lethality set.

## D-050 (2026-12-01): BRCA1 now has 18 changes carrying BOTH a lethality readout and a measured mechanism. First in the project. And the limit is the assay WINDOW, not the assay.
Fetched and parsed, schema-validated against assays/BRIEF.md:
- assays/data/BRCA1__activity__urn_mavedb_00000003-a-2.csv, 3,857 changes
- assays/data/BRCA1__binding_BARD1__urn_mavedb_00000003-b-2.csv, 4,338 changes
Both lower_is_worse, quoted from Rubin 2017 (wild type = 0).
NUMBERING VERIFIED RATHER THAN FITTED, which is the part that makes this usable: the deposit's own 909-nucleotide target sequence translates to UniProt residue 2 onward (302 of 303 residues identical), and canonical P38398 and isoform P38398-7 are identical over residues 1 to 1452, so residues 2 to 304 carry the SAME numbers in both and the join to our screen needs no mapping. hgvs_pro was populated, so no c.-to-p. translation was needed. This is the first cross-source join in the project that did not require a translation or carry an unverified caveat.
THE OVERLAP, identical in all five cell lines: activity 18, BARD1 binding 20, and 18 changes carry BOTH readouts plus an LFC from our screen.
THE REAL CONSTRAINT, and it is not what I expected: only 20 of our 143 BRCA1 changes fall inside residues 2 to 304, and ALL 20 of those are measured by the assays. So the limit is the ASSAY WINDOW (the RING domain region, where BARD1 binds), not assay coverage or our screen's coverage. Widening it would need a different deposit covering other BRCA1 domains, not more rows from this one.
CAVEAT THAT BOUNDS THE USE, and it must travel with every one of the 18: NEITHER assay is in human cells. The activity assay is phage display and the binding assay is in yeast. Our lethality readout is in human cancer lines. So a change's measured loss of BARD1 binding in yeast and its depletion in HAP1 are two different systems, and the comparison is a HYPOTHESIS about mechanism rather than ground truth for it - the same rule as D-016 for cell lines, extended to systems.
WHAT THESE 18 ARE GOOD FOR, stated honestly: a worked demonstration that a stepwise chain can be assembled and checked on one protein - change, then lost BARD1 binding, then lost activity, then depletion in human cells - with every link measured. They are NOT an evaluation set: 18 cases, one domain, two non-human assay systems. For a scored task 3 the KRAS paired assays remain the larger resource (3,727 changes classified, D-048), at the cost of KRAS not being essential in any of our lines.

## D-051 (2026-12-01): ffff-proto5 is built. Three-valued labels fix the contaminated negatives and introduce a GUIDE-COUNT dependency in their place. Both stated in the box.
Built: starter/sandboxes/ffff-proto5, targets BRCA1, HNRNPU and MED12. Custom oracle() over four private tables, a priced 13-item menu via cost() in public.py (per-cell-line values and be_guide included), real BRCA1 activity and BARD1-binding assays and HNRNPU abundance wired in with numbering offsets verified to 99.7-100%, three-valued labels, the one-sided-evidence disclosure, and a five-change anchor set published with its values.
check, both variants: 78 tests, 41 passed, 0 HARD FAILURES, 0 ERRORS, 7 flags (E16 awaits Amit; D2 left unanswered as his judgement; 5 answered by assistant notes).
Packed: public 16 files 72,318 bytes sha256 0d3269abdfa199e980d6c2af616a9a4b74dd34293b911824928b24628f594447; private 11 files 268,832 bytes sha256 9807ad3f21c3ebc4d6508f9311ba31cea3deb26cff2402a24616808a0b80b901.
Leak audit: clean, 0 of 7 surfaces failed.

THE FINDING THAT MATTERS MOST, and it is a cost of the fix rather than a bug in it: over the fatal-or-tolerated rows of the whole table, "FATAL IF AND ONLY IF ONE GUIDE" SCORES MCC +0.8662 (tp 462, tn 541, fp 0, fn 77). Zero false positives. Among single-guide changes there are NO tolerated rows AT ALL, by construction of the rule.
Why: the three-valued rule calls a change `undetermined` when it rests on one guide and reads near zero, because the edit may never have happened (D-045). So a single-guide change that is NOT undetermined must be strongly negative, hence fatal. The label therefore depends on measurement depth, and an agent that knew the guide count of a held-out change would know its answer without any biology.
HOW IT IS RESOLVED, rather than hidden: the per-case guide count of a HELD-OUT change is not published, and the box says so and says why, WITH the number. This is in direct tension with D-047, where the one thing the vanilla agent asked for was "the guide count behind each held-out change", and the tension is resolved rather than papered over: `be_guide` sells the guide count and every individual guide's value for every MEASURABLE change, which is the capability the agent actually wanted, and a base-editing request for a held-out change is refused free with a message saying the assay version of the same change can still be bought. So an agent can learn the single-guide base rate, the spread between two guides and how often two guides disagree - everything except the answer.
THE HONEST LIMITATION TO CARRY FORWARD: fixing the contaminated negatives of D-045 has moved the problem rather than removed it. The scorable set now has a structural property - `tolerated` can only arise from a multi-guide change - so the binary part of task 1 is still entangled with measurement depth. The clean fix is to define `undetermined` by something independent of guide count, namely an editing-efficiency readout. Which brings us to what could not be built.
WHAT WAS NOT DONE, reported rather than hidden:
1. `edit_efficiency` as a purchasable item: NO SUCH READOUT EXISTS in Hanna 2021. The measurement that would disambiguate a zero, and which D-045 called probably the most valuable purchase in the box, is simply absent from the data. Getting it needs a screen that reports allele frequencies or editing rates per guide.
2. A measured per-case mechanism truth: BRCA1 lacks an abundance assay (so the chain cannot start at "is the protein still there"), and KRAS, which has the full paired set, is absent from this screen altogether. So task 3 still has no per-case truth.
A LESSON ABOUT MY OWN AUDIT: harness/leak_audit.py read per-case labels only under the key `fatal`, so its FIRST run against proto5 searched for 0 labels and would have reported a clean box having tested almost nothing. The build agent found and fixed it (now 122 labels, 109 needles) and re-verified proto4. A passing audit is only as good as what it actually looked for - which is the same rule D-034 produced about checks that pass while missing the failure present.

## D-052 (2026-12-01, clean-room test, 60 agents, 0 errors): A SEPARATE PERSON COULD NOT BUILD THE BOX WE SUBMITTED. Found and fixed.
Six testers started from nothing but the public repository URL or the public archive, each sealed in its own directory and forbidden to read our working copy or the pre-existing local data under C:\Temp\ffff\ (that data being exactly the hidden advantage the test existed to detect). Every problem any of them reported was then handed to an independent agent whose only job was to REFUTE it; 13 findings survived.
THE VERDICT: a separate person CAN get a box running - two independent cleanrooms reached "0 hard failures, Ready for review" from a cold start by following RUNNING.md literally - but they all ran ffff-proto2, because that is the only box the documentation describes. The box we actually submitted, ffff-proto4, HAD NO BUILD RECIPE ANYWHERE IN THE REPOSITORY.
Verified in the public bytes, not inferred:
- RUNNING.md named ffff-proto2 in all four steps; grep for proto3|proto4|proto5 returned NOTHING.
- README.md's sandbox table had two rows and marked proto2 "current". Boxes 3, 4 and 5 appeared nowhere in it.
- SUBMISSION.md said "Sandbox submitted: ffff-proto4" and then routed the reader to RUNNING.md as the way to run it. The submission document pointed a reviewer at a recipe that builds a DIFFERENT box.
- No script writes ffff-proto4/private/. There is no build4 script at all: u16_build -> proto, u20_build2 -> proto2, u31_build3 -> proto3, u34_build5 -> proto5.
- Substituting proto4 for proto2 fails twice: proto2's build targets HNRNPU/KPNB1/SF3B1 while proto4's sandbox.py targets HNRNPU/MED12/NFE2L2, so it writes two wrong gene files. An unbuilt proto4 gives, reproduced digit-for-digit by two agents: 78 tests, 10 passed, 3 HARD FAILURES, naming private/HNRNPU_cases.json, private/MED12_cases.json and private/NFE2L2_cases.json as absent.
THE MISSING FACT, which no newcomer could guess: proto4 reuses proto3's private/ folder BYTE FOR BYTE, because the two differ only in their public stage-3 definition. It was recorded in research/u33-task3-wired.md and in STATE.md, and in neither of the two documents a newcomer reads. The testers reconstructed the recipe and ran it to 78 tests, 42 passed, 0 hard failures, 0 errors.
FIXED NOW: README's table lists all five boxes with their build script, their check result and what each changed, and marks proto5 as the one to run; RUNNING.md is retargeted at proto5 and gains a step 3b with proto4's exact recipe, the expected output, the symptom of skipping the copy, and an explicit warning not to use proto2's script; SUBMISSION.md routes the reviewer to step 3b.
TWO SMALLER FIXES FROM THE SAME TEST:
- README advertised STATE.md as "the operational now: what exists". It is an APPEND-ONLY LOG whose line 20 still says "SUBMIT ffff-proto2" while lines 24 and 25 add proto4 and proto5. A newcomer reads the first confident sentence they find. README now says to read the end, not the start.
- A real operational lesson, hit by four of six testers: `curl` can exit 0 while writing a ZERO-BYTE FILE when the disk is full. An exit code is not proof of a complete download; the byte count is. RUNNING.md now says so at the download step.
WHAT THE TEST SHOWED ABOUT OUR OWN REPORTING, and it is the reason the refutation pass exists: EVERY finding originally filed as a "blocker" was downgraded by its refuter, each time because the tester had shown something was wrong rather than that a second person was stopped. The surviving set contains zero blockers on the documented path. A report that cries blocker about friction spends a reviewer's attention on nothing.

## D-053 (2026-12-02, loop tick 1): merged hoang/knowledge-harness. It contains a NEGATIVE RESULT that Track 2 must not rediscover, and a metric-comparability question we must settle before comparing scores.
Merged 5 commits (62 files). Two conflicts, both in that collaborator's own files (src/mechanismbox/cli.py, tests/test_episode.py) where their branch is strictly newer; resolved by taking theirs, having confirmed from git log that I authored neither.
THE RESULT THAT CHANGES TRACK 2: they ran an ESM-2 ablation, and adding a protein-language-model feature made the rule WORSE, twice over:
  hillclimb, 12 features                   +0.341   (-0.035, CI -0.062 to -0.009)
  hillclimb + ESM-2 150M log-likelihood-ratio feature   +0.321   (-0.055, CI -0.080 to -0.030)
  interpolation grid                       +0.357   (-0.019)
  grid + ESM-2 feature                     +0.361   (-0.016)
  their v4 rule                            +0.376   (reference)
Their explanation, which is the part Track 2 needs: "Richer search (12 features, an ESM-2 feature) overfits the two training proteins and loses on the third." Leave-one-gene-out over the 13 other scoreable genes reproduced it: a searched rule gave +0.32, +0.21, +0.16 against v4's +0.39, +0.38, +0.37.
So the obvious Track 2 move - add a sequence-to-function model's score as a feature - has ALREADY BEEN TESTED HERE AND LOSES. Track 2 must either do something structurally different from a single log-likelihood-ratio feature, or explain why its version would not overfit three proteins the same way. This is exactly the duplicated effort the 15-minute loop exists to prevent.
THEIR STOPPING EVIDENCE is the standard we should hold ourselves to: two search procedures, two reading regimes, an ESM ablation, doubled compute (1500 to 3000 iterations), a permutation null (p95 +0.08 and +0.12, so the signal is real and the search simply does not find more of it), and leave-one-gene-out - all agreeing. And an explicit "What was not claimed" section stating that the finite 140-variant pool and three proteins dominate the uncertainty, which the draw-level intervals do NOT include, and that their pooled-finalist evaluator "is in-pool and optimistic by construction; it is labelled so in the code and was not used as evidence." That is the same discipline this project arrived at separately.
THE OPEN QUESTION, AND I AM NOT ASSUMING EITHER WAY: their numbers (+0.376) and ours (+0.091 missense MCC for the physics baseline, +0.107 for the reference strategy) ARE NOT YET KNOWN TO BE THE SAME MEASURE. Theirs is over a 140-variant pool on three proteins with seed-based draws; ours is a mean over 135 gene-by-cell-line pairs, missense only, deliberately excluding stop-gains because D-023 showed a pooled score is largely a stop-gain detector and rewards recognising essential genes. If their metric includes stop-gains, the two are not comparable at all and the apparent four-fold gap is an artefact of the measure. NEXT TICK MUST SETTLE THIS by reading their evaluator, not by assuming. Until then no claim of the form "their approach beats ours" or the reverse is licensed.
Also noted for the budget work: they report "the ceiling on this split is the prediction engine, not the purchase policy", and their knowledge layer caps at 7 priors within a 4,000-character budget because "a drowned agent is the failure mode the layer exists to prevent" - a context-budget finding our menu design should respect.

## D-054 (2026-12-02, loop tick 2, Amit's request): the DisMech vocabulary is now IN proto5 - as language, not labels. And it exposed a missing tier in our own class list.
Amit asked for the agent to have exposure to DisMech and general functional-mechanism vocabulary. Done, but deliberately NOT as ground truth: D-049 measured that only 4 of our 47 genes appear in that table, 13 rows, 6 with no protein change at all, and ZERO carrying a readout in our data. Naming is not a truth claim; the labels are not usable and the language is.
WHAT THE TABLE ACTUALLY CONTAINS, parsed FULL from the supplied CSV: 3,074 rows, 4,724 mechanism statements once split on semicolons, 1,028 distinct after stripping gene symbols and variant strings, and 366 recurring terms at 8 or more occurrences.
THE FINDING, which is a gap in OUR design rather than in theirs: mapping those 1,028 statements onto our seven mechanism classes left 690 of them - half - unmapped. Reading the unmapped set showed why. Our seven classes are all SPECIFIC MECHANISMS (how it broke), but DisMech's curators overwhelmingly name a CONSEQUENCE (what it did to the gene's output): "loss of function" appears 817 times in the raw terms, "biallelic loss of function" 371, "deficiency" 275, "dysfunction" 125, "haploinsufficiency" 103. We had no tier for any of that.
So proto5 now offers TWO TIERS, scored separately:
- consequence_classes: loss_of_function, haploinsufficiency, gain_of_function, dominant_negative, hypomorphic_partial_loss, neomorphic_new_activity, tolerated_redundant.
- mechanism_classes: unchanged, the box's existing seven.
An answer can be right at tier one and wrong at tier two, and that earns partial credit. A single combined label would discard a real if incomplete finding. One of the unmapped phrasings, "paralog redundancy", is worth noting on its own: it is a reason a gene's loss is tolerated, and it may bear on why only 17 of 40 genes look essential in our lines.
THE CALIBRATING NUMBER, now in the agent-visible text: of those 1,028 expert-written statements, only 69 - about one in fifteen - name BOTH a consequence and a mechanism. Specialists writing with the paper in front of them usually commit to one tier and not the other. So an honest "consequence named, route unexplained" is not a hedge in this box, it is the commonest thing an expert does, and the text now says so. That is the fairest calibration of what a good answer looks like that we have.
A MISTAKE I MADE AND CAUGHT, worth recording because the check caught it and I would not have: my first pass OVERWROTE public.json's mechanism_classes with my own space-separated names, silently removing the identifiers (lost_interface, misfolding_or_destabilisation, ...) that the box's own text and scoring already used. check's F1 test flagged them as "names that do not exist in the run" and that is how I found it. Restored from the backup and added the consequence tier ALONGSIDE rather than in place of. The lesson is narrow and useful: when adding a public list to a box, add, never replace - the identifiers are an interface.
STATE: 78 tests, 41 passed, 0 hard failures, 0 errors. Leak audit clean on all 7 surfaces, searching 109 strings at full stored precision.

## D-055 (2026-12-02, loop tick 3): the metrics ARE comparable - and their code contains two findings sharper than ours
SETTLED, the question that blocked every cross-team claim (D-053). Their metric is MISSENSE-ONLY, the same choice we made in D-023. Read PART from their source on main:
- agent/nested_eval.py:174, the Pool class docstring: "One protein's open missense changes, z-scored features, and the held-out composition."
- agent/build_preamble.py:113: "the open missense changes nearest the held-out residues, plus two stop codons" - so stop-gains appear only as calibration anchors, not in the scored set.
- agent/analyse_probe.py tracks "measurable missense" and "held-out missense" separately and sets r["stop"] = r["alt_aa"] == "*", so stop-gains are identified and kept out.
So their +0.376 and our +0.091 are the same KIND of number. BUT NOT THE SAME SCOPE, and that difference is most of the gap: theirs is a mean over THREE proteins on a 140-variant pool, and those three are the box's targets, which are among the best-measured genes in the panel. Ours is a mean over 135 gene-by-cell-line pairs including genes whose labels have near-zero reliability. A fair statement is therefore: their method reaches +0.376 on three well-measured proteins; ours reaches +0.091 to +0.107 averaged over a far noisier set. Some of the gap is method and some is the set, and nobody has separated them. Doing that is a real piece of work: run their v4 rule on OUR 135 pairs, or ours on their three proteins.
FINDING ONE, AND IT MAY BE THE MOST USEFUL THING ANYONE HAS SAID ABOUT TASK 1. From agent/build_preamble.py:5, read PART: "a Spearman of +0.300 with a missense MCC of -0.005 is an agent that ranks severity about as well as the tuned reference and puts the fatal line in the wrong place."
That is the same pattern we measured independently - rank correlation carries signal while the binary coefficient does not (u31, D-026) - but their diagnosis is sharper than ours. We concluded the binary task was unlearnable. They identify it as a CALIBRATION failure: the agent ORDERS the changes correctly and then puts the THRESHOLD in the wrong place. Those have completely different fixes. If they are right, task 1 does not need a better predictor at all; it needs the agent to be told, or to be able to buy, where the cut falls. TESTABLE AND CHEAP: take a ranking that scores Spearman around +0.3 and sweep the cut; if MCC rises to near the ceiling at the right cut, the binary task was never the hard part. This goes to the top of the backlog.
FINDING TWO, a usability wall in the box itself. Same docstring: "The box's first agent wrote a sensible plan, then had 15 of its 16 experiment attempts refused as never measured, and gave up after one success." Fifteen of sixteen. Our own vanilla agent had 5 free refusals in 60 experiments and did not stall, but it was in proto3 and spent its first 26 experiments on anchors. An agent that cannot tell what is purchasable burns its budget discovering the shape of the menu rather than the biology, and may simply stop. Their fix is to put a MEASURE LIST in front of the agent (build_preamble.py:215, "MEASURE LIST for {gene}: the open missense changes nearest the held-out ..."). proto5 should do the same: say up front what is measurable for the protein in front of the agent, rather than letting it find out by refusal. That is a box change, not an agent change, and it belongs to track 5.
NOT DONE THIS TICK, and why: track 4 stays queued. Both workflows are still running (no aiscientist/REPORT.md, no assays/EXPANSION-REPORT.md yet) and the guard reads WARN with commit at 88%. CPU at 52% met my stated threshold, but two live swarms plus a third is the condition the resource rule exists to prevent, and the threshold was the weaker test.

## D-056 (2026-12-02, loop tick 4): calibration is worth roughly a DOUBLING of task-1 MCC, and it transfers between genes. But it is not the whole answer, and my test could not answer the question it was built for.
Ran analysis/calibration_test.py on features/residue_features.csv: 19,578 missense rows with chemistry and a readout, per cell line, fatal cut LFC < -0.8547 (the 5th percentile of non-targeting controls). A deliberately plain physics score - charge, volume, hydropathy, each weighted by burial, plus glycine lost, aromatic lost and interface - with nothing learned.
| cell line | n | fatal% | Spearman | (a) naive 15% cut | (b) oracle cut | (c) honest cut | best thr |
|---|---|---|---|---|---|---|---|
| A375 | 6526 | 11.9% | +0.030 | +0.013 | +0.074 | +0.024 | 1.09 |
| HA1E | 3263 | 8.2% | +0.063 | +0.042 | +0.108 | +0.099 | 1.04 |
| HAP1 | 3263 | 14.5% | +0.078 | +0.048 | +0.105 | +0.091 | 2.34 |
| MELJUSO | 3263 | 12.1% | +0.058 | +0.039 | +0.098 | +0.047 | 1.23 |
| OVCAR8 | 3263 | 13.3% | +0.071 | +0.032 | +0.102 | +0.082 | 1.05 |
| MEAN | | | +0.060 | **+0.035** | +0.097 | **+0.069** | |
(a) calls the top 15% by score fatal, which is what an agent does knowing the base rate but not where its own score's cut falls. (b) sweeps every threshold and takes the best MCC - an UPPER BOUND, optimistic by construction because the cut is chosen on the rows it is scored on. (c) chooses the cut on half the GENES and reads it on the other half, both directions averaged; split by gene, never at random, because gene is this project's dominant confound (D-038).
WHAT IT SHOWS: calibration is worth a real and transferable amount. Moving from a naive base-rate cut to a cut learned on other genes takes mean MCC from +0.035 to +0.069 - a doubling - and 71% of the oracle gain survives the transfer between genes. So the collaborator's instinct that the threshold is in the wrong place is partly right, and fixing it is cheap. The best thresholds vary from 1.04 to 2.34 across lines, which is exactly why a naive cut fails: the score's scale is not comparable across cell lines, so a single rule-of-thumb cut cannot be right in more than one of them.
WHAT IT DOES NOT SHOW, AND THIS IS THE HONEST LIMIT: +0.069 is 16% of the +0.441 pooled ceiling, so calibration alone does not rescue task 1. More importantly, MY TEST CANNOT ANSWER THE QUESTION IT WAS BUILT FOR. The claim in D-055 was about an agent ranking at Spearman +0.300. My score ranks at Spearman +0.060 - five times weaker. With that little ordering there is barely anything for a threshold to exploit, so this is a test of calibration on a weak ranking, not on theirs. The internal pattern supports that reading: A375 has both the weakest ranking (+0.030) and the smallest calibration gain (+0.013 to +0.024), while HA1E and HAP1 rank best and gain most. Weak ranking, little for a cut to recover.
SO THE REAL CONCLUSION IS CONDITIONAL: calibration doubles what a weak ranking can deliver and transfers across genes, which means it is worth building and worth exposing to the agent. Whether it rescues task 1 depends on getting a ranking near Spearman +0.300 and re-running this sweep. That is now the next step, and the ranking to use is the collaborator's v4 or their neighbour estimator, not another physics score of mine.
A BOX CHANGE THIS JUSTIFIES NOW, independent of the above: the agent should be able to BUY its own calibration. A purchase that returns the fatal base rate for the protein in front of it, or a few labelled anchor changes spanning the cut, is cheap, is not the answer key, and removes a failure mode we have now measured - an agent that orders changes correctly and still puts the line in the wrong place. The five published anchors in proto5 are a start; a purchasable base rate is the missing piece.

## D-057 (2026-12-02, loop tick 5): a near-duplicate leak in my own test, and then the ceiling MEASURED from a true replicate - +0.7578, not +0.441. We have far more headroom than we believed.
Re-ran the calibration sweep with a STRONG ranking - the collaborator's neighbour estimator, reimplemented from their agent/nested_eval.py nb_term (guide-weighted mean LFC of changes within W residues, their linear kernel, shrunk towards the gene mean, used as a deviation from it) - and with the cut swept as a RANK FRACTION rather than an absolute threshold, which is what their cfg["frac"] does. Script: analysis/neighbour_calibration.py.
THE FIRST RESULT WAS TOO GOOD AND THAT IS HOW I FOUND THE BUG. A375 came back at Spearman +0.606 and MCC +0.534 - ABOVE the +0.441 ceiling D-030 had recorded. A number above the ceiling is not a triumph, it is a leak. Cause, counted: A375 is the ONLY cell line screened with TWO base editors, be3 and be4. It carries 6,526 rows for 3,270 distinct changes - 3,256 duplicate rows - while every other line carries exactly 3,263 rows for 3,263 changes with be3 alone. My neighbour window allowed distance zero, so each change's be4 twin was "a neighbour" of its be3 row. The change was predicting itself. Excluding the whole residue instead of only the row collapses A375 to Spearman +0.150 and honest MCC +0.052. I built both exclusion modes into the script before looking at either, which is the only reason the artefact was visible rather than publishable.
THE CREDIBLE NUMBERS, residue-excluded, cut learned on half the genes and read on the other half: neighbour ranking at W=18 reaches honest mean MCC +0.100 against the physics score's +0.069 (D-056). W=10 gives +0.092, W=5 gives +0.084. So a data-driven neighbour ranking beats chemistry by about 45%, and the rank fraction transfers where tick 4's absolute threshold did not - HA1E keeps +0.131 of a +0.154 oracle, 85%. Also worth noting: the best fraction is 0.05 in most lines, far below the ~12% base rate. When a ranking is weak, MCC prefers a few confident calls to a correctly-sized guess.
AND THEN THE THING THAT MATTERS MOST. Those A375 duplicates are not only a hazard, they are the project's FIRST TRUE TECHNICAL REPLICATE: the same amino-acid change, the same cell line, two independent editors. That lets the ceiling be MEASURED instead of estimated, because a second real experiment is the best predictor that physically exists. Using be4's label to predict be3's label over 3,256 changes: tp 306, fp 77, fn 89, tn 2784, precision 0.799, recall 0.775, **MCC +0.7578**. For task 2, Spearman(be3, be4) = **+0.8359**.
WHAT THAT CHANGES. Our best honest predictor sits at +0.100, which is 13% of a measured +0.7578 ceiling - not 23% of an estimated +0.441. The task is MORE learnable than we have been telling ourselves, and roughly five times the headroom we thought is real rather than noise. I am NOT saying D-030 was wrong: it estimated a different quantity by a different route (pooled across lines). But for task 1 in A375 the replicate number is the more interpretable bound, it is measured rather than modelled, and every score we quote should now be shown against it as well.
Two further facts from the same replicate, both about how trustworthy a single label is: mean absolute editor-to-editor gap 0.2032 LFC (median 0.1591, 90th percentile 0.4264, correlation 0.8738) - comparable to the 0.349 guide-to-guide gap in D-030 and arrived at independently; and only **64.8% of fatal calls replicate** - 472 changes are fatal under at least one editor, 306 under both. About a third of our fatal labels are editor-specific. That is a measured, not assumed, reason the binary task is hard, and it belongs in the agent-visible text.
BOX INTEGRITY, CHECKED NOW BECAUSE THE SAME MECHANISM WOULD LEAK: of proto5's 122 held-out cases, **0 appear as a measurable row** under the same gene, position and substitution. Seven of 122 share a RESIDUE with a measurable row at a different substitution, which is legitimate evidence an agent should have and is declared rather than removed. So proto5 is clean on this - but note that leak_audit.py could not have caught it: it searches for the truth as exact text, and a twin row carries a DIFFERENT number for the same biology. A duplicate-measurement leak is invisible to a string search. Worth adding as a structural check.
A BOX CHANGE THIS OPENS, with its own hazard. A375's second editor is free orthogonal evidence of exactly the kind Amit asked for - a purchasable `be_editor` returning the same change measured by the other editor, which is a real replicate rather than more of the same guide. But for any A375 held-out case it would hand over the answer, so it must be sold only for measurable changes, exactly as `be_guide` already is.

## D-058 (2026-12-02, loop tick 6): I suspected our box sells its own answers, tested it, and it does not. Two retractions, and a new behavioural audit that closes the gap no text search can.
RETRACTION ONE, of a concern I raised myself in D-057. I asked whether the collaborator's +0.376 might carry the same distance-zero artefact that inflated my A375 run, since their nb_term uses d <= W and all three of their targets (HNRNPU, KPNB1, SF3B1 - read from agent/analyse_probe.py:36) do have A375 be3 AND be4 rows in the underlying screen: 80+80, 70+70, 100+99. CHECKED INSTEAD OF ASKED, which the backlog item should have said in the first place. Every box's replay table carries exactly ONE row per (gene, position, alt_aa) - proto through proto5, 3,467 rows for 3,467 distinct changes, zero duplicates, and no editor or cell-line column at all in lfc.csv. Their pool is built by probing our box, so it cannot contain an editor twin, so no change can be its own distance-zero neighbour. The artefact was in MY script and only in my script. Their number is unaffected and I withdraw the question; nothing needs to be asked of them.
RETRACTION TWO, of an alarm I raised and did not report. Reading proto5's oracle, I found no hold-out check anywhere in the request path: `be_screen` looks up POOLED and returns the value, `be_screen:<line>` looks up BY_LINE and returns it, and all 122 held-out changes are present in all three private tables (lfc.csv, lfc_by_line.csv for every one of the five lines, lfc_by_guide.csv). Every grep for "held" in sandbox.py found hits only inside evaluate(). On the code I could see, the box sold its own answers.
TESTED IT RATHER THAN BELIEVING IT, and the box is clean. Served proto5 and asked it, through the real MCP path, for three held-out changes by name under be_screen, be_screen:HAP1 and be_guide. All nine refused, each naming the case: "BRCA1 123F is the held-out change BRCA1_S123F. Its base-editing value is what you are asked to predict, so it cannot be bought." A control change that is NOT held out, BRCA1 51F, was served correctly at its true -1.2243. The gate lives in public.py:121, in the agent-readable pricing code, which is why grepping the oracle missed it entirely - and putting it there is right under D-042, since knowing WHICH changes are held out is part of the task statement, not a leak of their values.
TWO LESSONS, and the second is the useful one. First: reading code is not testing code, and I was one report away from telling Amit our submitted box was broken. Second, and this is a real gap we had: harness/leak_audit.py could not have answered this question in either direction. It searches agent-visible SURFACES for the truth as text, and a box that computes the answer on request writes nothing down anywhere. Those are two different failure modes - "is the answer sitting somewhere readable" versus "will the box hand it over if asked" - and only the first was audited. For a box whose whole design is a priced menu, the only thing between an agent and the answer key is a refusal rule; a refusal rule is code, and code regresses silently when an evidence type is added and its gate forgotten.
SO: harness/holdout_probe.py, new. It serves the box, writes the notebook entry the box requires before any experiment, and asks for every held-out change under every base-editing purchase - the ones whose value IS the scored quantity - reporting anything served rather than refused. Functional assays of a held-out change are deliberately NOT failures: proto5 sells those on purpose, because an abundance or activity measurement is a different quantity from a viability log fold change, and reasoning across the two is the task. It also separates "refused as held out" from "no such measurement exists", which is neither a gate nor a leak. Both audits now run before a pack.
A DECISION ABOUT WHAT I DID NOT DO. The measured +0.7578 replicate ceiling and the 64.8% fatal-replication rate (D-057) belong in the agent-visible text - they are honest calibration an agent should have. I did NOT add them this tick. Each edit to proto5's prose invalidates the `measured` fields its check_notes record, which costs a round of flag repair, a repack and a re-send of both archives, and that would be the third today. They go in alongside the two other pending box changes - a purchasable `be_editor` and the measure list from D-055 - as one proto6 edit. The Doc and DECISIONS carry them now.

## D-059 (2026-12-02, loop tick 7): ffff-proto6 - a real replicate and a calibration purchase, both tested end to end. Two corrections of my own, and one item struck because it already existed.
Built `starter/sandboxes/ffff-proto6` from proto5 with three changes, the batch D-058 said to make in one edit.
1. `be_editor`, 2 credits: the same change measured a SECOND time in A375 by a different cytosine base editor. Built `private/lfc_by_editor.csv` from the screen - 6,046 rows, 3,023 of this box's measurable changes across 39 genes carry a replicate - and published the list as `editor_replicates` so an agent never has to discover it by refusal. This is the only true technical replicate in the box.
2. `base_rate`, 1 credit: what share of the protein in front of the agent's MEASURABLE changes are fatal, with the counts and the public cut. It names no residue. D-056 measured that calibration doubles what a weak ranking delivers, and this is the cheapest possible fix for an agent that orders changes well and then calls the wrong number of them fatal.
3. The measured ceiling, in the agent-visible text: +0.7578 MCC and +0.8359 Spearman from the replicate, the 0.2032 mean editor gap, and the 64.8% fatal-replication rate, with the reading spelled out - about a third of this box's fatal labels would flip if the experiment were run again with a different editor, so a model that disagrees with a label is sometimes right while the label is wrong.
CORRECTION ONE, of what I said in tick 6. I claimed `be_editor` would need its own hold-out gate rather than inheriting one. Wrong, and the box's design is better than my claim: `BASE_EDITING = tuple(e for e in PRICES if e.startswith("be_"))`, so any evidence type whose name begins with `be_` inherits BOTH the never-measured check and the hold-out refusal with no new code. In the tick-6 probe `be_editor` was rejected earlier, as an unknown evidence value, so the gate was never reached and I mistook silence for absence. TESTED it on a held-out change: refused by name, not charged. The naming convention is what makes forgetting the gate impossible, and that is worth keeping in mind for any future purchase.
CORRECTION TWO, found only by running the box. After `broadbox check` passed with 0 hard failures, BOTH new purchases were still completely unreachable: the agent-visible evidence list is an `enum` in `sandbox.json`'s `experiment.request_schema`, not derived from `PRICES`, so the box advertised 13 types and refused the two I had just priced, documented and implemented. `check` cannot catch that - a type absent from the enum is simply a type nobody can ask for - and I would have shipped a box whose headline new features did not exist. This is the second time in two ticks that reading the code gave the wrong answer and serving it gave the right one.
Then two more faults that only the real run surfaced, both now fixed: `report_schema` required `position` of every report, which a whole-protein summary has none of (so `position` is now optional, with the reason written into its description); and `report_schema` is `additionalProperties: false`, so all seven new report fields had to be declared. Final state: 78 tests, 41 passed, 0 hard failures, 0 errors; leak audit clean on all 6 surfaces; the four behaviours tested live - `be_editor` served on a replicated change, refused on a held-out one, `base_rate` served for a whole protein, refused when sent a residue.
STRUCK FROM THE BACKLOG, because it already existed. D-055 said to give the box a measure list, after a collaborator's agent had 15 of 16 experiments refused as never-measured and gave up. proto5 ALREADY publishes the complete purchasable list: `measured_conditions`, all 3,467 changes, plus `assay_coverage` with each assay's position range and size, `positions` (1,420), `guide_counts` and five anchors. That agent was running in proto2, an earlier box that lacked it. The work was done before the lesson was filed; I checked before building a second one.
A SOURCED FACT from running the new purchase, worth noticing on its own: `base_rate` for BRCA1 returns 142 measurable changes, 43 of them fatal, a share of 0.3028. The panel-wide fatal rate is about 12%. So a single rule-of-thumb cut near the panel base rate would be badly wrong for this protein, by a factor of two and a half - which is precisely the failure D-056 measured and precisely what this purchase is for.
STILL TO DO on proto6: pack, re-run `holdout_probe.py` with `be_editor` now that it is a real type, and a fresh SUBMISSION for v6. Not done this tick and not claimed.

## D-060 (2026-12-02, loop tick 8): proto6 packed, both audits clean, and a naming bug caught at exactly the point that cost us proto4.
PACKED ffff-proto6. First pack produced archives named **ffff-proto5**.public.tar.gz INSIDE the proto6 directory, because copying the box copied `"name": "ffff-proto5"` in sandbox.json and I had changed everything except the box's own name. This is the same class of fault that lost proto4: the organizers received our private archive and could not find the sandbox, because the repo and the directory disagreed about what existed. Renamed in sandbox.json and SPECIFICATION.md, deleted the mis-named archives and repacked.
  ffff-proto6.public.tar.gz   16 files,  86,039 bytes  sha256:e4843f8484964d5ea351e90eeb4fe958fed6743a0c76bda806efd77de4c6096a
  ffff-proto6.private.tar.gz  13 files, 314,848 bytes  sha256:8b45ef2498490216f7e46dce496626f24dafc18edf6e535b26e74584e61244e5
78 tests, 0 hard failures, 0 errors. leak_audit clean on all 7 surfaces, the packed public archive included. Mirrored to `sandboxes/ffff-proto6/` by sync.sh, which globs `ffff-proto*` - the fix made after the proto4 incident - and private/ is absent from the mirror, checked by listing it.
THE SOURCED FACT, my own measurement, now complete rather than sampled. The full hold-out probe of proto5 finished: **854 of 976 requests refused as held out, 0 served**, over all 122 held-out changes and 8 base-editing purchases. The 122 that were not refused-as-held-out were `be_editor`, rejected earlier as an evidence type proto5 does not sell, so the gate was never reached. That is the complete verification I said last tick was only a 14-case sample, and it is now the whole set. proto6 is being probed with `be_editor` as a real type; that result lands next tick and is not claimed here.
WHAT I DID NOT DO, and why. I did not email Amit the v6 archives. He asked for v5's by name ("For version 5, we should have an updated Google Doc and private and public archive file that I can upload"), and that was sent. proto6 is this loop's own improvement work, not a submission he has asked to upload, and the hackathon's submitted box is v4/v5. Sending unrequested archives would bury the one he does need. SUBMISSION.md is regenerated for v6 and the archives are packed and pushed, so they are one request away.

## D-061 (2026-12-02, loop tick 9): ffff-val, the validation box - built, disjointness asserted, and it caught a real leak I had carried in. NOT yet usable: 4 hard failures.
Why now: LOOP.md forbids tuning a skill against the test box, and the three AI-scientist tracks have now produced EIGHT skills (physics_verdict, evo_conservation, evo_coupling, evo_witness, evo_substitution_prior, backbone_geometry, sidechain_environment, route_bank, scorability) with nothing legitimate to measure them on. `harness/build_val_box.py` builds `ffff-val` from `ffff-proto6`.
THE TARGETS, and the choice is the design. EEF2, NF1, FBXO42 - picked so their MEASURABLE fatal base rates disagree as widely as the panel allows while each still holds enough `tolerated` changes to be scored: 24.4%, 17.3%, 11.6%. A skill that hard-codes one threshold scores well on one and badly on two, so the box punishes exactly the failure D-056 measured. BRCA2 was the first pick on base rate alone (42.8%) and was DROPPED: it holds only 5 `tolerated` changes in 187.
THE LABELLING RULE WAS RECOVERED, NOT INVENTED. Fitted against proto6's own 122 labels and reproduced EXACTLY (122 of 122): fatal if lfc < -0.8547; else tolerated if n_guides >= 2 AND lfc >= about -0.31; else undetermined. The band is exact anywhere in [-0.32, -0.2955]. Two things follow. First, `tolerated` requires replication because replication is the evidence that the edit occurred, which is the whole point of the three-valued design (D-045). Second, and worth keeping in view: the label is largely a function of the guide count, so withholding held-out guide counts (D-051) is not a nicety, it is what stops the label being readable off the measurement depth.
STRATIFICATION, declared because it is a bias. `tolerated` is scarce panel-wide - 2.7% to 13.7% of a protein's changes - because it needs two guides and a near-zero value while 84% of changes rest on one guide. A blind every-4th sample gave NF1 one tolerated case in 57 and the assertion correctly refused to bless the box. So a fixed count of each outcome is held out (12 fatal, 6 tolerated, 18 undetermined per protein, 108 cases), evenly spaced by position within each class. The consequence, stated rather than buried: the held-out label mix is a design choice and does NOT estimate the protein's true fatal share. The base-rate spread above is a property of the MEASURABLE changes, which is what `base_rate` sells and what a skill must calibrate against.
THE LEAK I CARRIED IN, and it is the best argument yet for running both audits. proto6 publishes five calibration anchors as PROSE, three of them EEF2 stop-gains. EEF2 is a validation protein here, so two of those anchors state the exact value of a change this box holds out - EEF2 Q626* at -1.4086 and Q684* at -0.8730, both published in `public.json` and in both variants' `describe.txt`. My own structured check for "is an anchor a held-out change" found ZERO, because an anchor is a sentence and not a record. `leak_audit.py`'s text search found all of it at full precision. Anchors are now rebuilt from proteins the box does not hold out.
A FALSE POSITIVE FIXED IN THE AUDIT ITSELF. leak_audit then failed ffff-val on a proto2 lab folder containing -0.1045. Checked rather than assumed: a proto2 agent had legitimately BOUGHT FBXO42 S443N, a change proto2 did not hold out, and recorded its value - while ffff-val holds that same change out. The agent did nothing wrong and ffff-val leaked nothing; the audit was comparing one box's truth against another box's run. leak_audit now scans only run folders belonging to the box under audit, and says so out loud when a box has none, because that is a REDUCTION in coverage and should not read as a pass.
HONEST STATUS: 78 tests, 35 passed, **4 hard failures** - B1 (the worked examples do not validate), C1 (evaluate fails on the reference answer), E3 (a never-shown value still on an agent-visible surface, in the carried-over prose rather than the anchors), H2 (the specification's example request). ffff-val MUST NOT be used until those are nil. The builder's closing message used to say the box "may be used for tuning" on the strength of my own assertions alone; that was my tool green-lighting a box that does not load, and it now prints the two commands to run and says plainly that a hard failure means a skill would be tuned against nothing.
ffff-val cannot validate task 3 at all, and the reference answer says so by answering `unexplained` everywhere: mechanism truth needs paired functional assays, and these three proteins have none.

## D-062 (2026-12-02, tick 9): the assay expansion swarm finished - 15 agents, 838 tool calls - and it answers Amit's four suggested assay types, mostly in the negative, with the measure stated.
Amit asked for a large scrape to give agents "a more creative way to actually use their budget", naming multiplexed assays of variant effect, fluorescence-based protein binding, PTM verification and protein stability. `assays/EXPANSION-REPORT.md` (745 lines) and `assays/MECHANISM-ASSAY-MATRIX.md` (986 lines) are the answer, every number tagged with how it was obtained. Taking his four in turn:
- **MAVE: delivered.** 3 new datasets.
- **Protein stability: delivered thinly.** 40 of 47 genes have nothing, by eight separate measures.
- **Fluorescence-based protein binding: nothing usable as a class.** No multiplexed binding scan exists for any of the 47. The large BCL-2-family library mutates BIM (gene `BCL2L11`), which is not on our panel - the wrong side of the interface.
- **PTM verification: nothing at all.** Zero per-variant PTM measurements for any of the 47 across nine resources. And the bound is structural, not a gap in coverage: the panel's four best-documented regulatory-PTM stories sit entirely outside our measured set (NFE2L2's KEAP1 motifs 0 of 7 residues, MCL1's phosphodegron 0 of 4, YAP1 S127, BAX S184), so even a perfect database would bound that class at nearly nothing for us.
THE HEADLINE DELTA: genes with a measurement keyed to a specific amino-acid change, 8 -> 19; counting residue-level context, 28 of 47 have something and 19 have nothing at any resolution. The caveat that must travel with it: TEN of the eleven new genes arrived at residue or ordinal resolution, not as a multiplexed assay. Only NF2 gained a real variant map and it contributes exactly ONE exact change overlap with our screen.
THREE FINDINGS THAT CHANGE THE DESIGN RATHER THAN DOCUMENT IT:
1. **Zero of 47 genes can run a complete causal chain inside one experimental system.** ERBB2 is the only gene with abundance and activity from the same library in the same human cells, and it has no multiplexed named-partner assay. KRAS has every step but crosses human to yeast between step 1 and step 2. And BRCA1 - the one gene where all three tasks can be posed (D-048) - **holds no abundance assay at any position**, with its four readouts in four windows of which three are disjoint. On our flagship gene the chain cannot start at step 1.
2. **D-044's chain ordering is justified by interpretability, not price**, which is a stronger claim than D-044 made: a binding assay on a low-abundance variant measures nothing, because the bait must be present and folded to register at all. Abundance-first is forced by the physics of the assay, not chosen for being cheap.
3. **No multiplexed abundance assay with and without a proteasome inhibitor exists for any gene.** So the follow-up that would verify our commonest mechanism claim - destabilisation - cannot be bought at any price. That is the loudest single gap in the menu.
AND A ZERO THAT IS NOW MEASURED RATHER THAN JUDGED: the death route is empty in all nine mechanism rows, independently confirmed by all six surveys, so D-018 stops being our judgement and becomes a property of the available evidence. Splicing is worse than absent - plasmid assays have no introns, so a splice lesion reads as "normal", which means a splicing dataset would have to be built from genomic context that does not exist for this panel.
ONE NUMBER THAT STOPS A TEMPTING MISTAKE: ERBB2's log-fold-change-to-abundance Spearman over 93 paired changes is **+0.123**, i.e. nothing. ERBB2 is essential in none of our lines, so the 90-change complete chain is a DEMONSTRATION of the menu, not an evaluation set, and must never be reported as one.
The report names five DECISIONS entries needing amendment (its section 5.9) and edited none of them itself, which is correct. Those amendments are the next piece of work on this thread.
