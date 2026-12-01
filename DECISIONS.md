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
