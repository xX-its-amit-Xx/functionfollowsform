# Where human attention is most valuable (living list; started 2026-12-01)
Principle: spend human time on strange, overlapping cases, where two explanations predict the same readout. Automate the routine checks.
Status of every item: my reasoning, not yet confirmed by the research swarm.

1. Destabilised vs catalytic-dead residues: same negative LFC (log fold change), different protein level. Cases the screen cannot separate show the box's limits.
2. Editor artefacts: bystander edits in the editing window, overlapping guides, stop-gain and splice effects look like residue effects.
3. BE3D neighbour smoothing vs raw guide data: where they disagree, an agent may be reading the smoothing, not the biology.
4. Dominant-negative / gain-of-function toxicity: conservation baselines miss it; literature agents might catch it.
5. ClinVar pathogenic but not lethal in screen (and the reverse): shows cell-type and mechanism blind spots; decides whether ClinVar is a valid second truth.
6. Public/held-out leakage: same gene or close paralog in both sets lets an agent memorise.

Human-only decisions: what a good answer is (top-10 precision vs full ranking vs mechanism); feedback per query; which proteins are held out (pick some you know deeply).
Automated, no human time: runs end to end, answers hidden, baselines near chance.
Next: swarm and decision agents add flagged cases with sources; agent tests add "agents disagree most" proteins.

## Added 2026-12-01 on Amit's request
7. Surprising DMS / base-editing results, and variants that kill cells with no known mechanism: being researched in unit u4 (queued). Each case will be tagged explained / partly explained / unexplained, with source and the one experiment that would separate the candidate mechanisms.
8. (Amit's idea) Genes whose KO/knockdown is tolerated (DepMap, Perturb-seq) but whose edits are lethal: candidate dominant-negative or gain-of-function cases. Perturb-seq fingerprint of edit vs KO could label mechanism. Researching in u6 (queued). Reasoning only until sourced.
9. Evidence tiers (D-001): lethal variants with T1 evidence only are the unexplained list; promoting one to T2/T3 is high-value human work. Decide which papers the agent may read to avoid leakage.
10. Pathways with many cases but only T1 evidence and no database support are where the box would guess; pick a few to deepen by hand (D-002).
11. Tier boundaries (D-003): spot-check borderline medium/hard cases; choose the hard held-out cases yourself.
12. Lethal residues inside localisation signals or anchors: mislocalisation candidates (D-004); a good place for a hand-check against imaging.
13. Region definition for stage 1 (any measured residue vs majority; C-alpha vs any-atom distance) changes which cases are "lethal" and is a science call, not a code call (D-009).
14. BLOCKER: which Zenodo dataset 4 screens are plain viability vs drug/stressor screens is unknown (u15; files carry no condition label; Cell 403, bioRxiv bot check). Needs the paper's supplementary screen table or the Doench lab. Until then LFC is a proxy; apoptosis genes (BAX, BAK1, MCL1) are most at risk of a wrong "lethal" label.
15. The prototype's first stage measured gene recall, not residue discovery (D-013, caught by Amit). General lesson for every stage: ask what the cheapest way to score well is, and check whether it involves the science. The trial agent's notebook is the fastest way to see this - read it on the dashboard Runs tab.
16. The oracle cannot grade task 3 (D-018). Guide depletion means fewer cells, which can be apoptosis, another death route, arrest, senescence or slower division; LFC cannot distinguish them. Deciding what orthogonal readout grades the death route (published mechanism, Perturb-seq fingerprints, or expert judgement only) is the highest-value open decision in the project.
17. STANDING CHECK (D-024): before trusting any group difference in this project, list what else differs between the groups - variant type first, then gene, cell line, guide count. Stop-gains have confounded three separate results in one day because they are at once the most lethal class, the most deposited in ClinVar, and the easiest to predict. Two opposite "significant" results came out of the same ClinVar data depending on which confound was left uncontrolled.
