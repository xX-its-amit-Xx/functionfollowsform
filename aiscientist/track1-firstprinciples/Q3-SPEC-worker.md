# Q3 — SPEC for the worker: the conservation skill and its harness adapter

**Track 2 (evolutionary, sequence and structure to function), queen question Q3.**
Written 2026-12-02. Note: this directory also holds a DIFFERENT Q3 belonging to
Track 1 (`Q3-branch_rule.md`, `Q3-SPEC.md`, `Q3-propensity_*`), on beta-branched
residues in helices. Track 2's Q3 files all carry `conservation` in their name or
are `Q3-sweep.md`, `Q3-scoring.md`, `Q3-sources.md`, `Q3-SPEC-worker.md`,
`Q3-fetch_orthologs.py`, `Q3-report.py`, `Q3-sweep_grid.csv`, `Q3-scoring.json`.


Written so that someone who did not do this research can implement it. Everything
numeric in it is measured and the measurement is named. Read
`Q3-scoring.md` §"What these checks do NOT cover" before you believe any of it.

**Terms, spelled out once each.** An *orthologue* is the same gene in another
species, descended from a shared ancestor. An *alignment column* is one residue
position of the human protein together with whatever letter each orthologue
carries there. *Neff*, the effective number of sequences, is the count left after
each orthologue's vote is divided by how many others resemble it. *MCC*, the
Matthews correlation coefficient, is a correlation between two yes/no columns
using all four cells of the confusion matrix, so a constant answer scores about
zero. *Missense* is one amino acid replaced by another; *stop-gain* is a codon
turned into a stop signal. *LFC*, log fold change, is how much a population of
edited cells shrank, on a log scale, so strongly negative means those cells died.
*RSA*, relative solvent accessibility, is the fraction of a residue's surface
water can reach. *Abstain* means returning "I have no evidence" instead of a
guess, and is a first-class output here, not a failure.

---

## 0. The one thing to understand before writing any code

**The measured result is that conservation LOSES to the existing physics
baseline.** On the same 105 gene-by-cell-line pairs, missense only, at the
5-fatal/20-total gate: physics +0.0994, Jensen-Shannon divergence +0.0643,
reweighted entropy +0.0559, substitution log-odds +0.0458. Across 1,280 grid
points the best conservation estimator beats physics on the same pairs at **1 of
1,280** points, and the median gap is -0.044. Adding conservation to physics as a
within-pair rank sum makes physics **worse** (-0.001 to -0.023).

So **do not build this as a predictor that competes on score.** If you build it to
maximise MCC you will reproduce a weaker physics baseline and waste the day. Build
it as the three things it measurably is:

1. **A different witness.** Per-pair physics MCC tracks the stop-gain fraction of
   the fatal set at rho **+0.5665** (reproducing D-023's +0.567 independently).
   The conservation estimators track it at **+0.201** and **+0.137**. A weaker
   predictor that is not partly a truncation detector disagrees with physics for
   reasons that are not gene reputation, and the disagreement is the information
   the three-track design exists to produce.
2. **The only estimator defined where the assay is blind.** The cytosine base
   editor reaches 26 of 380 substitutions and never introduces proline, alanine,
   glycine or valine (D-306). The substitution log-odds is defined for all 380.
   Physics is too, but conservation answers a different question there.
3. **A statistic that knows when to abstain**, which the physics baseline does not
   do at all.

---

## 1. Inputs

| input | path | notes |
|---|---|---|
| orthologue alignments | `C:\Temp\ffff-track2\msa\<gene>.A.tsv` | produced by `aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py`. Tab-separated: `species, taxon_id, protein_id, taxonomy_level, perc_id, projected`. Row 0 is human. `projected` is exactly as long as the gene's reference sequence; `-` is a gap |
| fetch log | `C:\Temp\ffff-track2\msa\_fetch_log.json` | per gene: orthologue counts and the authentication result. **Refuse to run for any gene whose entry is missing or whose `authentication.n_ref_unmapped` you have not accounted for** |
| authoritative numbering | `features/reference_sequences.json` | the sequence each gene's positions count along. BRCA1 is `P38398-7`, HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396` (D-300). **Never key a feature off gene symbol plus position without going through this file** |
| screen, annotated | `features/residue_features.csv` | 21,900 rows. Columns used: `gene, position, canonical_position, ref_aa, alt_aa, editor, cell_line, lfc_mean, is_stop_gain, rsa, plddt, protein_length` |
| non-targeting controls | `C:\Temp\ffff\curated\guide_lfc.csv` | read only through `features/baseline.py`'s `control_thresholds()` |
| precomputed scores | `aiscientist/track1-firstprinciples/Q3-conservation_score.csv` | 3,658 rows at the registered default grid point. Use this when you need the numbers and not the machinery |

If the alignments are absent, regenerate with
`python -P Q3-fetch_orthologs.py` from a directory that is **not** the data
directory. The `-P` flag keeps the script's own directory and the current
directory off the import path, which is what stops a planted `json.py` in a
download folder from running on `import json`. Do not substitute `-I`: that also
disables user site-packages, where numpy lives on this machine.

---

## 2. The formulas, exactly

Let a column be the set of orthologues with a residue at human position `i`.
Any character outside the 20 standard amino acids (X, U, B, Z, `*`) counts as a
gap: it carries no information about which letter is present, and treating it as a
21st letter inflates entropy.

**Step 1 — pairwise identity.** For orthologues `a` and `b`, identity is the
number of columns where both have a residue and the residues match, divided by the
number of columns where both have a residue. Gaps are not counted as agreement or
disagreement, because a missing residue is missing evidence and scoring it either
way would let alignment length drive the weights.

**Step 2 — weights.** `w_a = 1 / |{b : identity(a,b) >= t}|`, counting `a` itself,
with `t = identity_threshold`. A block of near-duplicates therefore casts about
one vote between them. `t > 1.0` means no reweighting: every orthologue one vote.

**Step 3 — column quantities.** For each amino acid `x`, `n_x` is the sum of `w_a`
over orthologues with `x` at this column. `Neff = sum of n_x over all 20`.
`gap_frac = (total weight - Neff) / total weight`.
`n_species = ` the UNWEIGHTED count of orthologues with a residue here.

**Step 4 — the pseudocounted distribution.**
`p_x = (n_x + alpha * q_x) / (Neff + alpha)`, renormalised to sum to 1, where `q`
is the background distribution and `alpha` the pseudocount. The pseudocount is a
prior of `alpha` effective observations drawn from the background: with `alpha =
0`, a letter never seen gets probability zero and its log-odds is minus infinity,
which is a statement no column of 50 sequences is entitled to make about a letter
appearing in 1% of proteins. **Measured: `alpha = 0` costs the substitution
log-odds almost all its signal (+0.032 mean across the grid falls to -0.003) and
leaves the two position estimators untouched, because only the substitution
estimator takes the logarithm of a single letter's frequency.**

**Step 5 — the three estimators.** All logarithms base 2, so units are bits.

- `entropy_rw = -sum_x p_x * log2(p_x)`. Range 0 to log2(20) = 4.32. **LOW means
  conserved.**
- `jsd`: with `m = (p + q)/2`,
  `jsd = 0.5 * sum_x p_x log2(p_x/m_x) + 0.5 * sum_x q_x log2(q_x/m_x)`.
  **HIGH means conserved** — a column far from background composition.
- `subst_logodds = log2(p_alt / q_alt)` for the specific `alt_aa` of the row.
  **Strongly NEGATIVE means the family avoids this change here.** Undefined when
  `alt_aa` is `*`; return empty, never 0.

**Step 6 — the sign convention, which is the easiest thing to get backwards.** A
score handed to an evaluator must INCREASE with predicted damage. So the
predictors are `-entropy_rw`, `+jsd`, `-subst_logodds`. **Store the raw estimator
values in any output file and flip the sign only at the point of scoring.**

---

## 3. The constants, and which one you must change

Registered defaults, each chosen by argument from the alignment and not by score:

| constant | default | why that value |
|---|---|---|
| `identity_threshold` | 0.80 | vertebrate orthologue sets are dominated by mammals above 90% identity, so 0.90 barely down-weights that block; 0.62 is aggressive for a set spanning only vertebrates |
| `gap_cut` | 0.50 | a column where over half the orthologues have no residue is describing an alignment boundary, not a residue. Measured: this constant barely matters, because gap fractions here are small |
| `pseudocount` | 1.0 | one effective prior observation: negligible against a typical Neff of 7 to 60, enough to keep a logarithm finite |
| `background` | the amino-acid composition of the 47 human reference sequences | "rarer than expected" should mean rarer than in THESE proteins, not rarer than in a database whose composition reflects which organisms people sequence |
| `neff_floor` | 3.0 | **DO NOT USE THIS. See below.** |

### The one change the worker must make: replace the Neff floor with a species floor

**Measured, over the 47 genes:** median Neff at `identity_threshold = 0.80`
correlates with median UNWEIGHTED column entropy — an independent measure of
conservation that does not use the weights — at Spearman **rho +0.8852**. It
correlates with protein length at only +0.1519 and with the number of orthologues
fetched at +0.0562, so the two obvious alternative explanations are ruled out.

The mechanism: identity reweighting divides each orthologue's vote by the number
of orthologues similar to it, assuming similarity means redundant sampling. In a
highly conserved protein the orthologues are similar **because the protein is
conserved**, which is the signal. So a Neff floor deletes the conserved proteins:
at `neff_floor = 3`, every measured column of KRAS (Neff 1.00), NRAS (1.01),
MED12 (1.90), PIK3CA (1.99), SF3B1 (2.46), RPS20 (2.20) and SNRPD1 (2.22) is
declared too shallow — small GTPases, a ribosomal protein, a spliceosome subunit.
The genes that pass easily are the fast-evolving ones: FAS (99.4), BRCA2 (63.3),
BRCA1 (50.6). **This is D-038's error in a new quantity: a gate introduced as a
safeguard became a selector on the property under study.**

**Use `n_species_in_column >= 20` instead.** Measured rho with the same
conservation measure: **-0.1701**. At the default, the Neff gate keeps 2,459 of
3,658 changes (67.2%); the species gate keeps 3,577 (97.8%).

The general principle, worth carrying out of this project: **a redundancy
correction is valid only where redundancy and signal have different causes, and
that condition must be measured, not assumed.** The same trap sits in survey
weighting that down-weights an over-represented group which is also genuinely
uniform in its answers, and in any importance weighting applied to correlated
data.

---

## 4. Outputs the worker must produce

### 4a. `aiscientist/skills/conservation/conservation.py`

A module with one public function and no side effects on import:

```
def conservation(gene: str, position: int, ref_aa: str, alt_aa: str) -> dict
```

Returns, and nothing else:

```
{
  "gene": str, "position": int,          # SCREEN numbering, per reference_sequences.json
  "canonical_position": int | None,      # for joining to UniProt-numbered annotation only
  "ref_aa": str, "alt_aa": str,
  "entropy_rw": float | None,            # bits, LOW = conserved
  "jsd": float | None,                   # bits, HIGH = conserved
  "subst_logodds": float | None,         # bits, NEGATIVE = family avoids this change here
  "n_species_in_column": int,
  "n_eff": float,                        # reported, NOT used as the gate
  "gap_frac": float,
  "depth_ok": bool,                      # n_species_in_column >= 20 and gap_frac <= 0.5
  "verdict": str,                        # one of the three below
  "grid_point": dict,                    # the five constants this answer used
  "evidence": str,                       # one sentence naming the alignment and its depth
  "cannot_say": str                      # one sentence, see 4c
}
```

**The verdict rule, and the abstention is mandatory.**

- `"no_evolutionary_evidence"` when `depth_ok` is false, when the gene has no
  alignment, or when `position` has no alignment column. **Return this rather than
  a neutral number.** 81 of 3,658 changes and all of PELP1's first 50 residues
  fall here.
- `"fatal_by_evolution"` when `depth_ok` and `jsd` is in the top third of that
  gene's usable columns AND `subst_logodds < -2.0` where defined.
- `"tolerated_by_evolution"` otherwise, when `depth_ok`.

The two cuts (top third, -2.0 bits) are **operating points, not findings**, and
the skill must print them with the verdict. `-2.0` bits means the alternative
amino acid is about four times rarer in this column than background predicts.

**Do not make the verdict depend on the screen's labels in any way.** Nothing in
this skill may read `lfc_mean`.

### 4b. The harness adapter

`aiscientist/skills/conservation/adapter.py`, exposing the function as a tool the
box's agent can call, with a docstring BroadBox will show the agent word for word.
The docstring must state, in the agent's own reading: that the number is computed
from vertebrate orthologues and is not a measurement of this cell line; that a
`no_evolutionary_evidence` verdict means the alignment is too shallow and not that
the position is tolerant; and the measured score below, so the agent can weigh it.

### 4c. The grounding statement, which goes in both files

Verbatim text to carry:

> Grounded in 6,861 one-to-one vertebrate orthologue alignments from Ensembl
> Compara, fetched 2026-12-02, projected onto the screen's own residue numbering
> and authenticated character-for-character against
> `features/reference_sequences.json` for all 47 genes. Measured mean missense MCC
> at the 5-fatal/20-total gate, on the 105 gene-by-cell-line pairs where it and the
> physics baseline are both defined: **+0.0643** for Jensen-Shannon divergence,
> against the physics baseline's **+0.0994** on the same pairs and a **pooled**
> ceiling of **+0.441** (D-030). It therefore reaches about **15% of the pooled
> ceiling** and is **weaker than physics**. It cannot distinguish a tolerated change
> from one that was never edited, it samples only vertebrate time, and it is one
> alignment source measured three ways rather than three witnesses.

### 4d. Tests that must pass

1. **Authentication.** For every gene, the human alignment row equals the
   reference sequence at every non-gap position. Exit non-zero on failure, do not
   warn. This test is the only reason the FAS/FASN and SF3B1/SF3B2 substitutions
   were caught (`Q3-sources.md` §1b).
2. **Sign.** On a column that is invariant tryptophan, `entropy_rw` is near 0 and
   `jsd` is high. On a column matching background composition, the reverse.
3. **Stop-gain.** `subst_logodds` is `None` for `alt_aa == "*"`, never 0.
4. **Abstention.** Every SF3B1 position returns `depth_ok = True` under the
   species gate and `False` under the Neff gate. If that flips, the gate was
   changed.
5. **Commensurability.** Scoring the physics baseline through whatever evaluation
   wrapper you write returns mean missense MCC **+0.0906** on 123 pairs at the
   5-fatal/20-total gate. If it does not, your wrapper is not comparable with
   +0.091 and no comparison may be reported.
6. **No label leakage.** `grep` the skill for `lfc`, `fatal`, `truth`: zero hits.

---

## 5. Failure modes, each one seen or measured

| failure | how it shows | what to do |
|---|---|---|
| wrong gene fetched | the symbol endpoint returned FASN for FAS and SF3B2 for SF3B1, with no error anywhere | resolve the symbol to the Ensembl gene whose `display_name` matches exactly, then fetch by that id; always authenticate the human row |
| isoform mismatch | 7 of 47 genes' Ensembl human protein is not the screen's sequence; PELP1 has 50 reference residues with no counterpart | map through `difflib` matching blocks, which survives an internal insertion; leave unmapped positions with no column rather than shifting them |
| Neff floor deletes the conserved genes | SF3B1 shows coverage 0.0 and five scorable pairs become unscorable | use the species floor (§3) |
| position past the last residue | 7 rows sit one past the end (ARNT 790, BCL2L2 194, BRCA1 1885, EEF2 859, FAS 336, PAX8 451, PEX10 327): the natural stop codon, `ref_aa` and `alt_aa` both `*` | drop them; never clamp to the last residue, which would attach a real column to a change that is not a change |
| comparing means over different pair sets | conservation is defined on 105 pairs and physics on 123; the naive comparison flattered conservation **three separate times** in this work, including once on the continuous measure | always restrict every predictor to the pairs where all are defined, and print that count |
| quoting the best grid point | the best grid point scores +0.1397, which beats +0.091 — but physics scores +0.1898 on those same 32 pairs | quote the registered default and publish the whole grid; never quote a grid point without the paired comparison |
| `*` imputed as a score | stop-gain rows have no `subst_logodds`, so a pair whose fatal calls are mostly truncations has most of its fatal rows unscored, producing rho -0.4028 against the stop-gain fraction | report missense and stop-gain separately, always; never quote this estimator's all-changes number |
| treating blank as zero | `Q3-conservation_score.csv` leaves estimator fields empty where there is no column | load with an explicit null, not with a default of 0 |
| network absent | Ensembl unreachable | fall back to `Q3-conservation_score.csv` and say in the output that the grid point is fixed and cannot be varied |

---

## 6. What the worker must NOT do

1. **Do not tune anything against `ffff-proto5`, and do not read its `private/`.**
   The gene names BRCA1, HNRNPU and MED12 are known from file names in that
   directory; no file in it was opened here. HNRNPU supplies six of the ten best
   pairs for conservation, so a skill tuned on this panel is partly tuned on the
   test box's gene set. Report both the all-gene and the excluding-those-three
   number: +0.0643 and +0.0499 for JSD.
2. **Do not add a protein-language-model log-likelihood-ratio feature.** It was
   tested on this project's data and it LOST, twice (D-053: -0.055 and -0.016,
   overfitting two training proteins and losing on the third). This work is a
   second, independent negative on the sequence side — a hand-built unfitted
   statistic, no model, no search — but note that **both negatives share the same
   label set**, so they are not independent with respect to a defect in the labels.
3. **Do not report a conservation number without its depth beside it.** "This
   position is not conserved" is never written without the species count.
4. **Do not describe the three estimators as corroborating each other.** They come
   from one alignment and share every input. Three numbers from one source are one
   estimate measured three ways.
5. **Do not claim the exposed-residue result.** Confound check 3 found every
   predictor at or below zero on exposed residues, including physics, on **11
   pairs**. Eleven pairs cannot separate "conservation fails on the surface" from
   "this band has no measurable signal for anything". The honest label is
   UNDETERMINED.
