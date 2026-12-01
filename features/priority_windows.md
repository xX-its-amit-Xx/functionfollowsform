# The four priority residue windows ffff-cases asked for

Answers to the four windows that decide whether task 3 (why a change is fatal) can be graded.
Every structural number below comes from an **AlphaFold predicted** model — predicted, not measured —
and carries its pLDDT. Sources and versions: `features/SOURCES.md`. Table: `features/residue_annotation.csv`.

## Two terms first, because the whole argument turns on them

**RSA, relative solvent accessibility.** Roll a ball the size of a water molecule over the protein and
measure how much of a given residue's surface that ball can touch; divide by the most that residue type
could ever expose if it were sitting alone in water. The result is a fraction. **RSA near 0 means the
residue is buried in the protein's core; RSA near 1 means it sticks out into the water.** Dividing by the
per-type maximum is what makes a big tryptophan and a small glycine comparable. It matters here because it
decides *which* chemistry is destructive (D-014): extra side-chain bulk wrecks a tightly packed core and is
usually shrugged off on the surface, while a charge flip matters most where that charge had a partner.

**pLDDT.** AlphaFold's own confidence in where it put each residue, 0 to 100. Below about 70 the local
geometry is not reliable; below 50 the residue is usually in a genuinely disordered stretch that has no
single fixed position in the living cell. **An RSA computed from a pLDDT-30 residue is a precise number
about a guess.** This is not a footnote — it decides window 1 outright.

---

## Window 1 — TFRC 18-25. Verdict: the annotation carries all the signal, and physics cannot compete. **Gradeable, and it is your cleanest discriminating test.**

Your question was whether a physics-only baseline (burial + volume + charge) would flag T21I and R22W
without knowing the YTRF motif exists. **It would not — and the reason is better than "it ranks them
wrong".**

- **UniProt does annotate it.** Positions 20-23 carry `Motif: Endocytosis signal`. So the motif is
  available to an annotation-using agent and invisible to a physics-only one.
- **The structure there is worthless.** pLDDT across 20-23 is **32.8, 34.1, 36.1, 30.0**. This is the
  cytoplasmic tail, and AlphaFold is telling us plainly that it is disordered. The RSA values (0.69-0.79,
  nominally "exposed") are arithmetic performed on a guess.

So a physics-only baseline has **no usable input at all** at these residues. It cannot flag T21I or R22W,
and it cannot even correctly decline to — it will read "exposed, polar-to-hydrophobic" off a coordinate
that does not mean anything. The annotation is not merely *better* here; it is the only signal present.

This generalises, and it is the most useful thing in this report: **short linear motifs live in disordered
regions, because being disordered is how a short motif stays available to its binding partner.** That is
precisely where structure-based features go blind. A physics baseline and an annotation baseline therefore
fail in *different, predictable* places, which is exactly what you want from a pair of baselines.

**Bonus, and it may matter more than the window itself.** UniProt carries residue-level `Mutagenesis`
annotations with measured outcomes:

- **Y20**: `Natural variant` in IMD46 — "impairs receptor internalization; impairs transferrin transport".
- **T21**: four independent mutagenesis results — "Only 16% / 88% / 14% / 19% as active as wild-type
  receptor."
- **R22**: "Only 16% as active as wild-type receptor."

These are **measured single-protein and cell assays attached to specific residues** — tier T3/T2 evidence
under D-001, already curated, no full-text mining required. See the note at the end: this looks like a
partial way out of the stage-3 evidence scarcity in D-018.

## Window 2 — STEAP3 285-292. Accession **Q658P3 confirmed**; the screen uses UniProt canonical numbering. Structure here is solid (pLDDT 88-96).

| position | aa | RSA | pLDDT | burial | note |
|---|---|---|---|---|---|
| 285 | G | **0.012** | 91.4 | deeply buried | screened |
| 286 | T | **0.076** | 89.5 | buried | screened |
| 287 | K | 0.327 | 89.9 | partly buried | `Mutagenesis: Loss of ferric-chelate reductase activity` |
| 288 | Y | 0.579 | 88.8 | exposed | your partner-motif residue, **not** screened |
| 289 | Q | 0.399 | 89.4 | intermediate | screened |
| 290 | R | 0.651 | 91.1 | exposed | |
| 291 | F | 0.203 | 94.2 | buried | |
| 292 | P | 0.265 | 94.9 | partly buried | screened |

All within the annotated `Ferric oxidoreductase` domain.

The useful contrast for you: **the screened positions 285 and 286 are buried core residues, while the
unscreened Y288 is exposed.** So in this window the screen is sampling the fold, not the interface. A
physics baseline *should* do well at 285/286 — a buried glycine at RSA 0.012 has no room for any larger
side chain, which is Amit's misfolding mechanism in its purest form — and it has nothing to say about
Y288. K287's measured "loss of ferric-chelate reductase activity" is a ready-made T3 anchor.

## Window 3 — FAS 232. **Your premise does not hold: Y232 is buried, not exposed.**

You wanted 232 as the residue that separates "on the surface" from "at an interface". It cannot play that
role:

- **RSA 0.047** — buried, in the protein's core.
- **pLDDT 87.9** — confident, so this is a real result and not a disordered-region artefact.
- Inside the annotated `Death` domain, in a helix, flanked by two more buried residues (I233 RSA 0.061,
  I236 RSA 0.037). The exposed residues in that stretch are T234 (0.518) and K231 (0.544).

**But it is a better case than the one you were after.** UniProt annotates Y232 as a `Natural variant` in
ALPS1A (autoimmune lymphoproliferative syndrome) with the explicit note **"no effect on interaction with
FADD"**. So the published functional result and the computed burial agree, and they agree *against* the
naive reading: this is a residue inside a death-domain helix whose mutation causes disease **without**
breaking the FADD interface. Its mechanism is destabilisation of the fold, not a lost interface.

That is a case where "it is in the death domain, the death domain binds FADD, therefore the mechanism is a
lost FADD interface" — the exact chain a fluent agent will produce — is **wrong, and provably wrong from a
curated annotation.** As a discriminating test item that is worth more than a confirming one.

Caveat for your window: FAS has **31.0% of residues below pLDDT 70 and 16.4% below 50**, the worst of the
four genes. Check pLDDT per residue before using any FAS structural number; several of your interface
residues may sit in the untrustworthy fraction.

## Window 4 — BRCA1. Now annotated, after the numbering was fixed. **141 measured positions, all translatable.**

BRCA1 needed the correction I messaged you about: the screen uses isoform **P38398-7 (1884 aa)**, not the
1863-aa canonical. The alignment turns out to be a single internal event:

- screen 1-1452 → canonical 1-1452 (same numbers)
- screen 1453-1474 (22 aa) → **no canonical counterpart**
- screen 1475-1884 → canonical **minus 21**

**None of the 141 measured BRCA1 positions falls in the untranslatable stretch**, so you lose nothing. Only
PELP1 loses anything (14 changes).

An independent check that the map is right: across all 1,862 translatable BRCA1 positions, the amino acid
the screen claims and the amino acid in the AlphaFold model **agree in every single case, zero
mismatches**. If the offset were wrong anywhere, residue identities would disagree.

Spot checks: screen C24 → canonical 24, RSA 0.007, pLDDT 93 — a RING `Zinc finger` cysteine, correctly
buried. Screen V1475 → canonical 1454, confirming the −21 offset across the boundary.

Of the 141 measured changes, **18 sit inside an annotated `Domain`**. The rest are largely in the long
low-confidence middle of BRCA1 (screen 1452 has pLDDT 33), which is disordered and where, as in window 1,
structural features should not be trusted.

---

## A possible stage-3 evidence source, measured across all 47 genes rather than guessed from TFRC

**UniProt's curated `Mutagenesis` features are residue-level, measured, functional outcomes.** TFRC alone
gave five with quantified activity ("Only 14% as active as wild-type receptor"), and STEAP3 K287 gave "loss
of ferric-chelate reductase activity". D-018 concluded that the stage-3 oracle is the project's hardest
problem because per-variant mechanism is scarce in open-access full text, so curated, residue-keyed,
citation-bearing annotations looked like a partially pre-solved slice of it.

**I then counted it across all 47 genes, and TFRC is an outlier. The honest numbers:**

| annotation type overlapping a measured position | hits | of 3,537 mapped measured positions |
|---|---|---|
| `Natural variant` | 721 | **20.4%** |
| `Domain` | 463 | 13.1% |
| `Mutagenesis` | **69** | **1.95%** |
| `Binding site` | 19 | 0.54% |
| `Active site` | **0** | **0%** |

Measure stated, because these percentages are the claim: a UniProt feature of that exact type whose
annotated residue range contains a measured screen position, after translation to canonical numbering;
3,537 of 3,552 measured positions are translatable (the 15 lost are PELP1's N-terminal residues plus one
non-standard reference letter).

**So the opportunity is about 2%, not 25%.** TFRC's entry carries 35 mutagenesis features because it is a
heavily studied receptor; most of our 47 genes have a handful, and the handful rarely lands on a residue
our base editors can reach. Concentrated in: TFRC (13), HRAS (9), SF3B1 (9), BAX (8), BCL2L1 (6). That is
enough for a **worked exemplar set**, not enough for a graded oracle. I am recording the correction because
my first read of the TFRC window alone pointed the other way, and generalising from the best-looking gene
is how an overstated number gets into a specification.

**The zero deserves its own sentence, since a zero is the easiest result to get by accident.** No measured
position in any of the 47 genes falls inside a UniProt `Active site` annotation. That is a property of the
gene panel, not of the method: the panel is weighted towards receptors, apoptosis regulators, splicing and
scaffold proteins rather than metabolic enzymes, and `Active site` is annotated almost exclusively on
enzymes. `Binding site` (19) and `Domain` (463) are non-zero on the same data, which is the check that the
query works. Consequence: **"catalytic loss" cannot be a mechanism class our data can support** — there are
no annotated catalytic residues in it to lose. That removes one of the five routes from the task-3 class
list for this gene panel, and it should be removed explicitly rather than left available for an agent to
guess into.

Two limits that apply to the 69 regardless:

1. **They cover the proximate molecular defect, not the death route.** "Only 14% as active" says the
   protein stopped working; it says nothing about whether the cell then underwent apoptosis, arrest or
   senescence. D-018's central objection stands entirely untouched.
2. **The mutagenesis substitution is usually not our screen's substitution.** Researchers mutate to alanine
   or phenylalanine to ask a clean question; our cytosine base editors make a restricted set (D-015 and its
   addendum). So these are evidence about the *residue's* importance, not about the specific change we
   measured — and that distinction must be carried, or what is "graded" will be overstated.

Next: the full 47-gene residue table, then the substitution-chemistry columns and the baseline that has to
be beaten (D-014).
