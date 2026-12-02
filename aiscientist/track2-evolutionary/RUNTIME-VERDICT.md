# Track 2, Queen 1 — the runtime verdict

**Settled by trying, on this machine, 2026-12-02.** Probe:
`aiscientist/track2-evolutionary/runtime/probe.py`. Machine-readable result:
`runtime/runnable.json` (16 candidates). Per-gene table:
`aiscientist/track1-firstprinciples/Q1-panel-runtime.csv`. Raw records:
`C:\Temp\ffff-track2\probe-records\*.json`. The test box `ffff-proto5` was not touched and its
`private/` was not read.

## Words used here, plain first, because a document is read alone

- A **protein language model (PLM)** is a neural network trained only on protein sequences, to
  predict a hidden amino acid from the ones around it. **ESM-2** is one such model, published by
  Meta's FAIR lab, and comes in sizes named by their parameter count: 8M means 8 million numbers
  inside it, 150M means 150 million.
- A **log-likelihood ratio (LLR)** for a substitution is how much *less* probable the model thinks
  the new amino acid is than the original one at that position, on a natural-logarithm scale. A
  **nat** is one unit of that scale: a difference of 1 nat means about 2.7-fold less probable.
- **Attention** is the operation inside these models that lets every position look at every other
  position. Because every position looks at every other one, its cost grows with the **square** of
  the sequence length — double the protein, quadruple the work. This is why the long proteins, not
  the short ones, are the real test.
- **Rotary position embeddings** encode *where* a residue sits by rotating its numeric
  representation by an angle proportional to its index. Unlike a lookup table of learned positions,
  a rotation is defined for any index, so the model **extrapolates past its training length instead
  of refusing**. That single design choice is why ESM-2 does not crash on a 3,418-residue protein,
  and also why running it there is not the same as it working there.
- A **multiple sequence alignment (MSA)** stacks the same protein from many species, one row per
  species, with gaps inserted so that residues descended from a common ancestral residue sit in the
  same **column**. An **orthologue** is the same gene in another species, descended from one
  ancestral gene. **One-to-one** means neither lineage duplicated it, so the correspondence is
  unambiguous.
- **Pfam** is a catalogue of protein domain families; a **domain** is a module of a protein that
  folds and functions on its own. A Pfam **seed** alignment is a small hand-curated set of
  representative sequences; a **full** alignment is every sequence the family's statistical model
  matches anywhere in the databases.
- **Coevolution** means two alignment columns change together across species. **Mutual information
  (MI)** measures how much knowing the amino acid in one column tells you about the other.
  **Average product correction (APC)** subtracts, from each pair, the part explained by each column
  simply being variable on its own. **Direct coupling analysis (DCA)** is the family of methods that
  tries to separate a direct pair relationship from one passed along through a chain of other
  residues; **pseudolikelihood DCA (plmDCA)** is its usual fitted form.
- **Peak working set** is the largest amount of physical memory a process held at any instant, as
  Windows reports it. **Resident memory** here always means that.

## The headline, in one line each

| candidate | verdict | the number that decides it |
|---|---|---|
| ESM-2 8M | **runs** | 30 MB of weights; BRCA2 at 3,418 residues in **2.06 s**, peak **626 MiB** |
| ESM-2 35M | **runs** | 130 MB; BRCA2 in **5.20 s**, peak **769 MiB** |
| ESM-2 150M | **runs** | 568 MB; BRCA2 in **16.52 s**, peak **1,277 MiB** |
| whole 47-gene panel, ESM-2 150M, windowed | **runs** | **76.8 s**, 62 forward passes, peak **1,107 MiB** |
| Ensembl Compara orthologue alignments | **runs** | 47 of 47 answered; **279 s**, **21.0 MB**, median **150** one-to-one orthologues per gene |
| InterPro / Pfam domain alignments | **runs** | 45 of 47 answered; seed alignment 19 KB in 0.51 s; **full** alignment up to **1.31 GB** |
| UniRef cluster membership | **runs** | under 0.5 s and a few hundred bytes per accession |
| an alignment program | **runs** | no MAFFT on PATH, but **pyfamsa 0.7.0 is already installed** |
| mutual information + APC | **runs** | L=3,418 in **60.7 s**, peak **769 MiB**, with 256-column blocking |
| AlphaMissense | **precomputed-only** | 1.12 GiB canonical, 2.29 GiB isoform; both fit on C: |
| EVE | **precomputed-only** | 8.91 GiB zip; fits, but 1.3 to 3.3 hours to fetch |
| ESM-1b human missense table | **unavailable** | HTTP **401**, an authentication wall; stopped, tagged NOT-OPENED |
| CADD | **unavailable** | **81.47 GiB** against 24.8 GiB free on C: |
| PrimateAI | **unavailable** | Illumina BaseSpace login wall; stopped |
| pseudolikelihood DCA | **unavailable** | runs to L=800 at a 6.90 GiB peak; dies between 800 and 1,600 |

**So there is no honest "proxy, because the model will not run here".** A protein language model runs
here, comfortably, at every length in the panel, and the whole panel costs 77 seconds. The honest
proxy verdict was a live possibility and the probe killed it. What is *not* available is the
published precomputed tables: three of five are behind a login wall or too large for this disk, and
the two that are reachable are a one-to-three-hour download each.

## The result that matters more than "it runs"

ESM-2's configuration declares `max_position_embeddings = 1026` and it was trained on crops of
roughly 1,024 residues. Rotary position embeddings mean it **extrapolates** past that instead of
raising an error. So the probe measured whether the extrapolated answer is the same answer. The
quantity compared is the per-position log probability of the wild-type residue, computed once over
the full protein, against the same quantity computed in 1,022-residue windows with 256 of overlap,
ESM-2 150M, every position of the three longest panel proteins:

| gene | residues | Spearman rank correlation | mean abs difference | worst difference | overlap of the top decile of most-improbable positions |
|---|---|---|---|---|---|
| MED12 | 2,177 | 0.949 | 0.064 nats | 1.21 nats | 0.816 |
| NF1 | 2,818 | 0.925 | 0.079 nats | 1.49 nats | 0.769 |
| BRCA2 | 3,418 | 0.852 | 0.091 nats | 3.66 nats | 0.724 |

**Agreement falls as length rises, monotonically, exactly as extrapolation predicts.** On BRCA2 more
than a quarter of the positions the model calls most constrained change identity depending on a
choice — window or no window — that has nothing to do with biology. Windowing is also *faster*
(10.5 s against 16.6 s on BRCA2), because quadratic attention punishes one long pass more than five
short ones. So: **window at 1,022 with 256 overlap, and treat the window size and the overlap as
swept constants with published values, not as conveniences.** This is the concrete content of "a
thing that runs is not a thing that works", and it generalises: any model with a declared context
length and a position encoding that happens to be defined beyond it will answer outside its training
range rather than refuse, and the only way to find out whether the answer means anything is to
compute it twice in two legitimate ways and compare.

## The ruthless test, stated in writing as required

**Even though ESM-2 runs, we are NOT adding its log-likelihood ratio as a feature to a fitted rule.**
That exact experiment was run in this project and lost: a collaborator's hill-climbing search went
+0.341 to +0.321 Matthews correlation coefficient with an ESM-2 150M LLR feature added (a change of
−0.055, interval −0.080 to −0.030) and their interpolation grid +0.357 to +0.361 against a v4
reference of +0.376, with leave-one-gene-out over 13 other scoreable genes reproducing the loss, and
their own diagnosis that the richer search "overfits the two training proteins and loses on the
third" (`DECISIONS.md` D-053, read FULL). Nothing in this probe weakens that result. Running faster
is not running better.

**The one use for which a protein language model would be admitted here: as an independent second
witness on the ABSTENTION decision only — never as a fitted feature.** Mechanically: Track 2's call
is three-valued (fatal by evolution, tolerated by evolution, evolution has nothing to say here), and
the third value is set by alignment depth. A PLM returns a number at every position whether or not
evidence exists behind it, so it cannot set that value by itself; but it can be asked the yes/no
question *"is this position in a region you also find predictable?"* and its answer compared with the
alignment's depth. Where the two agree, the abstention is corroborated by a witness that never saw
our screen, our editing failures, our guide counts or our cell lines. Where they disagree, we abstain
and say which witness objected. No continuous score enters any fit; no constant is chosen by looking
at our labels; the PLM's output is reduced to one bit before it touches anything. That is the whole
reason this track is not a repeat of D-053 — and the reason is **structural**, not a hope: a quantity
that is thresholded to one bit against a prior that was fixed before the labels were seen has no free
parameter left to overfit two proteins with.

One more caution on the same point: **ESM-2 and an orthologue alignment are not two independent
witnesses by default.** ESM-2 was trained on UniRef, and an alignment of UniRef sequences is largely
the same text. Treating their agreement as corroboration is the "two agreeing estimates built the
same way are one estimate" error (`HIERARCHY.md`, D-034). The independence that is real is
PLM-against-*our-screen*, not PLM-against-alignment.

## What each candidate lets us do, and what it does not

**ESM-2, all three sizes — runs.** We can score every position of every panel gene in about a
minute. We cannot claim the three sizes are three witnesses: they are the same architecture on the
same training corpus, differing only in width and depth. The 568 MB of 150M weights downloaded in
3.0 s and loaded into 1,064 MiB; the cache lives on `C:\Temp\ffff-track2\hf` because D: has 3.8 GiB
free. Licence recorded as MIT from memory, read method **NOT-OPENED** — confirm on the model card
before any redistribution.

**Ensembl Compara — runs, and it is the best thing the probe found.** It returns *already aligned*
protein sequences, so no aligner is needed for alignment A, 47 requests take 279 s with a 0.35 s
polite delay, and the whole panel is 21.0 MB on disk. Median 150 one-to-one orthologues per gene.
But it carries a trap that the probe measured, and this is the single most decision-relevant number
in the document:

- **39 of 47** human rows are residue-for-residue identical to the sequence our screen's positions
  count along. **8 are not**: BRCA1 −21, FOXA2 +6, HNRNPU +19, KRAS −1, NF1 +21, PELP1 −50,
  SNRPD1 −1, STEAP3 +10 residues (Compara minus ours).
- Four of the eight are the genes `DECISIONS.md` D-300 already names as non-canonical, with the
  deltas it predicts: BRCA1, HNRNPU, NF1, PELP1.
- **The other four are NOT a discovery of this probe.** Queen 2 of this track found FOXA2, STEAP3
  and KRAS independently and first, and recorded them as new relative to D-300 because D-300
  compared against UniProt only while Compara returns the Ensembl representative protein
  (`aiscientist/track1-firstprinciples/Q2-ALIGNMENT-DEPTH-SOURCES.md`, read PART, §2; and
  `aiscientist/track2-evolutionary/alignment_sources.md`, read PART, the per-gene table). For KRAS
  they also named the cause: Compara's representative is the KRAS4B splice form at 188 residues
  while the screen counts along the 189-residue form.
- **And Queen 2 diagnosed my eighth gene, which I had not diagnosed at all.** SNRPD1 looked up by
  gene *symbol* returns **SNRPD2, a paralogous Sm protein** — a different gene, not a different
  isoform. That is why its naive identity reads 0.0932 at a delta of only −1. Q2's repair is to look
  up by **Ensembl gene identifier** rather than symbol, which returns the correct 119-residue
  protein, identical to ours. Their final table resolves 47 of 47 genes, 44 by symbol and 3 by
  Ensembl gene id, all PASS.
- **So this probe's agreement with Q2 is not corroboration of anything.** Same endpoint, same
  comparison, same two sequences — one method run twice, which `HIERARCHY.md` and D-034 name
  explicitly as one estimate wearing two coats. What the probe adds is the *runtime* measurement
  (47 of 47 at HTTP 200, 279 s, 21.0 MB, median 150 one-to-one orthologues) and one correction to
  its own method: **querying Compara by gene symbol is unsafe, and the probe did it.**
- **19 of 47** human rows contain gaps, so column index and residue index are different numbers for
  19 genes. A column-to-residue map is not optional.

The naive-identity column in the per-gene table is a *screening* measure: it compares two strings
index by index with no alignment, so a one-residue offset collapses it (KRAS reads 0.888 at a delta
of −1). A low value means "these do not correspond at the same indices", not "these are different
proteins" — and SNRPD1 is the case that proves the distinction matters in both directions, because
there it really *was* a different protein.

**One number from Q2 that every reader of this document needs, because it reframes what "runs"
buys.** Their alignment depth table (`alignment_depth_summary.json`, read FULL) reports a median of
**155 sequences** per position but a median **effective number of sequences of 6.673** after
near-identical rows are down-weighted, and only **26.2%** of positions clearing their depth
threshold. So the orthologue counts in this probe's table are row counts, not evidence counts, and
the alignment is shallow at three quarters of the panel's positions. That is their measurement, not
mine; I read their JSON and did not re-derive it.

**InterPro / Pfam — runs, with two caveats that would have bitten a worker.** Median **53.65%** of a
panel protein's residues sit inside any Pfam domain, and **19 of 45** answered genes are under half
covered — SF3B1 15.0%, YAP1 15.1%, BRCA1 19.5%, BRCA2 24.2%, NF1 26.7%. So a family-based alignment
is silent for about half of the track's positions, and for three quarters of the positions in the
long proteins. That absence is a result, not a gap to paper over. Second: a **seed** alignment is
tiny and instant (PF00071: 60 rows, 229 columns, 19,415 bytes, 0.51 s) while a **full** alignment is
unbounded (PF00071 full: 286,391 rows, 660 MB uncompressed; PF00001 full: 366,231 rows, 1.31 GB).
Check the size before pulling a full alignment. Third, and this is a reliability fact rather than a
capability one: HRAS returned HTTP 503 on the first pass and **SNRPD1 returned 503 on all three
retries**. A 503 must never be recorded as "no domains" — that would be a zero that is a property of
the service, not of the protein. PELP1 cannot be queried at all, because its reference is an Ensembl
protein id and this endpoint takes UniProt accessions.

**UniRef — runs, but it is membership, not an alignment.** Fast and tiny. UniRef50 holds 301 members
for BRCA2 and 84 for HRAS. To use it we must align, and pyfamsa 0.7.0 is already installed, so that
is free. Note that a UniRef-derived alignment is the *least* independent of ESM-2 of the three
sources, for the reason given above.

**AlphaMissense — precomputed-only, and the probe found two things a reader would have assumed
wrongly.** First, the key formats, verified by decompressing the first few mebibytes of each file
rather than trusting the description: the canonical table `AlphaMissense_aa_substitutions.tsv.gz`
(1,207,278,510 bytes, 1.124 GiB) is keyed by bare **UniProt accession** (header row
`uniprot_id<TAB>protein_variant<TAB>am_pathogenicity<TAB>am_class`, first key `A0A024R1R8`), with no
isoform suffix in the window seen; the isoform table (2,461,351,945 bytes, 2.29 GiB) is keyed by
**Ensembl transcript id** (`ENST00000000442.11`), *not* by UniProt isoform accession. So our 43
canonical genes are directly addressable and the four non-canonical ones are not, and reaching them
needs a UniProt-isoform-to-Ensembl-transcript mapping we have not built. PELP1 inverts: hardest in
the canonical file, easiest in the isoform file, because its reference already *is* an Ensembl
protein. Second, **the licence contradicts itself**: the Zenodo deposit's metadata field says
`cc-by-4.0`, while the file's own first three lines say, verbatim, `# Copyright 2023 DeepMind
Technologies Limited` / `#` / `# Licensed under CC BY-NC-SA 4.0 license` (read **PART**, the first
8 MiB of the gzip, decompressed). Non-commercial and share-alike are materially different terms from
CC-BY. Treat it as CC BY-NC-SA 4.0 until a human resolves it. Download rate measured on this
connection: **0.77 to 1.94 MiB/s**, so the 1.12 GiB canonical file is a 10-to-25-minute fetch.

**EVE — precomputed-only.** A HEAD request is refused with 405, so the probe used a streaming GET
and read the headers: 9,571,754,713 bytes, 8.91 GiB, `EVE_all_data.zip`. It fits on C: at 24.8 GiB
free, but unzipping roughly doubles the footprint and the transfer alone is 1.3 to 3.3 hours at the
rate measured.

**ESM-1b's published human missense table, CADD, PrimateAI — unavailable, for three different
reasons.** The ESM-1b table returns HTTP **401** from both the dataset interface and the file URL:
an authentication wall, and per the hard rules the probe stopped there and did not look for another
copy. CADD's whole-genome file is **81.47 GiB**, which does not fit on either drive, and it is keyed
by genomic coordinate, so even if it fitted, reaching a residue needs a transcript-and-strand mapping
we have not built. PrimateAI is distributed through Illumina BaseSpace, which needs an account; the
probe did not attempt a file URL. All three are tagged **NOT-OPENED**. A human can resolve the two
login walls; an agent must not.

**Mutual information with APC — runs, at every panel length, with blocking.** L=3,418 at N=200
sequences takes 60.7 s and peaks at 769 MiB, and the output matrix is 44.6 MiB. Blocking is not an
optimisation but the thing that makes it possible: the dense one-hot Gram matrix is (21L) × (21L),
which at L=3,418 is 19.19 GiB in float32 and does not fit, whereas a 256-column block pair is
110 MiB. Cost is roughly quadratic in length (0.39 s at 200, 6.5 s at 1,000, 27.0 s at 2,177,
60.7 s at 3,418).

**Pseudolikelihood DCA — unavailable above about 800 residues.** Measured, not guessed: L=800 ran
five iterations in 49.4 s with a **6.90 GiB** peak; L=1,600 was killed by the probe's own 10 GiB cap.
The arithmetic says why and says where it ends: the coupling tensor alone is 3.89 GiB at L=2,177 and
9.59 GiB at L=3,418 in float32, and with gradients plus two Adam optimiser moments that is 15.6 and
38.4 GiB. **35 of 47 panel genes are 800 residues or shorter**, so a length-restricted plmDCA would
cover 35 genes and exclude 12 — and those 12 are the long genes that carry most of the screen's rows,
which makes a gene-length confound the first thing anyone must check before reporting any result from
it (`DECISIONS.md` D-038: protein length correlates +0.844 with the per-gene criteria this project
retracted).

## What this probe does NOT cover

1. **It does not measure accuracy.** Not once. Every verdict is about runnability on this machine on
   2026-12-02. No candidate was scored against any label, on any box. A thing that runs is not a
   thing that works, and nothing here licenses a claim that any of these predicts lethality.
2. **The coevolution timings used SYNTHETIC alignments** — random amino-acid states at the shape a
   real alignment would have. That is the right way to measure *cost*, because cost depends on shape
   and not on content, and it is the wrong way to measure anything else. Real alignments are
   correlated and compress differently; the numbers would move. They say nothing about whether
   coevolution carries signal in these 47 proteins.
3. **Coverage of our 47 genes by any precomputed table was not measured.** Measuring it needs the
   full file. What was measured is the **key format**, which is the thing that decides whether a
   lookup is even possible. The statement "the four non-canonical genes are not addressable in the
   canonical AlphaMissense file" follows from the key format, not from a coverage test.
4. **Every licence here is weaker evidence than it looks.** Only AlphaMissense's was read from a
   primary record (the Zenodo API record FULL, and the file's own header PART), and that one
   contradicts itself. ESM-2's MIT, Ensembl's no-restriction, Pfam's CC0 and UniProt's CC-BY-4.0 are
   recorded **NOT-OPENED** and must be confirmed by a human before anything is redistributed.
5. **One machine, one day, one shared box.** The resource guard read HALT at the first candidate and
   WARN at the rest, with 20.4 to 25.8 GiB of 128 GiB free and 57 sibling Claude processes; each
   candidate's record carries its own guard reading before and after. A quieter machine would move
   every wall time and could move the plmDCA failure length. All runs were capped at 2 CPU threads.
6. **The window-agreement number is not the standard LLR.** It compares the *unmasked single-pass*
   log probability of the wild-type residue, where the model can see the residue it is scoring. The
   usual ESM quantity is a masked marginal. The unmasked version is a common fast proxy and is the
   right thing for measuring *length sensitivity*, since both ways of computing it inherit the same
   position encoding — but the absolute numbers are not comparable to a published LLR, and the
   disagreement figure for a masked LLR was not measured.
7. **No per-alternative-amino-acid cost was measured for anything.** A single forward pass yields all
   20 alternatives at every position, so the panel cost of 76.8 s already covers the full
   substitution matrix; but no table of scores was written to disk, deliberately, so that nothing in
   this folder invites the fitted-feature use D-053 already lost.
8. **It does not say the eight Compara mismatches are isoform problems, and it did not find four of
   them.** Eight human rows do not match our reference. Four match D-300's known isoform deltas; the
   other four were already found by Queen 2 of this track, who also diagnosed SNRPD1 as a
   *paralogue* returned by symbol lookup rather than an isoform. This probe established only that
   the strings do not correspond index by index. An earlier draft of this document called those four
   "new"; that was wrong, and it was caught by reading the sibling queen's files in the same folder
   rather than by any check inside the probe.
9. **"Fits on C:" is today's free space.** 24.8 GiB free on C: and 3.8 GiB on D: at probe time. Two
   of these downloads would consume most of it, and another session shares the disk.
