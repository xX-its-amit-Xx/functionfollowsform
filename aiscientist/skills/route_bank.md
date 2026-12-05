# `route_bank` — the routes to death a cell line permits, and the three look-alikes that are not death

Track 3, worker deliverable for Queen 3 (the route bank) and Queen 2 (the cell-line switch).
Built 2026-12-02. Standard library only; no numpy, no pandas, no network access at run time.

## What it does

Given one amino-acid change in one named cell line — **gene, residue position, reference amino acid,
substituted amino acid, cell line** — and optionally a proximate molecular defect from a
first-principles tool, it returns:

1. **The candidate routes to death this cell line does not rule out**, each with its molecular steps
   (what binds what, what cleaves what, what oligomerises into a pore), each step's primary source
   and **how that source was read** (FULL, PART, ABSTRACT, NOT-OPENED, OWN-REASONING), the
   measurement that would distinguish that route from the alternatives, and the menu item that would
   buy the next step — today, for every route, that menu item is `null`.
2. **The routes this line vetoes**, with the basis and the source of the veto. OVCAR8 cannot run a
   p53-dependent route because its *TP53* gene carries a homozygous splice-acceptor mutation;
   immunogenic cell death is vetoed in all five lines by its own definition, which requires an
   immunocompetent host that a dish does not have.
3. **Three look-alikes that are not death at all** — cellular senescence, differentiation, and
   simply dividing more slowly — on **every** call, in every line, for every change, flagged
   `indistinguishable_in_this_readout: true`.

That third part is why the skill exists. A pooled base-editing screen measures **log fold change**:
log base 2 of (a guide's DNA-barcode share at the end of the screen ÷ its share at the start). A
negative number means the cells carrying that edit became rarer. A cell that dies, a cell that
arrests, a cell that ages into senescence, a cell that differentiates and a cell that divides at 90%
of the control rate **all** lose barcode share. The instrument therefore cannot tell them apart
(`DECISIONS.md` D-018), and without the look-alikes in front of it an agent can claim "apoptosis"
where the instrument can see no such thing.

**Mechanism:** the routes are partitioned into three deterministic **tiers** by one property only —
whether the damaged gene, or any gene, of that route is measured in our own 47-gene instrument. Tier
1 means the damaged gene is itself a node of the route. Tier 2 means the route has some node we
measure. Tier 3 means none. The reason is printed in `why_this_tier` on every route. There is no
ranking by plausibility, because nothing in our data ranks one death route above another for a given
residue, and a number attached to such a ranking would be read as evidence.

## What it is grounded in

| input | what it is | read |
|---|---|---|
| `aiscientist/track1-firstprinciples/T3-Q3-routes/T3-Q3-*.json` | 18 route files: 15 routes to death (R01–R15) and 3 look-alikes (L01–L03). 62 arrows, **2 of them unsourced and counted as such** (R02.S1b, R05.S4). 3 routes registered by definition only (R11, R14, R15) — no arrow-level primary record opened for them | FULL, by script, at run time |
| `aiscientist/track1-firstprinciples/T3-Q3-sources.csv` | 50 sources with read method, PubMed identifier and digital object identifier | FULL, by script |
| the cell-line switch inside each route file | Cellosaurus records for the five lines; primary papers at the read method each file states; for the intrinsic route, our own screen's per-line *BCL2L1* contrast | per file |

The bank is **loaded from disk, never embedded in the code**: two arrows are known to be unsourced
and will be corrected, and a copy inside the skill would go stale without saying so. A missing or
empty bank directory raises and names the builder command rather than falling back to anything.

Coverage is checked against a vocabulary the bank did not write: the 15 regulated-cell-death
modalities of the **Nomenclature Committee on Cell Death (NCCD) 2018** consensus (Galluzzi *et al.*,
*Cell Death and Differentiation* 25:486–541, PubMed 29362479, Box 1 read PART). 15 of 15 have a file.

## How to call it

```bash
# the skill, readable
python -P aiscientist/skills/route_bank.py --gene BCL2L1 --position 1 --ref A --alt V \
    --cell-line HAP1 --summary

# the skill, JSON
python -P aiscientist/skills/route_bank.py --gene BRCA1 --position 1699 --ref W --alt R \
    --cell-line OVCAR8 --proximate-defect misfolding_or_destabilisation

# the harness adapter: the tool declaration, and one tool call
python -P aiscientist/skills/route_bank_adapter.py --declaration
python -P aiscientist/skills/route_bank_adapter.py --brief --json \
    '{"gene":"BAX","position":20,"ref_aa":"M","alt_aa":"I","cell_line":"A375"}'
```

```python
# aiscientist/ is a folder of scripts, not an installed package, so put the skills directory on
# the path. This is exactly what the tests and the measure script do.
import sys; sys.path.insert(0, "aiscientist/skills")
import route_bank, route_bank_adapter
result  = route_bank.route_bank("BAX", 20, "M", "I", "A375")
tools   = [route_bank_adapter.TOOL]                      # what the sandbox agent is shown
payload = route_bank_adapter.call({"gene": "BAX", "position": 20, "ref_aa": "M",
                                   "alt_aa": "I", "cell_line": "A375"})
```

`cell_line` is one of HAP1, OVCAR8, MELJUSO, A375, HA1E. An unknown line is **answered, not
refused**, with every verdict set to `unknown_line` and a warning — guessing a switch from a name is
how MEL-JUSO got called p53-competent from a database that is simply silent on its *TP53* status.
`proximate_defect` removes no route and says why. **`catalytic_loss` is refused** with its measure
attached: 0 of 3,537 measured positions in this panel touch a UniProt annotated active site (D-020),
which is a property of the annotation and of the panel, not of biology.

Supporting commands:

```bash
python -P aiscientist/track1-firstprinciples/T3-Q3-validate_routes.py    # schema + both audits
python -P aiscientist/track1-firstprinciples/T3-Q3-measure_chains.py     # the three measures
python -P tests/test_route_bank.py                                       # 16 tests
```

## Its score

**It has none, and that is the deliverable's point, not an omission.** The lethality oracle in this
project is the log fold change table, and that table carries no information about which death route
was taken (D-018). A Matthews correlation coefficient between this bank and that table would
correlate a mechanism claim against a quantity that carries no mechanism: it would measure nothing
while looking exactly like a score. So there is **no comparison here against the physics baseline's
missense MCC +0.091, and none against the pooled ceiling** (+0.441 pooled, D-030; superseded by
+0.7578 measured from a true replicate, commit 675fd99). Presenting a count from this work in those
units would be the project's tenth retraction.

Three measures instead, all run 2026-12-02 (`T3-Q3-chain-measures.json`):

| measure | number | the measure, which must travel with it |
|---|---|---|
| **1a** chains complete **including the entry arrow** | **0** | Zero **by construction**. The entry arrow — "this residue changed" → "this route's first molecule stops working" — is sourced by nothing: a route database says the damaged gene and its partner co-participate in a reaction, and co-participation is not causation. |
| **1b** damaged gene is a node of a fully sourced, non-vetoed route | **225** of 1,365 | Denominator: rows of `scorability.csv` with category Missense, verdict `measured`, `mean_lfc` at or below that line's own fatal cut (the 5th percentile of its non-targeting control guides), gene not one of ffff-proto5's three targets. "Fully sourced" = no unsourced arrow and not registered-by-definition-only. **The entry arrow is not counted.** |
| **1c** damaged gene is a node of **any** non-vetoed route | **258** of 1,365 | Same denominator; includes routes with an unsourced arrow (R02, R05). |
| **2** routes naming a distinguishing observable / purchasable / with an indirect test | **18 / 0 / 5** | Purchasability measured against ffff-proto5's 13-item menu as implemented on 2026-12-02 and nothing wider. 3 look-alikes returned on every call. Death routes vetoed per line: HAP1 2, OVCAR8 4, MELJUSO 3, A375 3, HA1E 4 of 15. |
| **3** BRCA1 agreement with the changes carrying both a lethality readout and a measured mechanism | **not evaluable** | 19 missense (20 any category) changes carry both MaveDB assays and a screen row; `route_bank` names a tier-1 route for **0** of them, because BRCA1 is a node of no route in this bank. There is nothing for the measured mechanism to agree or disagree with. |

**Read 1b with its composition, never as a rate.** 181 of the 225 are ferroptosis (R07), which is a
property of which genes the 47-gene panel happens to contain — CUL3, TFRC, SLC25A28, NFE2L2 and
STEAP3 are five iron and oxidative-stress nodes — and **not** a finding that fatal changes tend to
kill by ferroptosis. Every per-gene criterion this project built turned out to be downstream of
protein length (D-038, D-040); a count whose denominator is "genes we chose to measure" is the same
class of artefact. 1b is a **measurability** statistic.

**No validation box exists yet.** `ffff-val` is unbuilt (`BACKLOG.md`), so measure 1 is computed on
the stand-in this project already uses — the 44 panel genes that are not ffff-proto5 targets. That
set **shares instrument, guide library and cell lines with the test box**, so it is not an
independent validation box and the validation-to-test gap `HIERARCHY.md` asks for cannot be measured
from it. No test-box score is reported and none was computed.

## What it cannot say

Ordered by how badly a reader could be misled.

1. **It cannot say which route a change actually took.** 0 of 18 routes have a distinguishing
   observable purchasable from this box's menu, so the question is not merely unanswered here — it
   is unaskable. Every route returned is a candidate, and `disclosure` says so on every call.
2. **It cannot distinguish death from arrest, senescence, differentiation or slower division.** The
   three look-alikes are returned unfiltered for exactly that reason. A cell dividing at 90% of
   control loses the same barcode share as one that dies.
3. **A tier-1 route is a statement about measurability, not about mechanism.** It means the damaged
   gene is a node of that route and is measured in the same instrument as the label. It does not
   mean damaging that gene runs that route.
4. **"Catalytic loss" is untestable here** — 0 of 3,537 measured positions touch a UniProt annotated
   active site (D-020). That zero is a property of the annotation and of the 47-gene panel, not of
   biology. The class is refused rather than scored.
5. **A route whose switch is cited rather than measured is labelled `cited`** in
   `cell_line_rests_on`. Only the intrinsic route's per-line *BCL2L1* contrast is `measured`, and
   even that pools silent, missense, stop-gain, intron, splice and untranslated-region guides and is
   not normalised for per-line screen sensitivity. Queen 2 measured that once each line's dynamic
   range is divided out, **the five lines' confidence intervals all overlap** — so our own screen
   cannot rank them, and the switch rests on citation (DepMap CRISPR-knockout gene effect).
6. **Two of the 62 arrows have no primary record opened** (R02.S1b, R05.S4) and three routes are
   registered by definition only (R11, R14, R15). Those flags travel into every answer; a registered
   route must never be quoted as a curated one.
7. **`unknown` is not a weaker form of `vetoed`.** A record with no field for a fact is silent on it,
   not evidence against it. MEL-JUSO's *TP53* status is unknown because Cellosaurus does not say, and
   it is reported as unknown rather than rounded to wild type.
8. **No step of any route was verified in our five cell lines.** The sources are mouse cells,
   cell-free extracts, HeLa, HL-60, Jurkat and synthetic systems; the read method and the system are
   recorded on every arrow, and most are ABSTRACT rather than FULL.
9. **It holds no sequences and does not check the position.** Four panel genes are not UniProt
   canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396, D-300); the
   output records which identifier the caller must have used so a numbering error is visible.
10. **The observable rows are reasoned, not measured, for nine of the non-purchasable observables.**
    No primary assay record was opened for them in the curating unit, so whether the named
    measurement would in fact separate the route from senescence, differentiation and slower
    division is an argument, not a result. If a decision rests on one of those rows, open that
    assay's primary paper first.
11. **One veto is structural rather than biological.** Anoikis (R13) is `probably_vetoed` in all five
    lines because the cells in an attached pooled screen have anchorage — a property of the
    experiment, not of the cell.
12. **It cannot say anything about ffff-proto5's three target proteins beyond what the public tables
    hold.** Nothing under `starter/sandboxes/ffff-proto5/private/` was opened by any file in this
    deliverable, and no threshold, parameter or route content was chosen by looking at a BRCA1,
    HNRNPU or MED12 row. Measure 3 is computed and reported; it tuned nothing.

## Two findings for the project, not for the agent

- **RESOLVED 2026-12-05 (D-221): `T3-Q3-R06-pyroptosis.json` used to carry the verdict
  `unknown_derivation_permits` for HAP1, which was not in `T3-Q3-SCHEMA.md`'s verdict vocabulary.**
  It is now `not_excluded_by_derivation_but_unknown`, which was already in the list and already
  used by R14, and which means exactly what R06's basis says. The builder was changed, not just
  the route file, so a rebuild cannot restore the coinage. The validator now reports **0 warnings**
  and the veto map is byte-identical, because both terms are `unknown`-family and neither vetoes.
  The original note follows, because the reasoning in it is why the warning existed at all:

- **(original)** **`T3-Q3-R06-pyroptosis.json` carries the verdict `unknown_derivation_permits` for HAP1, which is
  not in `T3-Q3-SCHEMA.md`'s verdict vocabulary.** The skill treats it as neither a veto nor a
  capability — the safe direction — and the validator prints it as a warning rather than normalising
  it, because a verdict outside the vocabulary is precisely how a new veto would be silently
  ignored. Either the schema's list or the builder needs the word added.
- **D-050's count of 18 does not reproduce from the public files by my measure.** Taking distinct
  (position, reference, substituted) keys present in both MaveDB deposits with a numeric value and
  present as a BRCA1 row of `scorability.csv` gives **20**, of which **19 are missense** and one is
  the stop-gain Q155\*. The 20 agrees with D-050's own statement that 20 of our 143 BRCA1 changes
  fall inside residues 2–304 and all 20 are measured by the assays, so the gap is in how the 18 was
  narrowed — most likely a different BRCA1 change list or a label-level filter. **Not verified:**
  resolving it needs the per-case BRCA1 table under the test box's `private/`, which was not opened.
  D-050's 18 is left standing and flagged; neither number changes measure 3's verdict.

## Files

| path | what |
|---|---|
| `aiscientist/skills/route_bank.py` | the skill, with a command-line entry point |
| `aiscientist/skills/route_bank_adapter.py` | the harness adapter: `TOOL`, `call()`, and a CLI |
| `aiscientist/skills/route_bank_adapter.json` | the tool declaration, verbatim as the agent reads it |
| `aiscientist/track1-firstprinciples/T3-Q3-validate_routes.py` | schema validator and both audits, re-runnable |
| `aiscientist/track1-firstprinciples/T3-Q3-audit-rerun.json` | the audits' output |
| `aiscientist/track1-firstprinciples/T3-Q3-measure_chains.py` | the three measures |
| `aiscientist/track1-firstprinciples/T3-Q3-chain-measures.json` | the three measures' output |
| `tests/test_route_bank.py` | 16 tests, all passing, each with the reason it exists |
