# Stream: case studies and disease relevance — "are our box genes disease relevant?"

You own `casestudies/` and `disease/`. Read `sessions/README.md` first (collision and house rules), then
`STATE.md` and `DECISIONS.md` (especially D-001 evidence tiers, D-003 difficulty, D-011, D-014, D-018).
Your reserved decision IDs are **D-200 to D-299**.

## Why this stream exists
The box is built on 47 genes. Amit wants standing evidence that those genes, and the specific changes we
hold out, matter for human disease — otherwise the sandbox tests a technical skill on biology nobody cares
about. You also keep growing the case-study library that feeds task 3 (the mechanism task).

## The 47 genes (from the BE3D Zenodo record, dataset 4; the paper's own list was never opened)
ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42 FOXA2 HNRNPU HPRT1
HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10 PEX6 PIK3CA PMAIP1 POLR1C
PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10 YAP1
Also in `research/genes47.csv`. The paper is Hanna et al. 2021, Cell, DOI 10.1016/j.cell.2021.01.012
(Cell returns 403; PubMed abstract only; no PMC copy). The screens targeted ClinVar variants, so disease
relevance is built into the library's design — establish that from a source rather than assuming it.

## First job: `disease/gene_disease.md`
One row per gene: the disease(s) it is associated with, the strength and kind of evidence, and the source
with its read tag. Then a short synthesis: how many of the 47 are disease genes, by what measure, and which
are not. **State the measure with the count** (house rule): "N of 47 by X" and say what X would miss.
Tools available to you in-session (prefer these over scraping):
- **Open Targets** MCP tools (`mcp__claude_ai_Open_Targets__*`): gene-disease association scores and the
  evidence behind them. Start with `search_entities`, then the GraphQL tools.
- **PubMed** MCP tools for papers; **Clinical Trials** MCP tools if a gene is a drug target in trials.
- ClinVar and gnomAD: note that earlier attempts to read ClinVar's review-status docs and gnomAD's
  constraint help page both hit bot checks (tagged NOT-OPENED in `research/u7-alignment.json`). Their data
  may still be reachable through Open Targets or a downloadable file.
- DisMech (dismech.monarchinitiative.org) is a Monarch Initiative knowledge base, AI-drafted with human
  review, CC-BY 4.0, with no peer-reviewed paper found. Treat it as a pointer, never as strong evidence.

## Second job: the overlap question from Amit's original brief
How many of the 47 genes have ClinVar pathogenic variants **at protein positions our screen data actually
covers**? That is the question that decides whether ClinVar can serve as a second, independent ground truth.
Our coverage is thin: for BRCA1, our data touches 141 distinct positions of 1,863 (7.6%), with only 24
distinct substitutions. The curated screen table is `C:\Temp\ffff\curated\guide_lfc.csv` (read-only for you;
columns include gene, first_edit_pos, first_edit_ref, first_edit_alt, cell_line, editor, LFC).
Report the overlap as a count with its matching key (gene symbol vs Ensembl ID; protein position numbering
is unverified against UniProt — flag that, do not assume).

## Third job: keep logging case studies
29 are logged. Log every new one with `python -P casestudies/log_case.py <file>` (schema at the top of that
script; write your JSON to a scratch dir first, never into `casestudies/`). Known quality problem: **18 of
the 29 rest on abstracts only**. Upgrading an abstract-only case to a full-text read is worth more than
adding a new abstract-only one. Cases with a step-by-step `chain` field and an `overlap` count are the most
valuable; `kras-g12c-gold-end-to-end-chain.json` is the model to copy.
Two gold-standard searches found only **one** complete end-to-end chain (KRAS G12C) and it is drug-induced
dependence, not a lethal edit. The limiting factor was paywalled structure papers. If you hit the same wall,
say so plainly rather than lowering the bar.

## How to report
Message the orchestrator session **functionfollowsform-3f** with `SendMessage`: verdict sentence first, then
at most ~120 words, then your file path. The dashboard picks up `casestudies/` automatically.
