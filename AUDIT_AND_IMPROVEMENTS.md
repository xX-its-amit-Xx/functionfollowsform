# Repository Audit, Molecular & Systems Mechanisms, and Improvements

*Conducted: 2026-12-01 — Full-repository audit and cross-workstream engineering pass (`FunctionFollowsForm`).*

---

## Executive Summary

Four parallel workstreams were merged onto `main` on 2026-12-01:
1. **BroadBox sandboxes, research units, features, disease & dashboard** (`sandboxes/`, `harness/`, `groundtruth/`, `casestudies/`, `features/`, `disease/`, `judging/`, `dashboard/`)
2. **Zero-dependency evaluation suite** (`sandbox_eval/`)
3. **Standalone landscape sandboxes for KRAS and BRCA1/BRCA2** (`variantbox/`)
4. **Prior knowledge base and budgeted discovery engine** (`knowledge/`, `src/mechanismbox/`, `tests/`)

Auditing every directory, script, JSON record, configuration file, and test suite uncovered **12 concrete defects and cross-workstream gaps** (including two broken test suites, Windows filesystem crashes, loopback proxy hijacking, silent `.gitignore` and `sync.sh` omissions, invalid RFC 8259 `NaN` JSON literals, a broken multi-stage smoke agent, a missing mechanism class in `groundtruth/validate.py`, and unreconciled genetic-code reachability tables).

All 12 issues have been fixed without colliding with the active orchestrator session (`functionfollowsform-3f`), a portable project memory ([`BRAIN.md`](BRAIN.md)) has been created, and a single offline command (`python -P check_all.py`) now verifies all four workstreams end-to-end.

---

## What Was Found, Why It Happened (Down to the Mechanism), and How It Was Fixed

### 1. Windows NTFS Colon-in-Filename Crash & Hidden Alternate Data Streams in `variantbox`
- **Symptom:** Running `pytest variantbox/tests` failed with **6 setup errors** (`OSError: [Errno 22] Invalid argument: '.../urn:mavedb:fixture-1.metadata.json'`) in [`test_brca.py`](variantbox/tests/landscape/test_brca.py), while [`test_data.py`](variantbox/tests/landscape/test_data.py) appeared to pass using `urn:test.metadata.json`.
- **Mechanism (Filesystem level):** In MaveDB (Multiplexed Assays of Variant Effect Database), every dataset is identified by a Uniform Resource Name (URN) containing colons, such as `urn:mavedb:00000097-a-1`. On Linux and macOS (POSIX filesystems), `:` is an ordinary filename byte (every byte except `/` and `\0` is legal). On Windows **NTFS** (New Technology File System), however, the kernel's path parser reserves `:` as the delimiter for **Alternate Data Streams (ADS)** — a metadata feature structured as `filename:stream_name:stream_type`:
  - When `test_data.py` wrote `urn:test.metadata.json` (containing **one** colon), NTFS silently created an empty `0`-byte file named `urn` and hid the JSON payload inside an invisible Alternate Data Stream named `:test.metadata.json`! Tools like `tar`, `git`, Docker `COPY`, and cloud object stores strip Alternate Data Streams, silently losing the data.
  - When `test_brca.py` or real MaveDB ingestion in [`brca.py`](variantbox/src/variantbox/brca.py) and [`data.py`](variantbox/src/variantbox/data.py) wrote `urn:mavedb:fixture-1.metadata.json` (containing **two** colons), NTFS parsed `mavedb` as the stream name and `fixture-1.metadata.json` as an illegal stream type, rejecting the `CreateFileW` system call with `ERROR_INVALID_NAME` (`Errno 22`).
- **Why this fix and not alternatives:** Added `urn_cache_path(raw, urn, suffix)` in [`common.py`](variantbox/src/variantbox/common.py), which maps `:` to `_` (`urn_mavedb_...`) — the exact convention already used in `assays/manifest/` — while checking for pre-existing colon-named files on non-Windows caches so existing Linux/macOS caches keep working without re-downloading.
- **Generalizable principle:** *Delimiter collision across layers.* Whenever an identifier syntax from one layer (URNs using `:`, genomic HGVS strings using `>`, URLs using `?`) is embedded verbatim into another layer's namespace (filesystem paths, shell commands, SQL queries), characters with structural meaning in the target layer cause either hard syntax errors or silent misrouting (like NTFS Alternate Data Streams or SQL injection). Always canonicalize identifiers at the storage boundary.

---

### 2. Loopback HTTP Proxy Interception & Unhandled Non-JSON Errors in `variantbox`
- **Symptom:** Both HTTP server tests in [`test_api.py`](variantbox/tests/landscape/test_api.py) failed with `JSONDecodeError: Expecting value` on the string `'Direct IP access is not allowed\n'`.
- **Mechanism (Network stack level):** [`api.py`](variantbox/src/variantbox/api.py) called Python's `urllib.request.urlopen("http://127.0.0.1:<port>/create_run")`. Standard `urllib` installs `ProxyHandler()` by default, which reads `HTTP_PROXY` / `http_proxy` environment variables before opening a Transmission Control Protocol (TCP) socket. Instead of connecting to the local loopback interface (`127.0.0.1`, which never leaves the kernel's virtual network stack), `urllib` forwarded the request to the ambient outbound HTTP proxy, which blocks raw IP literals to prevent Server-Side Request Forgery (SSRF) and returned HTTP `403` with plain-text `'Direct IP access is not allowed\n'`. Line 106 then passed `exc.read()` unconditionally into `json.loads()`, crashing with `JSONDecodeError` instead of raising `PermissionError`.
- **Fix:** Updated `request()` in [`api.py`](variantbox/src/variantbox/api.py) to use an explicit `ProxyHandler({})` opener when the parsed hostname is loopback (`127.0.0.1`, `localhost`, `::1`), and wrapped error-body JSON parsing with a plain-text fallback. All 53 `variantbox` tests now pass (`1` optional Codex CLI test skipped).

---

### 3. Broken `mechanismbox` Episode Suite (`SealedLeak` Export, Hardcoded macOS Path, Gitignored TSV)
- **Symptom:** Running `tests/test_episode.py` crashed at line 27 with `ImportError: cannot import name 'SealedLeak' from 'mechanismbox.policies'`. Even after fixing the import:
  1. `DEFAULT_EVAL` in [`cli.py`](src/mechanismbox/cli.py) and `FIXTURES` in [`test_episode.py`](tests/test_episode.py) were hardcoded to `/private/tmp/claude-501/-Users-hoangdang-.../sandbox_eval`, silently skipping all 5 cross-workstream schema-parity checks on every other machine.
  2. `all_genes_mutation_hits.tsv` is excluded by [`.gitignore`](.gitignore) and absent on disk, causing `FileNotFoundError` on every fresh clone.
  3. [`pyproject.toml`](pyproject.toml) omitted `pydantic>=2.0.0` (imported at module load by `knowledge.py` and `dataset.py`) and lacked `[build-system]` / `src` package discovery.
- **Mechanism (Statistical & computational):** `mechanismbox` partitions BRCA1 and BRCA2 into contiguous **25-amino-acid blocks** and solves a ridge-penalized linear regression (`AnchorFit`) on public anchor variants using **leave-one-block-out** feature computation. Leaving out the entire 25-residue block during fitting is essential: because nearby amino acids sit in the same folded protein domain (such as BRCA1's RING zinc-binding domain or BRCT phosphopeptide-binding repeats), an anchor variant shares immediate neighbours with other anchors, whereas a sealed test variant has *its entire 25-residue block hidden*. Without leave-one-block-out, ordinary regression learns an inflated weight on `neighbourhood` that fails at test time.
- **Fix:**
  - Re-exported `SealedLeak` in [`policies.py`](src/mechanismbox/policies.py).
  - Pointed `DEFAULT_EVAL` in [`cli.py`](src/mechanismbox/cli.py) and `FIXTURES` in [`test_episode.py`](tests/test_episode.py) to `ROOT / "sandbox_eval"`.
  - Added a deterministic synthetic 332-variant BRCA1/BRCA2 slice builder in [`test_episode.py`](tests/test_episode.py) when `all_genes_mutation_hits.tsv` is absent (preserving the exact real-slice assertions whenever the TSV is present), plus 2 live subprocess integration checks running `sandbox_eval/evaluation/validate_trace.py` and `molecular.py` on emitted episode artifacts (`43 checks passed`).
  - Added `pydantic>=2.0.0` and `[build-system]` (`where = ["src"]`) to [`pyproject.toml`](pyproject.toml), and documented the upstream `agent.py`/`ui.py`/`prepare_screen.py` status and `python -P` invocations in [`README.md`](README.md).

---

### 4. Reconciling Genetic-Code Base-Editor Reachability & Side-Chain Chemistry (`INTEGRATION.md` Item)
- **Context:** [`INTEGRATION.md`](INTEGRATION.md) noted that [`knowledge/protein/substitution_chemistry.json`](knowledge/protein/substitution_chemistry.json) and [`analysis/codon_reach.py`](analysis/codon_reach.py) (`DECISIONS.md` `D-015`) needed reconciliation, and our cross-check revealed a subtle histidine (`H`) charge difference (`0` in `substitution_chemistry.json` vs `+0.1` in `src/mechanismbox/chemistry.py`).
- **Mechanism (Molecular chemistry & genetic code):**
  - **Why cytosine base editors (CBEs) reach only 26 of 380 missense swaps:** A CBE fuses a catalytically nicking CRISPR-Cas9 (Clustered Regularly Interspaced Short Palindromic Repeats-associated protein 9) to an enzyme (such as rat APOBEC1) that hydrolyzes the exocyclic amine group ($-\text{NH}_2$) at carbon-4 of **cytosine (`C`)**, turning it into a carbonyl ($=\text{O}$) — **uracil (`U`)**, which DNA replication reads as **thymine (`T`)**. If the guide RNA binds the opposite (template) DNA strand, deaminating a template `C` turns the coding-strand **guanine (`G`)** into **adenine (`A`)**. Both are **pyrimidine-to-pyrimidine / purine-to-purine transitions** (`C->T`, `G->A`); CBEs can never perform **transversions** (swapping a two-ring purine `A/G` for a one-ring pyrimidine `C/T`).
  - **Why `E->K` is the sole CBE charge reversal:** Negatively charged **glutamate (`E`)** is encoded by `GAA` and `GAG`; changing the first `G` to `A` yields `AAA` and `AAG`, which encode positively charged **lysine (`K`)**. By contrast, negatively charged **aspartate (`D`)** is `GAT`/`GAC`, where `G->A` yields `AAT`/`AAC` (**asparagine (`N`)**, polar neutral — charge loss, not reversal!). Reversing `K` or **arginine (`R`)** back to `D` or `E` requires `A->G` (adenine base editor, ABE: TadA deaminating adenine to inosine, read as guanine) or a transversion.
  - **Exact symmetry of CBE and ABE:** Because ABE catalyzes the exact reverse transitions (`A->G` and `T->C`) of CBE (`G->A` and `C->T`), **ABE also reaches exactly 26 of 380 missense swaps**, with **zero overlap** (`0` shared pairs; `52` of `380` combined = `13.7%`), while all single-nucleotide variants (1-nt SNVs) reach `150` of `380` (`39.5%`) and `230` of `380` (`60.5%`) require mutating 2 or 3 bases of the same codon simultaneously!
  - **Histidine protonation at pH 7.0:** Histidine's side-chain imidazole ring has $\mathrm{p}K_a \approx 6.0$. By the Henderson-Hasselbalch relation, the fraction carrying a $+1$ protonated imidazolium charge at physiological $\mathrm{pH} = 7.0$ is:
    $$f_{+} = \frac{1}{1 + 10^{\mathrm{pH} - \mathrm{p}K_a}} = \frac{1}{1 + 10^{7.0 - 6.0}} = \frac{1}{11} \approx 0.091 \approx +0.1$$
    Both conventions (`0` formal integer vs `+0.1` time-averaged fractional charge) are now explicitly documented together in [`substitution_chemistry.json`](knowledge/protein/substitution_chemistry.json), alongside the full verified `mutagenesis_reachability` block (`400/400` BLOSUM62 cells, `20/20` Zamyatnin volumes, and `20/20` Kyte-Doolittle hydropathies verified identical across `mechanismbox`, `substitution_chemistry.json`, and `variantbox`).

---

### 5. Invalid RFC 8259 JSON (`NaN` Literals) & Unremoved `SUMMARY` Verbatim Quote
- **Symptom:** Scanning all JSON files in the repository with strict constant parsing found **17 non-standard `NaN` tokens** across [`knowledge/evidence/hanna2021_measured_qc.json`](knowledge/evidence/hanna2021_measured_qc.json) (7 entries where Hanna et al. 2021 did not publish a cross-arm correlation) and [`research/u12-curation.json`](research/u12-curation.json) (10 entries where genes had zero stop-gain guides so area under the receiver operating characteristic curve, AUROC, was undefined). In addition, [`research/u7-alignment.json`](research/u7-alignment.json) still held a verbatim `quote` on source `s1` after `s1` was downgraded to `"read": "SUMMARY"` (`STATE.md` line 13).
- **Mechanism:** Python's `json.dumps()` defaults to `allow_nan=True`, emitting bare JavaScript `NaN` literals that violate **RFC 8259** (the Internet Engineering Task Force JSON standard) and crash `JSON.parse()` in browsers/Cloudflare Workers, `jq`, Rust, and Go.
- **Fix:** Replaced all bare `NaN` tokens with standard JSON `null` (`allow_nan=False`), removed the `SUMMARY` excerpt in `u7-alignment.json` (preserving its paraphrased claim in `nodes`), and added strict RFC 8259 + `FULL`/`PART` quote enforcement to [`groundtruth/validate.py`](groundtruth/validate.py), [`casestudies/log_case.py`](casestudies/log_case.py), and [`check_all.py`](check_all.py).

---

### 6. Validator Schema Drift, Multi-Stage Smoke Agent, `.gitignore`, `sync.sh`, and Dashboard Sync
- **[`groundtruth/validate.py`](groundtruth/validate.py) & [`groundtruth/SCHEMA.md`](groundtruth/SCHEMA.md):**
  - Added the 7th mechanism class `"every tested partner lost at once with normal abundance"` (established in `D-027` / `D-044` for cofactor/nucleotide defects like KRAS `S17N` and already emitted by `groundtruth/merge_dismech.py`, which previously would have been rejected by `validate.py`).
  - Fixed Python's `isinstance(True, int)` trap (`bool` subclasses `int` in Python, so `position: true` or `value: false` previously passed validation!) and rejected `NaN`/`Infinity` values and `SCAN` verbatim quotes.
- **[`harness/smoke_agent.py`](harness/smoke_agent.py) (`STATE.md` line 23 bug):**
  - Previously stopped after locking Stage 1 (`could not work out the answer format from describe; stopping`) because `submit`'s `next` payload does not carry `final_submission` inline; BroadBox writes `stage-2/answer-format.md` into the lab folder and updates `describe` for the newly unlocked stage, including an explicit `The form of an answer, with empty values:` JSON skeleton. Updated `smoke_agent.py` to parse that JSON skeleton (including integer bounds and structured JSON objects like `mechanisms` in `ffff-proto4`) and read `stage-<n>/answer-format.md` / re-query `describe` across all stages.
- **[`harness/leak_audit.py`](harness/leak_audit.py):**
  - Corrected two stale output strings that still claimed 3- and 2-decimal matching (removed in `D-041` due to p-value false positives) and added Windows directory-junction detection (`os.path.isjunction`) alongside `os.path.islink`.
- **[`.gitignore`](.gitignore), [`sync.sh`](sync.sh), and [`dashboard/build_status.py`](dashboard/build_status.py):**
  - Narrowed `.gitignore` from blanket `runs/` and `data/` (which silently blocked `git add -A` from staging new `runs/u*.json` sandbox baseline files and `data/*.py` curation scripts!) to `data/raw/`, `data/processed/`, `runs/*/`, `runs/credit_curve-*.json`, and `*.egg-info/`.
  - Updated `sync.sh` (preserving Unix LF line endings) to auto-discover every `starter/sandboxes/ffff-proto*` directory for both `leak_audit.py` and `sandboxes/` mirroring (previously hardcoded to stop at `ffff-proto3` for leak checks and `ffff-proto2` for mirroring, missing `ffff-proto3`/`proto4`/`proto5`).
  - Added explicit `encoding="utf-8"` and preserved per-protein missense MCC and ceiling-percentage fields in `dashboard/build_status.py`.

---

## Verification Summary (`python -P check_all.py`)

| Check Suite | Scope | Result |
|---|---|---|
| **1. RFC 8259 JSON Compliance** | All `.json` files across repository | **Pass** (`0` `NaN`/`Infinity` or syntax errors) |
| **2. Provenance & Quote Validators** | `groundtruth/`, `casestudies/` (36), `research/` (17) | **Pass** (`FULL`/`PART` verbatim-quote rule enforced) |
| **3. Cross-Workstream Chemistry** | `mechanismbox`, `substitution_chemistry.json`, `variantbox`, genetic code | **Pass** (`400/400` BLOSUM62, `20/20` volumes/hydropathy, `26/380` CBE pairs match) |
| **4. Sandbox No-Leak Audits** | Every built `starter/sandboxes/ffff-proto*` | **Pass** (`0` leaks across all checked surfaces) |
| **5. `sandbox_eval` Unit Suite** | `sandbox_eval/tests` | **Pass** (`147` tests) |
| **6. `mechanismbox` Suites** | `tests/test_knowledge.py` + `tests/test_episode.py` + live `sandbox_eval` | **Pass** (`39` + `43` = `82` checks) |
| **7. `variantbox` Suite** | `variantbox/tests` (`pytest`) | **Pass** (`53` passed, `1` optional CLI skipped, `0` errors/failures) |

