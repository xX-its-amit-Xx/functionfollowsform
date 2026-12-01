# Adding a ground truth

Designed so several people and agents can add records at once without merge conflicts:
**one record per file, append-only. Never edit a shared list.**

## Where things go

| Folder | One file per | Validator |
|---|---|---|
| `groundtruth/` | one measured or annotated fact about one amino-acid change | `python -P groundtruth/validate.py` |
| `casestudies/` | one worked case, optionally with a step-by-step mechanism chain | `python -P casestudies/log_case.py <file>` |
| `runs/` | one scored run of an agent or strategy in the box | - |

Because every record is its own file, two people adding records touch different files and git
merges them cleanly. The dashboard and the box's tables are both **generated** from these folders,
so nothing has to be edited by hand in two places.

## Steps

1. Write your record as JSON into a scratch directory, to the schema in `groundtruth/SCHEMA.md`.
2. Run the validator. It refuses a record with a missing field, an unknown evidence tier or a
   missing read tag, so a bad record never reaches the repository.
3. Commit the new file. Do not edit any existing file.
4. `python -P dashboard/build_status.py` regenerates the dashboard data from every folder.

## Rules that the validator cannot check, and that reviewers will

- **Every fact carries how its source was read**: `FULL`, `PART`, `SCAN`, `ABSTRACT`, `SUMMARY`,
  `SECONDHAND` or `NOT-OPENED`. Quote verbatim only from `FULL` or `PART`, with the section.
- **Say the measure with every number**, especially a zero: "0 of 380 substitution pairs" rather
  than "none available". A zero is usually a property of the measure, not of biology.
- **Before trusting any group difference, list what else differs between the groups** - variant
  type first, then gene, then cell line, then guide count. In this project stop-gain changes have
  confounded three separate results; see `DECISIONS.md` D-024.
- **A computed label is marked computed, never observed.** A predicted structure is labelled
  predicted, every time.
- **Our own reports are never sources.** Cite the primary record.
- **No proprietary data and no hidden answers** in any tracked file. `.gitignore` excludes
  `**/private/` and `**/local/`; keep it that way.
