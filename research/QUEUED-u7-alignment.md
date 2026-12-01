# Queued unit u7: aligning case studies with databases (Amit, 2026-12-01)
Goal: find which mechanism classes/pathways have the most bona fide evidence. Databases: gnomAD, ClinVar, STRING, other PPI (BioGRID, IntAct, HuRI), DisMech, pathway DBs (Reactome).
For each: what it holds, what field answers what question, access (API/bulk), licence, version, limits, and what it is SILENT on (e.g. ClinVar has no cell-death field).
DisMech: unverified; establish what it is, from its own page or paper, before use.
Output: schema for a per-case alignment row and a per-pathway evidence count; flag non-independence (shared curation/literature across DBs).
