# Ground truth schema (D-006). One row per amino-acid change, in `cases.json` (public dev set only).
Fields: id, gene, uniprot, position, ref_aa, alt_aa, split ("dev" only here; "heldout" lives in starter/sandboxes/ffff/private/ and never on the dashboard),
stage1_lethal (bool, from screen), lfc (number, stage 2, with assay, cell_line, n_guides), mechanism_class (one of u2's classes or "unexplained"), evidence_tier (T1/T2/T3 per D-001),
difficulty (easy|medium|hard per D-003), db_support {gnomad, clinvar, string, dismech, spatial}, sources [{id, read_tag}], notes.
Rules: every value traces to a primary record; read tag travels; no proprietary Broad data in this file; no row without a source.
Stage 1/2 truth: public screens (BE3D data, Hanna 2021, public DMS). Stage 3 truth: only where T2/T3 evidence exists; otherwise "unexplained".
