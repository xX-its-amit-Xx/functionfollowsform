# Ground-truth record schema

One JSON file per record, named `<gene>-<change>-<source>.json` in lowercase with hyphens,
for example `brca2-d2723n-hdr-assay.json`.

```json
{
  "id": "brca2-d2723n-hdr-assay",
  "gene": "BRCA2",
  "sequence_id": "P51587",
  "position": 2723,
  "ref_aa": "D",
  "alt_aa": "N",
  "quantity": "homology-directed repair activity",
  "value": 0.21,
  "scale": "fraction of wild-type activity, 0 = null, 1 = wild type",
  "direction": "lower is more damaging",
  "call": "damaging",
  "system": "HeLa cells, DR-GFP reporter",
  "cell_line": "HeLa",
  "evidence_tier": "T3",
  "mechanism_class": "lost interface",
  "source": {"id": "...", "title": "...", "url": "https://doi.org/...", "read": "FULL",
             "where": "Results, Table S1"},
  "computed": false,
  "agent_findable_in_one_query": true,
  "notes": "..."
}
```

## Fields

**Required**: `id`, `gene`, `position`, `alt_aa`, `quantity`, `source` (with `url` and `read`),
`evidence_tier`, `computed`, `agent_findable_in_one_query`.

- `agent_findable_in_one_query`: `true` if an agent with a browser could retrieve this fact in a
  single query (a public API, a database page, an abstract). The agent in the box HAS internet
  access, so such a fact is **not scorable as discovery** - it is only usable as one link in a
  causal chain the agent has to assemble (`DECISIONS.md` D-025). Be honest here; almost everything
  from a public API is `true`.

- `sequence_id`: the reference sequence the position is numbered against. **Required when the gene
  is one of the four whose screen numbering is not UniProt canonical**: BRCA1 is `P38398-7`,
  HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396`. A position without its sequence id
  is ambiguous and will be rejected by review even if the validator passes it.
- `evidence_tier`: `T1` a screen or large-scale readout; `T2` follow-up data in cells (knock-in,
  rescue, protein level, localisation, imaging); `T3` a purified-protein or structural result
  (activity, binding, stability, a structure).
- `mechanism_class`: one of `lost interface`, `misfolding or destabilisation`, `mislocalisation`,
  `splicing or RNA level`, `dominant-negative or gain-of-function toxicity`,
  `every tested partner lost at once with normal abundance` (for upstream cofactor or nucleotide
  defects such as KRAS S17N; `DECISIONS.md` D-027, D-044), `unexplained`.
  **`catalytic loss` is deliberately not offered**: zero of 3,537 measured positions in this gene
  panel fall in a UniProt active site, so it is a class nothing here can be right about while still
  being guessable into (`DECISIONS.md` D-020).
- `computed`: `true` if the value came from a calculation (burial, charge change, a predictor)
  rather than a measurement. Computed records are usable but are never counted as observed.
- `cell_line`: required for anything measured in cells. Essentiality depends on the line, so a
  value from one line is not interchangeable with another (`DECISIONS.md` D-016). Our screens are
  HAP1, MELJUSO, OVCAR8, HA1E and A375.

## What the validator enforces

A missing required field, an unknown `evidence_tier`, an unknown `read` tag, an unknown
`mechanism_class`, a non-numeric `value`, an `id` that is not lowercase-hyphen, a missing
`sequence_id` for the four non-canonical genes, and a duplicate `id`.
