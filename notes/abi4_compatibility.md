# Statistics ABI4 compatibility contract

Base 00d1ba6a63d853b146916243bb8035d32528d575 only; exact qualification core
dc56007ff52c5913a61c42360f9b06e961160616. No pseudobulk code is imported.

Root ABI2 -> ABI4, package0.1.0 ->0.1.1, core floor0.1.1. Five operation records
remain unchanged. Only feature_trend_spearman replaces legacy engine chunking
with ordered exactly-once typed FEATURE reads, using the existing features
binding (explicit ordered subset or all) and unchanged chunk_size default128.
Cells come from the authenticated effective axis; the pack selects the same
finite pseudotime cells before the original row calculation. Missing expression,
missing/constant pseudotime, ties, filters, effect/statistics and output sort
remain unchanged. All row results combine BEFORE the original single global
p.adjust over the original complete tested feature family.

One matrix partition plus a finite-cell dense view is live at a time; only row
statistics accumulate across partitions. Output stats/table and axes remain
materialized. Feature partitioning is not a total-memory or atlas-scale claim.
ABI4 permits future alignment=none non-cell inputs through existing generic
core policy; this revision adds no table consumer, fake cells, model registry,
executor or core changes. G4/G5 consumer work remains a later serial dispatch.

Identity schemes change to ABI4 for all definitions/manifest/pack. Five unchanged
declaration payloads preserve their content hashes, not their scheme or installed
distribution identity. Trend declaration changes its content hash. Existing ABI2
source must remain available for historical execution/replay; current profile
receipts do not qualify this local candidate.

Observed ABI4 compatibility consequence: multi-output maps are returned in
canonical port-name order (`detail,summary` and `comparison,summary`), rather
than the ABI2 declaration order. Every named primitive, scientific table row/
column order and value remains exact. Select outputs by name, not list position.
This is not a promise of byte-identical historical receipts or run parameters.
