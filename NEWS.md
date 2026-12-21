# scwbStatistics 0.1.12

- In `matrix_cell_totals`, `chunk_size` now counts cells per read instead of features. It defaults to 1024 and has no fixed upper limit.
- Use BPCells column sums for eligible lazy blocks. Keep all-feature selections implicit in the five statistics operations that previously repeated every ID in their parameters.

# scwbStatistics 0.1.11

- Add raw cell totals, descriptive cross-tabulation and retained relative-rank comparison.
- Accept categorical vectors in matrix_group_reduce and report positive counts and fractions.

# scwbStatistics development version

- In `keyed_identifier_map`, set `memory_bytes` to enforce an estimated
  working-memory limit. Omitting it removes the former 512 MiB ceiling.
  The independent `max_output_rows` check still applies.

# scwbStatistics 0.1.9

- Preserve membership contrast semantics with bounded compiled local and cohort reductions, eliminating neighborhood reshaping and repeated summary scans. Request feature-tiled core reads.

# scwbStatistics 0.1.8

- Add generic explicit-membership paired cohort summaries with independent reference matrices/families, exact local mean/median and type7 paired distributions, direction/detection and coverage. Feature/query tiles avoid retaining per-query full-genome artifacts. Uses the already locked matrixStats1.5.0 backend without a dependency upgrade. Existing non-cell methods remain unchanged.


## 0.1.10

- Add grouped_detection_summary for explicit selected features, categorical groups
  and optional strata. One bounded cell pass produces detection summaries and
  explicitly requested pair contingencies with shared eligible denominators.
- Missing labels/nonfinite measurements reject by default, with explicit drop/omit
  policies. No implicit pairs, assay metadata derivation or per-cell output.
