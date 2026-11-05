\name{matrix_group_reduce}
\alias{matrix_group_reduce}
\alias{scwbstatistics::matrix_group_reduce}
\title{Matrix Group Means and Counts}
\description{Unweighted feature-by-group arithmetic means using authenticated feature partitions and a categorical metadata field.}
\details{Invoke through wb_session_run_op with matrix and group_field. Selected matrix cells are aligned explicitly to an authenticated ordered metadata snapshot; missing labels reject by default. Optional features select the feature axis. chunk_size defaults32 and controls features per partition, never arithmetic folding. Feature rows retain grant order; groups retain first occurrence in the selected cell axis.
Output summaries is an obs_table with feature_id, group_id, score_mean, n_cells_group, n_valid and n_dropped. Sparse implicit zeros count as observed values. The effective denominator is the per-feature finite count, separate from total labelled group cells. missing_group_policy defaults error; drop excludes missing/empty labels. nonfinite_policy defaults error; omit excludes NA, NaN and infinities per feature. All omitted yields NA_real_ with n_valid0. Empty selected domains or no remaining groups reject; singleton groups are valid. Only authenticated feature blocks/individual rows are materialized, not the whole dense source. No weights or overlapping memberships.}
