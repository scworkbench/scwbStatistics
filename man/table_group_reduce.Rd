\name{table_group_reduce}
\alias{table_group_reduce}
\alias{scwbstatistics::table_group_reduce}
\title{Table Group Means and Counts}
\description{Unweighted arithmetic means on non-cell observation rows, grouped by declared composite keys.}
\details{Inputs: table obs_table, required group_columns and value_columns. Ordinary scalar columns only; value columns must be integer/double. Repeated observations are included equally, not deduplicated. Groups retain first occurrence; values retain declaration order. Output summaries retains grouping columns and adds value_column, score_mean, n_rows_group, n_valid and n_dropped. These output names cannot be grouping columns. Group/value roles must not overlap.
missing_group_policy defaults error; drop removes rows with NA/NaN/empty character keys. Infinite numeric keys always reject. nonfinite_policy defaults error; omit drops nonfinite numeric values separately per value column. All omitted yields NA_real_ and n_valid0, distinct from total group rows. Empty input yields a typed zero-row output. No weights, expressions, callbacks or inferred experimental design.}
