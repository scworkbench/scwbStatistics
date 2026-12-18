\name{wilcox_seurat}
\alias{de_wilcox_seurat}
\alias{markers_wilcox_seurat}
\alias{scwbstatistics::de_wilcox_seurat}
\alias{scwbstatistics::markers_wilcox_seurat}
\title{Wilcoxon comparisons with Seurat LogNormalize effects}
\description{Use registered scwbStatistics operations on the entire RNA matrix
after natural log1p library-size normalization. Activate the pack and inspect
the live interface with \code{scworkbench::wb_op_interface()}.}
\details{
Supply \code{group_a} and \code{group_b} as disjoint cell IDs or set references
for \code{de_wilcox_seurat}. For \code{markers_wilcox_seurat}, supply a
categorical cell vector in \code{clusters}. Each level is compared with all
other selected cells. Every group must contain at least two cells.

For each group, compute \code{log2((sum(expm1(x)) + 1) / length(x))}.
Subtract reference from focal to obtain \code{avg_log2FC}. Raw detection
fractions \code{pct_a} and \code{pct_b} measure expression above zero.
The larger fraction must meet \code{min_pct} and the absolute effect must
meet \code{min_log2fc}. With \code{only_positive = TRUE}, the effect must
also be strictly positive.

The two-sided asymptotic rank-sum test uses midranks, tie-adjusted variance,
and continuity correction. Constant rows receive P = 1. Bonferroni uses the
entire matrix feature count per comparison. The outputs \code{de_table}
and \code{markers} retain all qualifying rows irrespective of significance.
Cell-level tests are descriptive. A cluster with no qualifying markers is absent.
}
