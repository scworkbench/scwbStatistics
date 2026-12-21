\name{scwbStatistics-operations}
\alias{scwbstatistics::de_wilcox}
\alias{scwbstatistics::markers_topn}
\alias{scwbstatistics::cell_vector_assoc}
\alias{scwbstatistics::cell_vector_association}
\alias{scwbstatistics::cell_vector_compare}
\alias{scwbstatistics::feature_trend_spearman}
\title{scwbStatistics operation definitions}
\description{The six original ABI v4 definitions activated through \code{scworkbench::wb_operation_pack_load("scwbStatistics")}.}
\details{
\code{de_wilcox} performs two-group Wilcoxon testing. \code{markers_topn}
performs one-versus-rest marker ranking. \code{cell_vector_assoc} is the
narrow continuous-by-categorical predecessor returning \code{assoc_summary}
and \code{group_stats}; \code{cell_vector_association} is a distinct typed
dispatcher returning \code{summary} and method-specific \code{detail}.
\code{cell_vector_compare} compares shared numeric cell vectors in raw or rank
space. The relative_rank mode accepts retained relative ranks on the same full review axis with NA outside each population. It retains missing-side flags and computes A minus B on shared cells. Supply the complete axis because core intersects selected IDs. The counts method of cell_vector_association returns observed counts, both margins and both within-level fractions for complete categorical pairs. Set missing_label_policy to drop to omit incomplete pairs explicitly. \code{feature_trend_spearman} tests feature values against a continuous
cell vector and produces identical canonical output for chunked and unchunked
execution. These are operation names, not exported R functions; inspect live
interfaces with \code{scworkbench::wb_op_interface()} after activation.
}
\examples{
\dontrun{
scworkbench::wb_operation_pack_load("scwbStatistics")
scworkbench::wb_op_interface("scwbstatistics::de_wilcox")
}
}
\seealso{\code{\link{keyed_group_contrast}} and \code{\link{keyed_numeric_compare}} for the additional non-cell operations.}
