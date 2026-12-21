\name{matrix_cell_totals}
\alias{matrix_cell_totals}
\alias{scwbstatistics::matrix_cell_totals}
\title{Raw Counts per Cell}
\description{Sum selected nonnegative integer count measurements for each selected cell.}
\details{Invoke through \code{wb_session_run_op} with matrix, optional features and cell_set.
chunk_size controls cells per read and defaults to 1024. Set it to the cell count for a single read. Totals must be below two to the power 53.
The totals output is a continuous cell vector family with one key total. All-zero cells remain zero.
Use the retained family directly as signal for cell_vector_family_qc.}
