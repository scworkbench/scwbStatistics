.run_matrix_cell_totals <- function(readers, writers, params, context) {
  grant <- context$inputs$matrix
  cells <- as.character(grant$cells)
  .assert(length(cells) && length(grant$features), "matrix_cell_totals: empty selection.")
  totals <- numeric(length(cells))
  for (features in scworkbench::wb_partition_axis(grant$features, params$chunk_size)) {
    view <- readers$matrix_chunks()
    .assert(identical(as.character(view$cell_id), cells) &&
      identical(as.character(view$feature_id), as.character(features)),
      "matrix_cell_totals: partition axes changed.")
    # Core enforces nonnegative_integer_v1 while reading the selected counts.
    totals <- totals + as.numeric(Matrix::colSums(view$values))
    .assert(all(is.finite(totals) & totals < 2^53),
      "matrix_cell_totals: total exceeds exact integer range.")
  }
  writers$write_terminal_primitive("totals", scworkbench::wb_prim_cell_vector_family(
    key=rep("total", length(cells)), cell_id=cells, value=totals,
    value_type="continuous", meta=list(measurement="counts", n_features=length(grant$features))))
  invisible(NULL)
}
