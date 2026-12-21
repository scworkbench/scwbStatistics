.run_matrix_cell_totals <- function(readers, writers, params, context) {
  grant <- context$inputs$matrix
  cells <- as.character(grant$cells)
  .assert(length(cells) && length(grant$features), "matrix_cell_totals: empty selection.")
  totals <- numeric(length(cells))
  features <- as.character(grant$features)
  offset <- 0L
  for (block in scworkbench::wb_partition_axis(cells, min(params$chunk_size, length(cells)))) {
    view <- readers$matrix_chunks(lazy = TRUE)
    .assert(identical(as.character(view$cell_id), block) &&
      identical(as.character(view$feature_id), features),
      "matrix_cell_totals: partition axes changed.")
    # Core enforces nonnegative_integer_v1 while reading the selected counts.
    sums <- as.numeric(if (inherits(view$values, "IterableMatrix"))
      BPCells::colSums(view$values) else Matrix::colSums(view$values))
    totals[offset + seq_along(block)] <- sums
    offset <- offset + length(block)
    .assert(all(is.finite(sums) & sums < 2^53),
      "matrix_cell_totals: total exceeds exact integer range.")
  }
  writers$write_terminal_primitive("totals", scworkbench::wb_prim_cell_vector_family(
    key=rep("total", length(cells)), cell_id=cells, value=totals,
    value_type="continuous", meta=list(measurement="counts", n_features=length(grant$features))))
  invisible(NULL)
}
