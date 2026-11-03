test_filtered_empty_unlinked_and_repeated_feature_rows <- function() {
  f <- statistics_fixture(); on.exit(wb_close_bundle(f$bundle), add = TRUE)
  de <- statistics_execute(f, "de_wilcox", list(matrix = f$matrix), list(
    group_a = f$cells[c(6, 4, 2)], group_b = f$cells[c(12, 10, 8)],
    features = f$features[c(5, 2, 1)], min_pct = 0, p_adjust_method = "BH"))$outputs$de_table
  stopifnot(setequal(de$table$feature_id, f$features[c(5, 2, 1)]),
    identical(order(de$table$p_val_adj, -de$table$avg_log1p_fc), seq_len(nrow(de$table))),
    identical(de$meta$matrix_id, "fixture_matrix"))
  empty <- statistics_execute(f, "de_wilcox", list(matrix = f$matrix), list(
    group_a = f$cells[1:6], group_b = f$cells[7:12],
    features = f$features[3], min_pct = 1, p_adjust_method = "BH"))$outputs$de_table
  stopifnot(nrow(empty$table) == 0L, is.character(empty$table$feature_id))
  unlinked <- statistics_execute(f, "cell_vector_assoc",
    list(vector_cont = f$continuous, vector_group = f$groups),
    list(min_n_per_group = 3L))$outputs$assoc_summary
  stopifnot(identical(unlinked$table$feature_id, "value_by_group"), is.null(unlinked$meta$matrix_id))
  values <- rbind(shared = rep(c(10, 10, 0), each = 4L),
    third = rep(c(0, 0, 10), each = 4L))
  colnames(values) <- f$cells
  wb_attach_matrix(f$bundle, "three_groups", Matrix::Matrix(values, sparse = TRUE), feature_type = "gene")
  groups <- wb_prim_cell_vector(stats::setNames(rep(c("A", "B", "C"), each = 4L), f$cells), "categorical")
  markers <- statistics_execute(f, "markers_topn", list(matrix = "three_groups", clusters = groups),
    list(top_n = 1L, min_pct = 0, p_adjust_method = "BH"))$outputs$markers
  stopifnot(identical(markers$table$feature_id, c("shared", "shared", "third")),
    identical(markers$table$cluster, c("A", "B", "C")))
  # Ten labelled cells are admitted from the original twelve-cell projection.
  groups$value[c(1L, 5L)] <- NA_character_
  subset <- statistics_execute(f, "markers_topn", list(matrix = "three_groups", clusters = groups),
    list(top_n = 1L, min_pct = 0, p_adjust_method = "BH"))$outputs$markers
  stopifnot(identical(subset$table$feature_id, c("shared", "shared", "third")))
  TRUE
}
