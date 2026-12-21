test_seurat_wilcox_effect_ranks_adjustment <- function() {
  f <- statistics_fixture()
  on.exit(wb_close_bundle(f$bundle))
  # Unequal groups, sparse genes, boundary detection, zeros and tied values.
  values <- rbind(boundary = c(4, rep(0, 11)), constant = rep(2, 12),
    absent = rep(0, 12), rare = c(rep(0, 11), 3),
    x = c(8, 8, 7, 6, 0, 0, 0, 0, 0, 0, 0, 0),
    y = c(1, 0, 3, 5, 6, 1, 1, 1, 3, 8, 5, 5))
  colnames(values) <- f$cells
  wb_attach_matrix(f$bundle, "expr", Matrix::Matrix(values, sparse = TRUE), feature_type = "gene", layer = "log1p_relative_counts")
  a <- 1:4
  b <- 5:12
  run <- function(...) statistics_execute(f, "de_wilcox_seurat", list(matrix = "expr"),
    list(group_a = f$cells[a], group_b = f$cells[b], ...))$outputs$de_table$table
  t <- run(chunk_size = 1L)
  stopifnot(identical(t, run(chunk_size = 6L)),
    setequal(t$feature_id, c("boundary","constant","x","y")))
  fc <- log2((rowSums(expm1(values[, a])) + 1) / length(a)) -
    log2((rowSums(expm1(values[, b])) + 1) / length(b))
  p <- apply(values, 1L, function(v) if (length(unique(v)) == 1L) 1 else
    stats::wilcox.test(v[a], v[b], exact = FALSE)$p.value)
  stopifnot(max(abs(fc[t$feature_id] - t$avg_log2FC)) < 1e-10,
    max(abs(p[t$feature_id] - t$p_val)) < 1e-12,
    max(abs(pmin(1, p[t$feature_id] * nrow(values)) - t$p_val_adj)) < 1e-12,
    !nrow(run(min_log2fc = 99)), nrow(run(min_pct = 0)) == 6L)
  groups <- wb_prim_cell_vector(stats::setNames(rep(c("A", "B"), c(4L, 8L)), f$cells), "categorical")
  markers <- statistics_execute(f, "markers_wilcox_seurat", list(matrix = "expr", clusters = groups),
    list(min_log2fc = log2(1.5), chunk_size = 2L))$outputs$markers$table
  manifest <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbStatistics", mustWork = TRUE))
  operation <- Filter(function(op) op$name == "markers_wilcox_seurat", manifest$operations)[[1L]]
  outputs <- operation$public_interface$outputs
  columns <- outputs[[1L]]$columns
  empty <- statistics_execute(f, "markers_wilcox_seurat", list(matrix = "expr", clusters = groups),
    list(min_log2fc = 99, only_positive = FALSE))$outputs$markers$table
  stopifnot(nrow(empty) == 0L, nrow(markers) > 0L, outputs[[1L]]$name == "markers",
    all(nzchar(vapply(columns, `[[`, "", "description"))))
  for (result in list(markers, empty)) {
    stopifnot(identical(vapply(columns, `[[`, "", "name"), names(result)),
      identical(vapply(columns, `[[`, "", "type"), unname(vapply(result, typeof, ""))))
  }
  positive <- run(only_positive = TRUE, min_log2fc = log2(1.5))
  stopifnot(all(markers$avg_log2FC >= log2(1.5)),
    identical(positive$feature_id, markers$feature_id[markers$cluster == "A"]),
    identical(positive$p_val_adj, markers$p_val_adj[markers$cluster == "A"]))
  TRUE
}
