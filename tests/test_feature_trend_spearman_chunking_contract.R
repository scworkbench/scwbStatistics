test_chunk_merge_and_observation <- function() {
  statistics_activate_pack()
  tmp <- tempfile("scwb_feature_trend_chunk_")
  b <- wb_init_bundle(tmp, overwrite = TRUE)
  on.exit(wb_close_bundle(b), add = TRUE)

  cells <- paste0("c", seq_len(12))
  wb_define_cells(b, cells)

  pt <- stats::setNames(seq_len(length(cells)), cells)
  mat <- Matrix::Matrix(
    rbind(
      seq_len(12),               # strong up
      rev(seq_len(12)),          # strong down
      rep(c(0, 1), 6),           # patterned
      rep(c(1, 0), 6),           # patterned inverse
      c(rep(0, 6), rep(5, 6))    # step up
    ),
    sparse = TRUE,
    dimnames = list(paste0("g", seq_len(5)), cells)
  )
  wb_attach_matrix(b, matrix_id = "RNA_counts", mat = mat, feature_type = "gene")

  s0 <- wb_session_new()
  r1 <- wb_session_run_op(
    session = s0,
    bundle = b,
    op_name = "feature_trend_spearman",
    inputs = list(
      matrix = "RNA_counts",
      pseudotime = wb_prim_cell_vector(pt, value_type = "continuous"),
      cell_set = "all",
      min_cells = 1L,
      features = paste0("g", seq_len(5)),
      min_pct_nonzero = 0,
      min_sd = 0,
      p_adjust_method = "BH",
      chunk_size = 128L
    )
  )

  wb_session_discard(r1$session)
  s1 <- wb_session_new()
  r2 <- wb_session_run_op(
    session = s1,
    bundle = b,
    op_name = "feature_trend_spearman",
    inputs = list(
      matrix = "RNA_counts",
      pseudotime = wb_prim_cell_vector(pt, value_type = "continuous"),
      cell_set = "all",
      min_cells = 1L,
      features = paste0("g", seq_len(5)),
      min_pct_nonzero = 0,
      min_sd = 0,
      p_adjust_method = "BH",
      chunk_size = 2L
    )
  )

  t1 <- r1$run$outputs$trend_table$table
  t2 <- r2$run$outputs$trend_table$table
  t1 <- t1[order(t1$feature_id), , drop = FALSE]
  t2 <- t2[order(t2$feature_id), , drop = FALSE]
  rownames(t1) <- NULL
  rownames(t2) <- NULL

  stopifnot(identical(as.character(t1$feature_id), as.character(t2$feature_id)))
  stopifnot(isTRUE(all.equal(t1, t2, tolerance = 1e-12, check.attributes = FALSE)))

  wb_session_discard(r2$session)
  audited <- wb_operation_pack_sdk_run(b, "scwbstatistics::feature_trend_spearman", list(
    matrix = "RNA_counts", pseudotime = wb_prim_cell_vector(pt, "continuous"),
    features = paste0("g", 1:5), chunk_size = 2L, min_cells = 1L,
    min_pct_nonzero = 0, min_sd = 0, p_adjust_method = "BH"))
  wb_operation_pack_sdk_assert(audited)
  usage <- audited$read_observations[[1L]]
  stopifnot(usage$completion == "complete", usage$selection_mode == "ordered_features", usage$call_count == 3L,
    identical(vapply(usage$calls, `[[`, integer(1), "feature_count"), c(2L, 2L, 1L)),
    identical(t2$p_val_adj, stats::p.adjust(t2$p_val, "BH")))
  wb_session_discard(audited$result$session)
  TRUE
}
