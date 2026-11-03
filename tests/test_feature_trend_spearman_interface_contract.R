test_feature_axis_chunk_declaration <- function() {
  statistics_activate_pack()
  declaration <- wb_operation_pack_inspect("scwbstatistics")$operations$feature_trend_spearman
  read <- declaration$inputs[[1L]]
  stopifnot(is.null(declaration$chunking), read$reader_name == "trend_chunks",
    read$read_mode == "ordered_features", read$block_size_parameter == "chunk_size",
    read$feature_selection_parameter == "features")
  TRUE
}
