test_feature_axis_chunk_declaration <- function() {
  statistics_activate_pack()
  declaration <- wb_operation_pack_inspect("scwbstatistics")$operations$feature_trend_spearman
  read <- declaration$typed_slice_reads[[1L]]
  stopifnot(is.null(declaration$chunking), read$name == "trend_chunks",
    read$chunk_axis == "features", read$chunk_size_parameter == "chunk_size",
    read$call_discipline == "ordered_partition_exactly_once",
    read$selection$features$parameter == "features")
  TRUE
}
