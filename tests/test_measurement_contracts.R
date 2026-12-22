test_statistics_numeric_inputs <- function() {
  statistics_activate_pack()
  for (name in c("de_wilcox", "markers_topn")) {
    slot <- wb_op_interface(paste0("scwbstatistics::", name))$inputs$matrix
    stopifnot(identical(slot$matrix_contract$layers, "any"))
  }
  slots <- wb_op_interface("scwbstatistics::membership_contrast_summary")$inputs
  for (side in c("reference", "query")) {
    matrix_slot <- slots[[paste0(side, "_matrix")]]
    signal <- slots[[paste0(side, "_signal")]]
    stopifnot(isFALSE(matrix_slot$required), isFALSE(signal$required),
      identical(matrix_slot$matrix_contract$layers, "any"),
      identical(signal$vector_contract$role, "any"),
      identical(unlist(signal$vector_contract$value_kinds, use.names = FALSE), "continuous"))
  }
  TRUE
}
