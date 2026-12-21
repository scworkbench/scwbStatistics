#' Register the scwbStatistics operation pack
#'
#' Installation is inert. This zero-argument entry point is invoked only by
#' scworkbench's explicit operation-pack activation boundary.
#'
#' @return A validated scworkbench operation-pack registration.
#' @export
register_operation_pack <- function() {
  scworkbench::wb_operation_pack_register(
    system.file("scworkbench", "operation-pack.json", package = "scwbStatistics"),
    list(
      `scwbstatistics::grouped_detection_summary` = .run_grouped_detection_summary,
      `scwbstatistics::membership_contrast_summary` = .run_membership_contrast_summary,
      `scwbstatistics::de_wilcox` = .run_de_wilcox,
      `scwbstatistics::markers_topn` = .run_markers_topn,
      `scwbstatistics::de_wilcox_seurat` = .run_de_wilcox_seurat,
      `scwbstatistics::markers_wilcox_seurat` = .run_markers_wilcox_seurat,
      `scwbstatistics::cell_vector_assoc` = .run_cell_vector_assoc,
      `scwbstatistics::cell_vector_association` = .run_cell_vector_association,
      `scwbstatistics::cell_vector_compare` = .run_cell_vector_compare,
      `scwbstatistics::feature_trend_spearman` = .run_feature_trend_spearman,
      `scwbstatistics::keyed_group_contrast` = .run_keyed_group_contrast,
      `scwbstatistics::keyed_numeric_compare` = .run_keyed_numeric_compare,
      `scwbstatistics::matrix_cell_totals` = .run_matrix_cell_totals,
      `scwbstatistics::matrix_group_reduce` = .run_matrix_group_reduce,
      `scwbstatistics::table_group_reduce` = .run_table_group_reduce,
      `scwbstatistics::keyed_project` = .run_keyed_project,
      `scwbstatistics::keyed_identifier_map` = .run_keyed_identifier_map
    )
  )
}
