# Arithmetic means over authenticated feature partitions, never a dense source matrix.
.run_matrix_group_reduce <- function(readers, writers, params, context) {
  grant <- context$inputs$matrix
  cells <- as.character(grant$cells); features <- as.character(grant$features)
  .assert(length(cells)>0L && length(features)>0L, "matrix_group_reduce: selected matrix domain is empty.")
  metadata <- readers$cell_groups()
  vector_groups <- !is.null(readers$groups)
  .assert(xor(vector_groups, !is.null(params$group_field)),
    "matrix_group_reduce: supply exactly one of groups or group_field.")
  if (vector_groups) {
    groups <- readers$groups()
    .assert(identical(groups$value_type, "categorical") &&
      identical(as.character(groups$cell_id), cells),
      "matrix_group_reduce: categorical groups must align with selected cells.")
    labels <- as.character(groups$value)
  } else {
    .assert(identical(metadata$schema,"scworkbench.ordered_cell_metadata.snapshot.v1") &&
      identical(as.character(unlist(metadata$cell_id,use.names=FALSE)),cells) &&
      length(metadata$fields)==1L && identical(metadata$fields[[1L]]$value_type,"categorical"),
      "matrix_group_reduce: one categorical group_field aligned to the matrix is required.")
    .assert(metadata$fields[[1L]]$storage_type %in% c("TEXT","INTEGER"),
      "matrix_group_reduce: group_field must use lossless TEXT/INTEGER categorical labels; REAL metadata is rejected. Supply explicit categorical labels at source admission.")
    values <- metadata$fields[[1L]]$values
    .assert(length(values)==length(cells), "matrix_group_reduce: metadata cardinality differs from selected cells.")
    labels <- vapply(values,function(x)if(is.null(x))NA_character_ else as.character(x)[[1L]],character(1))
  }
  missing <- is.na(labels) | !nzchar(labels)
  .assert(params$missing_group_policy == "drop" || !any(missing),
    "matrix_group_reduce: missing/empty group labels; select missing_group_policy='drop' explicitly.")
  levels <- unique(labels[!missing])
  .assert(length(levels)>0L, "matrix_group_reduce: no labelled selected cells remain.")
  groups <- lapply(levels,function(x)which(!missing & labels==x))
  rows <- scworkbench::wb_operation_pack_map_partitions(readers$matrix_chunks,grant,function(view,index){
    .assert(identical(as.character(view$cell_id),cells), "matrix_group_reduce: partition cell order changed.")
    values <- view$values
    part <- lapply(seq_along(view$feature_id),function(i){
      x <- as.numeric(values[i,,drop=TRUE])
      out <- lapply(seq_along(groups),function(j){
        y <- x[groups[[j]]]; masks <- .detection_masks(y)
        valid <- masks$valid
        positive <- sum(masks$positive)
        .assert(params$nonfinite_policy == "omit" || all(valid),
          "matrix_group_reduce: nonfinite value; select nonfinite_policy='omit' explicitly.")
        used <- sum(valid); average <- if(used) mean(y[valid]) else NA_real_
        .assert(!used || is.finite(average), "matrix_group_reduce: finite-value mean overflowed.")
        data.frame(feature_id=as.character(view$feature_id[[i]]),group_id=levels[[j]],
          score_mean=average,n_cells_group=length(y),n_valid=as.integer(used),
          n_dropped=as.integer(length(y)-used), n_positive=as.integer(positive),
          positive_fraction=if(used) positive/used else NA_real_, stringsAsFactors=FALSE)
      })
      do.call(rbind,out)
    })
    do.call(rbind,part)
  })
  out <- do.call(rbind,rows);rownames(out)<-NULL
  .assert(identical(unique(out$feature_id),features), "matrix_group_reduce: output feature order differs from grant.")
  writers$write_terminal_primitive("summaries",scworkbench::wb_prim_obs_table(out,
    table_type="matrix_group_reduce",entity_kind="feature_group",meta=list(
      detection="strict_value_greater_than_zero",
      reduction="unweighted_arithmetic_mean",group_order="first_selected_cell_occurrence",
      row_order="feature_axis_then_group",sparse_implicit_zeros="included",
      missing_group_policy=params$missing_group_policy,nonfinite_policy=params$nonfinite_policy,
      n_missing_group_cells=sum(missing),denominator="per_feature_group_finite_values")))
  invisible(NULL)
}
