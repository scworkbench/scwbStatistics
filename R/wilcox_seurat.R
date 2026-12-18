# A single ranking per feature suffices for every cluster vs its complement.
# Zeros share the lowest midrank. Accumulate only deviations from that rank.
.seurat_row <- function(x, id, code, sizes, focal, params, n_features) {
  n <- as.double(length(x))
  nz <- which(x > 0)
  counts <- tabulate(code[nz], nbins = length(sizes))
  pct_a <- counts / sizes
  pct_b <- (length(nz) - counts) / (n - sizes)
  take <- focal[pmax(pct_a, pct_b)[focal] >= params$min_pct]
  if (!length(take)) return(NULL)

  positive <- x[nz]
  linear <- expm1(positive)
  total <- sum(linear)
  .assert(is.finite(total), "LogNormalize inverse overflow. Check RNA expression scale.")
  group_sum <- function(values) {
    result <- numeric(length(sizes))
    if (length(values)) {
      sums <- rowsum(values, code[nz], reorder = FALSE)
      result[as.integer(rownames(sums))] <- sums[, 1L]
    }
    result
  }
  sums <- group_sum(linear)
  # Seurat adds a pseudocount to the sum, before dividing by group size.
  fc <- log2((sums + 1) / sizes) - log2((pmax(0, total - sums) + 1) / (n - sizes))
  pass <- abs(fc) >= params$min_log2fc
  if (params$only_positive) pass <- pass & fc > 0
  take <- take[pass[take]]
  if (!length(take)) return(NULL)

  n0 <- n - length(nz)
  zero_rank <- (n0 + 1) / 2
  ranks <- rank(positive, ties.method = "average") + n0
  sums_r <- sizes * zero_rank + group_sum(ranks - zero_rank)
  ties <- c(n0, tabulate(match(positive, unique(positive))))
  variance <- sizes * (n - sizes) / 12 *
    (n + 1 - sum(ties^3 - ties) / (n * (n - 1)))
  delta <- abs(sums_r - sizes * (n + 1) / 2)
  p <- if (max(ties) == n) rep(1, length(sizes)) else
    2 * stats::pnorm(-pmax(0, delta - 0.5) / sqrt(variance))
  data.frame(feature_id = id, cluster = names(sizes)[take],
    avg_log2FC = unname(fc[take]), pct_a = unname(pct_a[take]), pct_b = unname(pct_b[take]),
    p_val = unname(p[take]), p_val_adj = unname(pmin(1, p[take] * n_features)))
}

.seurat_wilcox <- function(readers, writers, params, context, markers) {
  grant <- context$inputs$matrix
  n_features <- length(grant$features)
  if (markers) {
    labels <- readers$clusters()
    cells <- as.character(context$effective_cells %||% labels$cell_id)
    group <- as.character(labels$value[match(cells, labels$cell_id)])
    .assert(!anyNA(group) && all(nzchar(group)), "Every selected cell needs a cluster label.")
  } else {
    a <- .chars(params$group_a)
    b <- .chars(params$group_b)
    cells <- c(a, b)
    .assert(!anyDuplicated(cells), "Supply disjoint groups of unique cell IDs.")
    group <- rep(c("A", "B"), c(length(a), length(b)))
  }
  levels <- sort(unique(group), method = "radix")
  code <- match(group, levels)
  sizes <- stats::setNames(as.numeric(tabulate(code)), levels)
  .assert(length(sizes) >= 2L && all(sizes >= 2L),
    "Provide at least two groups with at least two cells each.")
  focal <- if (markers) seq_along(sizes) else 1L
  matrix_id <- NULL
  parts <- scworkbench::wb_operation_pack_map_partitions(
    readers$expression_chunks, grant, function(view, index) {
      if (index == 1L) matrix_id <<- view$matrix_id
      j <- match(cells, view$cell_id)
      .assert(!anyNA(j), "Comparison cell absent from matrix.")
      block <- as.matrix(view$values[, j, drop = FALSE])
      .assert(all(is.finite(block)) && all(block >= 0),
        "Supply finite, nonnegative log-normalized RNA.")
      rows <- lapply(seq_len(nrow(block)), function(i)
        .seurat_row(block[i, ], view$feature_id[i], code, sizes, focal, params, n_features))
      do.call(rbind, rows)
    })
  table <- do.call(rbind, parts)
  if (is.null(table)) table <- data.frame(feature_id = character(), cluster = character(),
    avg_log2FC = numeric(), pct_a = numeric(), pct_b = numeric(), p_val = numeric(), p_val_adj = numeric())
  table <- table[order(table$cluster, table$p_val_adj, -table$avg_log2FC, table$feature_id,
                       method = "radix"), , drop = FALSE]
  rownames(table) <- NULL
  if (!markers) table$cluster <- NULL
  out <- scworkbench::wb_prim_feature_table(table,
    if (markers) "markers_wilcox_seurat" else "de_wilcox_seurat",
    meta = list(matrix_id = matrix_id, adjustment_features = n_features,
                adjustment = "bonferroni", fold_change = "seurat_lognormalize"))
  writers$write_terminal_primitive(if (markers) "markers" else "de_table", out)
  invisible(list(status = "ok"))
}

.run_de_wilcox_seurat <- function(readers, writers, params, context)
  .seurat_wilcox(readers, writers, params, context, FALSE)

.run_markers_wilcox_seurat <- function(readers, writers, params, context)
  .seurat_wilcox(readers, writers, params, context, TRUE)
