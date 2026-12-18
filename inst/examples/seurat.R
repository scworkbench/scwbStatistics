# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
wb_operation_pack_load("scwbStatistics")
set.seed(42)
b <- wb_init_bundle(tempfile())
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
logrna <- log1p(sweep(counts, 2, colSums(counts), "/") * 10000)
wb_attach_matrix(b, "logrna", Matrix::Matrix(logrna, sparse = TRUE), feature_type = "gene")
labels <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
s <- wb_session_new()
de <- wb_session_run_op(s, b, "scwbstatistics::de_wilcox_seurat",
  inputs = list(matrix = "logrna", group_a = cells[1:30], group_b = cells[31:60]))
print(head(de$run$outputs$de_table$table))
markers <- wb_session_run_op(de$session, b, "scwbstatistics::markers_wilcox_seurat",
  inputs = list(matrix = "logrna", clusters = labels, min_pct = 0.25,
                min_log2fc = log2(1.5), only_positive = TRUE))
print(head(markers$run$outputs$markers$table))
invisible(wb_session_discard(markers$session))
wb_close_bundle(b)
