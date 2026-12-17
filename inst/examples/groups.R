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
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
run <- function(name, ..., session = wb_session_new()) {
  z <- wb_session_run_op(session, b, paste0("scwbstatistics::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
label <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
score <- function(i) wb_prim_cell_vector(setNames(counts[i, ], cells), "continuous")
a <- score(1)
b_score <- score(2)
de <- run("de_wilcox", matrix = "rna", group_a = cells[1:30], group_b = cells[31:60])
print(head(de$run$outputs$de_table$table))
markers <- run("markers_topn", matrix = "rna", clusters = label)
association <- run("cell_vector_assoc", vector_cont = a, vector_group = label)
paired <- run("cell_vector_association", a = a, b = label)
ranks <- run("cell_vector_compare", a = a, b = b_score)
trend <- run("feature_trend_spearman", matrix = "rna", pseudotime = a)
detection <- run("grouped_detection_summary", matrix = "rna", features = genes[1:3],
                 group_field = "group")
records <- wb_prim_obs_table(data.frame(id = c("x", "y")))
mapping <- wb_prim_obs_table(data.frame(old = c("x", "y"), new = c("X", "Y")))
source <- list(inputs = list(wb_source_input(source_id = "identifiers", role = "mapping",
                  format = "wb_primitive", scope = "in_memory")))
records <- wb_import_table(b, records, "records", source, "id")
mapping <- wb_import_table(b, mapping, "mapping", source, "old")
ids <- run("keyed_identifier_map", records = records, mapping = mapping, record_key = "id",
           source_key = "old", target_key = "new", source_namespace = "lower",
           target_namespace = "upper")
for (z in list(de, markers, association, paired, ranks, trend, detection, ids))
  wb_session_discard(z$session)
wb_close_bundle(b)
