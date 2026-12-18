# Rscript tools/validate_seurat_markers.R input.rds assignments.tsv markers.rds
# The last argument is the data.frame returned by wb$data(out$markers).
# Validation only. No inputs or bundle state are written.
library(Matrix)
library(SeuratObject)
args <- commandArgs(TRUE)
labels <- read.delim(args[2])
rna <- LayerData(readRDS(args[1])[["RNA"]], layer = "counts")
stopifnot(identical(colnames(rna), labels$cell_id))
observed <- readRDS(args[3])
group <- factor(labels$cluster)
design <- sparse.model.matrix(~group - 1)
sizes <- as.numeric(colSums(design))
other <- ncol(rna) - sizes
linear <- rna %*% Diagonal(x = 10000 / colSums(rna))
colnames(linear) <- colnames(rna)
totals <- as.matrix(linear %*% design)
detected <- as.matrix((rna > 0) %*% design)
divide <- function(x, sizes) sweep(x, 2, sizes, "/")
effect <- log2(divide(totals + 1, sizes)) -
  log2(divide(rowSums(totals) - totals + 1, other))
pa <- divide(detected, sizes)
pb <- divide(rowSums(detected) - detected, other)
keep <- pmax(pa, pb) >= 0.25 & effect >= log2(1.5)
indices <- cbind(match(observed$feature_id, rownames(rna)), match(observed$cluster, levels(group)))
cat("All genes", nrow(rna), "groups", length(sizes), "observed", nrow(observed), "expected", sum(keep),
    "effect max error", max(abs(effect[indices] - observed$avg_log2FC)), "\n")
stopifnot(!anyDuplicated(observed[c("cluster", "feature_id")]), all(keep[indices]),
          nrow(observed) == sum(keep), max(abs(effect[indices] - observed$avg_log2FC)) < 1e-6,
          identical(pa[indices], observed$pct_a), identical(pb[indices], observed$pct_b),
          identical(pmin(1, observed$p_val * nrow(rna)), observed$p_val_adj))
cat("Seurat", as.character(packageVersion("Seurat")), "\n")
# Evaluate all qualifying rows against the actual installed FoldChange routine.
for (k in seq_along(sizes)) {
  cells <- colnames(rna)[group == levels(group)[k]]
  rest <- setdiff(colnames(rna), cells)
  rows <- which(indices[, 2] == k)
  if (!length(rows)) next
  vals <- log1p(linear[observed$feature_id[rows], , drop = FALSE])
  se <- Seurat::FoldChange(CreateAssayObject(data = vals), cells.1 = cells,
    cells.2 = rest, norm.method = "LogNormalize")
  stopifnot(max(abs(se$avg_log2FC - observed$avg_log2FC[rows])) < 1e-6)
  pick <- unique(round(seq(1, length(rows), length.out = 5)))
  for (j in pick) {
    y <- as.numeric(vals[j, ])
    p <- wilcox.test(y[group == levels(group)[k]], y[group != levels(group)[k]],
                     exact = FALSE)$p.value
    stopifnot(abs(p - observed$p_val[rows[j]]) < 1e-7)
  }
  cat("PASS cluster", levels(group)[k], "effects", length(rows), "sampled P", length(pick), "\n")
}
