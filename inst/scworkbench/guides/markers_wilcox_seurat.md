# Compare each cluster with the remaining cells

For a single cluster-versus-rest comparison per label, supply the whole cell vector once. The operation iterates over labels. Use an aligned gene expression matrix on the library-normalized natural log1p scale. Inspect the declared scale and coverage first.

```r
wb$method("markers_wilcox_seurat")
result <- wb$ops$markers_wilcox_seurat(matrix = expression, clusters = labels)
result$markers$columns()
result$markers$preview()
```

Choose detection and effect thresholds for your question. Check the treatment of ties, adjustment family and effect definition in the installed method record before comparing results. Cell-level tests alone do not establish replication across donors.

With scwbStatistics active, use `de_wilcox_seurat` for two groups and
`markers_wilcox_seurat` for each cluster against the rest when your RNA
matrix has Seurat LogNormalize values. Both use a two-sided test and
Bonferroni correction across all features. The earlier `de_wilcox` has
different conventions. Check `wb$method("markers_wilcox_seurat")`
for the precise fold change, filtering and direction. Check that the
cluster vector and expression matrix cover the same cells.

## `markers` columns

| Column | R type | Meaning |
| --- | --- | --- |
| `feature_id` | character | Feature ID from the expression matrix. |
| `cluster` | character | Focal cluster label compared with all other selected cells. |
| `avg_log2FC` | double | Focal minus rest log2 expression. Each group uses log2((sum(expm1(x)) + 1) / group size). |
| `pct_a` | double | Fraction of focal cluster cells with expression above zero, from 0 to 1. |
| `pct_b` | double | Fraction of remaining cells with expression above zero, from 0 to 1. |
| `p_val` | double | Two-sided Wilcoxon rank-sum p-value with tie and continuity corrections. All ties give 1. |
| `p_val_adj` | double | Bonferroni p-value across all input features, including filtered features, capped at 1. |

The filters change which rows qualify. All seven columns remain even if no rows qualify.
