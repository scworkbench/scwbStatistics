# Compare populations

## Compare two cell populations

Activate `scwbStatistics`. Inspect `wb$inputs("de_wilcox")` and
`wb$guide("de_wilcox")`. Check the expression scale, which group defines
the direction of change, membership, sample balance and the unit of
replication. For two existing named sets and a suitable matrix, the call
has this form. Replace all three IDs before running it.

```r
de <- wb$ops$scwbstatistics$de_wilcox(
  matrix = "logrna", group_a = "set:treated", group_b = "set:control"
)
print(wb$staged())
```

Check the output names and the multiple-testing correction. Retain the
table you report and record its full key. A cell-level comparison alone
cannot establish reproducibility across donors.

For one comparison per cluster, inspect `wb$guide("markers_wilcox_seurat")` and check its input scale.
