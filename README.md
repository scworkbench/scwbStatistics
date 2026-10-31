# scwbStatistics

`scwbStatistics` is the ABI v4 statistical operation pack for scworkbench.
Installation is inert. Activate it explicitly:

```r
library(scworkbench)
wb_operation_pack_load("scwbStatistics")
wb_list_ops()
```

It contributes `scwbstatistics::de_wilcox`,
`scwbstatistics::markers_topn`, `scwbstatistics::cell_vector_assoc`,
`scwbstatistics::cell_vector_association`,
`scwbstatistics::cell_vector_compare`,
`scwbstatistics::feature_trend_spearman`, and
`scwbstatistics::keyed_group_contrast`. Unqualified calls resolve only when
one active operation has that short name; provenance records the qualified
identity.

Core resolves typed inputs and owns identifiers, private staging, promotion,
receipts, provenance, and bundle publication. The pack receives only typed
readers and sanctioned output writers. Finalized outputs remain inspectable
without this package, while execution and strict replay require the exact
compatible pack identity.

`cell_vector_assoc` is the narrower continuous-by-categorical predecessor and
returns `assoc_summary` plus `group_stats`. `cell_vector_association` is a
semantically distinct typed dispatcher supporting categorical/categorical,
continuous/categorical, and continuous/continuous inputs and returns `summary`
plus method-specific `detail`. Neither operation is an alias.

`feature_trend_spearman` partitions the manifest-bound feature sequence into
contiguous batches no larger than `chunk_size`, performs one typed matrix read
per batch, merges in feature order, and applies `p_adjust_method` once to the
complete merged universe. Core authenticates this declaration and retains its
own observed reader-call batches before permitting publication.

The 0.1.1 compatibility revision migrated only the feature-trend read schedule to
core-issued typed feature partitions. Statistics are combined before ONE global
p-value adjustment; method/defaults/output meanings remain unchanged. Requires
core >=0.1.1,<0.2.0 and ABI4. The other five operation declarations are unchanged.
Prior ABI2 pack/definition identities and profile receipts are not reused.
The 0.1.1 checkpoint contained the six original operations. Version 0.1.2 adds
the seventh operation below. No pseudobulk operation is included.
See notes/abi4_compatibility.md for the earlier migration contract.

## Keyed directed group contrasts (0.1.2)

`scwbstatistics::keyed_group_contrast` accepts non-cell `summaries` and `pairs`
observation tables. Explicit ordered composite keys select each directed pair;
requested numeric columns produce target-minus-reference differences. Units and
group sizes can be declared and retained alongside original paired values and
map metadata. Duplicate keys/pairs, missing matches, nonfinite values and
mismatched units reject the run. No DE test or design inference is performed.
See `help("keyed_group_contrast", package="scwbStatistics")` for the complete
column, policy, ordering and materialization contract. All six existing methods
retain their accepted declarations and scientific implementations.
