# scwbStatistics

`scwbStatistics` is the current-contract statistical operation pack for scworkbench.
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
`scwbstatistics::feature_trend_spearman`,
`scwbstatistics::keyed_group_contrast`, and
`scwbstatistics::keyed_numeric_compare`. Unqualified calls resolve only when
one active operation has that short name; provenance records the qualified
identity.

Core resolves typed inputs and owns identifiers, private staging, promotion,
invocation facts, provenance, and bundle publication. The pack receives only typed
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

## Keyed paired numeric comparison (0.1.3)

The eighth operation, `scwbstatistics::keyed_numeric_compare`, consumes two
non-cell observation tables with explicit corresponding composite key and value
columns. `compare_space` is REQUIRED: choose `raw` for magnitude/error or `rank`
for average-tie ranks within each declared group/value pair. It rejects duplicate
or unmatched keys and nonfinite arithmetic. Optional unit and size columns remain
explicit. Paired outputs retain raw and compared values, a-minus-b differences
and squared errors. Generic summaries provide MSE/RMSE, bias/MAE, Pearson, cosine
and raw sign agreement. One pair is sufficient for error; undefined correlation
and zero-norm shape return NA with status, not perfect agreement. No design or
replication inference is performed. See `help("keyed_numeric_compare",
package="scwbStatistics")` for all matching, grouping, rank, unit and finite
policies. The seven accepted operations retain their definitions/implementations.

## Current declaration migration

The current declaration retains all eight scientific methods, parameter schemas
and defaults. DE, marker and trend feature tables carry their actual ordered
feature associations and explicit matrix link; filtered, empty and repeated
feature rows retain that meaning. The grouped association summary remains
unlinked. Matrix selections use the same native getter: one bounded indexed
selection for DE/markers and ordered feature partitions for trend. The latter's
logical input plan is `context$inputs$matrix`, read through `readers$trend_chunks`.
The existing explicit promotion closure is preserved, including both keyed
numeric comparison outputs. Observation detail semantics declare the method's
actual table-type/entity-kind pairs. Core owns all persistence and provenance.
Run `Rscript tests/run_contract_tests.R` with matching private core/pack installs.

`matrix_group_reduce` consumes a selected matrix and categorical metadata field, aligning labels explicitly by cell IDs. It emits native long feature/group
means with total group cell counts and separate finite-value denominators. Feature
partitions bound reads; partition size cannot change arithmetic order. Sparse zeros
are observations. Missing labels and nonfinite values error by default; explicit
`drop`/`omit` policies record their disposition. See its installed help.

`table_group_reduce` reduces declared numeric columns by explicit non-cell keys.
Rows contribute equally, including repeated observations. Its long native output
keeps first-occurrence group order, declared value-column order, total group rows
and independent finite denominators. Empty inputs produce typed empty tables;
missing groups/nonfinite values error by default, with explicit drop/omit modes.

`keyed_project` copies explicit source columns into an explicit map in map row
order. Unique composite source keys, repeated map keys and exact corresponding
key types are required. Renames are explicit and collisions reject. Unmatched
keys error by default; `keep` retains typed missing projections. Use durable
artifact or staged native references for replay; literals alone do not retain a
source boundary. No arithmetic, implicit coercion or arbitrary row expansion.

A public composed qualification recipe is in
`tests/recipes/generic_reductions_chain.R`: count matrix and categorical metadata
plus one admitted design table feed matrix/table reduction, directed contrasts,
projection and numeric comparison through staged references. Source admission
requires independently accepted local core `d4fbc6f` (not published/integrated).
The recipient prepares only the public ground boundary and replays the five
analytical ancestors; it copies no scientific intermediate into its destination.

Matrix grouping accepts TEXT/INTEGER metadata labels only. REAL metadata rejects
before grouping: explicit source labels are required to prevent lossy numeric
category rendering from merging distinct values. This guard changes no core or
existing operation semantics.

## Explicit identifier crosswalks (0.1.7)

`scwbstatistics::keyed_identifier_map` accepts provenance-bound `records` and
`mapping` observation tables with explicit character key columns and source/target
namespaces. It emits a correspondence table, a complete mapping-row audit and a
summary. Each input row expands to every valid supplied mapping row in original
mapping order. Unmatched and missing IDs remain visible. Distinct target/source
counts expose one-to-many and many-to-one relationships. Duplicate mapping rows
remain present with their pair multiplicity. The correspondence retains original
IDs and one-based input and mapping row ordinals. See
`help("keyed_identifier_map", package="scwbStatistics")`.

`keyed_project` projects payload columns from unique composite source keys in map-row order. `keyed_identifier_map` expands every supplied valid crosswalk row and reports namespace cardinality, ambiguity and invalid mapping records.
