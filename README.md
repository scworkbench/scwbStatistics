# scwbStatistics

`scwbStatistics` is the current-contract statistical operation pack for scworkbench.
Installation is inert. Activate it explicitly:

```r
library(scworkbench)
wb_operation_pack_load("scwbStatistics")
wb_list_ops()
```

It contributes seventeen operations, including `matrix_cell_totals`, `grouped_detection_summary`, `de_wilcox_seurat`, `markers_wilcox_seurat`, `membership_contrast_summary`, `de_wilcox`, `markers_topn`,
`cell_vector_assoc`, `cell_vector_association`, `cell_vector_compare`,
`feature_trend_spearman`, `keyed_group_contrast`, `keyed_numeric_compare`,
`matrix_group_reduce`, `table_group_reduce`, `keyed_project`, and
`keyed_identifier_map`, all under the `scwbstatistics::` namespace.
Unqualified calls resolve only when one active operation has that short name;
provenance records the qualified identity.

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

The current declaration uses core-issued typed feature partitions. Statistics
are combined before one global p-value adjustment; changing chunk size does not
change scientific ordering or defaults. Historical numbered-ABI identities and
profile receipts remain historical evidence and are not reused as the current
installed instance identity.

## Keyed directed group contrasts (0.1.2)

`scwbstatistics::keyed_group_contrast` accepts non-cell `summaries` and `pairs`
observation tables. Explicit ordered composite keys select each directed pair;
requested numeric columns produce target-minus-reference differences. Units and
group sizes can be declared and retained alongside original paired values and
map metadata. Duplicate keys/pairs, missing matches, nonfinite values and
mismatched units reject the run. No DE test or design inference is performed.
See `help("keyed_group_contrast", package="scwbStatistics")` for the complete
column, policy, ordering and materialization contract. The pre-existing methods retain their accepted scientific implementations.

## Keyed paired numeric comparison (0.1.3)

`scwbstatistics::keyed_numeric_compare` consumes two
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

The current declaration retains the scientific parameter schemas and defaults
of its original twelve methods. DE, marker and trend feature tables carry their actual ordered
feature associations and explicit matrix link; filtered, empty and repeated
feature rows retain that meaning. The grouped association summary remains
unlinked. Matrix selections use the same native getter: one bounded indexed
selection for DE/markers and ordered feature partitions for trend. The latter's
logical input plan is `context$inputs$matrix`, read through `readers$trend_chunks`.
The existing explicit promotion closure is preserved, including both keyed
numeric comparison outputs. Observation detail semantics declare the method's
actual table-type/entity-kind pairs. Core owns all persistence and provenance.
Run `Rscript tests/run_contract_tests.R` with matching private core/pack installs.

`matrix_group_reduce` consumes a selected matrix and exactly one of a categorical `groups` vector or a categorical metadata `group_field`, aligning labels explicitly by cell IDs. It emits native long feature/group
means with total group cell counts and separate finite-value denominators.
`n_positive` counts finite values above zero on the supplied scale.
`positive_fraction` divides by `n_valid` and is missing when that count is zero. Feature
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
uses the compatible core's public source-admission APIs; use the distribution's
source lock and installation receipt to identify the qualified source.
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

`membership_contrast_summary` consumes explicit query/reference memberships and
a query/self/cohort design, with independent reference/query matrix or score-family
sources. It computes exact local means/medians, paired differences and type7
cohort quartiles/IQR, direction and threshold fractions, with equal query
weighting even when neighborhood degrees differ. Only signal/cohort summaries
are retained. Sparse matrix zeros count; absent family tuples do not become zeros.
Units, duplicate/missing/nonfinite/empty policies, finite denominators and output
cardinality are explicit. See its installed help for the complete bounded-read
and statistical contract. The original twelve methods are unchanged.

The membership reducer uses a bounded native numerical helper with at most two
OpenMP workers (serial when OpenMP is unavailable or limited to one worker).
Each neighborhood and cohort retains its ordered arithmetic fold; workers own
separate output positions and scratch buffers. Exact local medians and paired
type-7 quartiles, missing-value denominators, equal query weights and policies
are unchanged. Building this pack requires C++11; no additional runtime package
is required. Feature-tiled matrix access uses core's private temporary read plan.

### Grouped detection (0.1.10)

`scwbstatistics::grouped_detection_summary` reads selected matrix features over
selected cells and aligned categorical `group_field` / optional `stratum_field`.
Strict `value > detection_threshold` (default0) includes sparse zeros as measured.
Request pairs explicitly, for example
`pairs=list(list(key='a_b',feature_a='a',feature_b='b'))`.
Each pair returns shared-denominator marginals and `n00/n01/n10/n11`; standalone
feature denominators may differ when measurements are missing. No pairs are
inferred. See `?grouped_detection_summary` and the installed
`examples/grouped_detection_recipe.R` for policy, limits, depth-strata preparation
and existing-selector recipes. Preparation remains external to this operation.

## Executable operation examples

* [groups.R](inst/examples/groups.R) — Compare two disjoint groups, test trends, count detections and resolve identifiers using imported tables.
* [reductions.R](inst/examples/reductions.R) — Reduce expression by group, align table keys and verify contrast estimates against hand calculations.
* [membership.R](inst/examples/membership.R) — Compare query measurements against matched reference members using explicit cohort and membership tables.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/groups.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbstatistics::de_wilcox")` in scwbClient to see the call template,
argument guidance and installed script path.

## Choose the Wilcoxon convention

For Seurat 5.5.1 LogNormalize effects, pass the full natural log1p normalized
RNA matrix. Here `wb` is a client opened with scwbStatistics, `rna` is a
normalized matrix reference and `labels` is a categorical cell vector reference.

```r
wb$search(test = "wilcoxon", fold_change = "seurat_lognormalize")
wb$method("markers_wilcox_seurat")
out <- wb$ops$scwbstatistics$markers_wilcox_seurat(
  matrix = rna, clusters = labels, min_pct = 0.25,
  min_log2fc = log2(1.5), only_positive = TRUE)
markers <- wb$data(out$markers)
saved <- wb$keep(markers = out$markers)
```

For two groups use `de_wilcox_seurat` with `group_a` and `group_b`. See
`help("wilcox_seurat", package = "scwbStatistics")` for assumptions and
the complete formula. Detection uses exact fractions, and Bonferroni counts
every input gene even after filtering. The p-values follow asymptotic
`wilcox.test` with continuity correction. The older `de_wilcox` and
`markers_topn` retain their original log1p mean differences and adjustment
over filtered genes. The Seurat convention changes the effect and filter.

To check a full cluster marker result independently, save the table returned
by `wb$data(out$markers)` with `saveRDS`. Use the example settings above,
RNA counts normalized to 10,000 per cell, and a TSV with `cell_id` and
`cluster` in original cell order. Run
`Rscript tools/validate_seurat_markers.R source.rds assignments.tsv markers.rds`
with Seurat 5.5.1, SeuratObject and Matrix available. The script compares
the complete eligibility mask and all retained effects, then samples P values.

## Seurat-style Wilcoxon inputs

Pass the result of `scwbrna::matrix_log_normalize` on gene counts to
`de_wilcox_seurat` or `markers_wilcox_seurat`. For equivalent imported
data, declare `feature_type = "gene"` and
`layer = "log1p_relative_counts"` only when the values are already natural
log1p of library-size-normalized counts. These operations apply `expm1`
when calculating group means. Relabelling raw counts changes the meaning
of the reported fold change.

## Installed walkthroughs

Use the qualified name with `wb$guide(operation, format = "list")$walkthrough` to locate the installed copy.

- [`scwbstatistics::de_wilcox`](inst/scworkbench/guides/de_wilcox.md)
- [`scwbstatistics::markers_wilcox_seurat`](inst/scworkbench/guides/markers_wilcox_seurat.md)

### Descriptive summaries

Pass a raw count matrix to `matrix_cell_totals`. The `totals` family has one
key, `total`, on the selected cell axis. The sum includes all selected
features and preserves multiplicity. For grouped QC use the run reference
as `signal` in `scwbgeneprograms::cell_vector_family_qc` with a categorical
`grouping` vector. See the synthetic example in `inst/examples/groups.R`.

For two categorical vectors use `cell_vector_association(method="counts")`.
Missing or empty labels fail by default. With `missing_label_policy="drop"`
the summary records the number of incomplete pairs excluded. The detail
table crosses all remaining levels, including zero-count pairs. Divide
`observed` by `a_total` or `b_total` to obtain the retained
`fraction_within_a` or `fraction_within_b`. This mode runs no test.

For `cell_vector_compare(compare_space="relative_rank")`, pass precomputed
ranks in [0,1] over **the same full review axis**, padded with NA outside
each population. Core intersects selected input axes before execution, so
separately trimmed vectors lose one-sided cells. Keep the full cell selection.
The comparison retains every selected ID, labels shifts from A to B as
`shared`, `entered`, `exited` or `neither`, and reports A minus B on the
original scales. Only shared finite pairs contribute to the summary.
Spearman and Kendall measure concordance, while delta statistics use the
retained ranks directly. Raw and rank modes still require three finite pairs.
