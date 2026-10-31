\name{keyed_group_contrast}
\alias{keyed_group_contrast}
\alias{scwbstatistics::keyed_group_contrast}
\title{Keyed Directed Group Contrasts}
\description{
The explicitly activated operation \code{scwbstatistics::keyed_group_contrast}
subtracts reference values from target values in non-cell group-summary tables.
It does not infer experimental design, replication or statistical significance.
}
\details{
Invoke through \code{scworkbench::wb_session_run_op()} with two
\code{wb_prim_obs_table()} inputs: \code{summaries} and \code{pairs}.
Required parameters \code{summary_keys}, \code{target_keys} and
\code{reference_keys} are equally sized ordered character vectors naming the
composite key in summaries and its corresponding columns on each side of pairs.
\code{value_columns} names the finite numeric summary columns to subtract.

\code{unit_columns} defaults to \code{NULL}, meaning units are not declared;
otherwise it names one character label column per value column, allowing the
same unit column for several values. Paired labels must agree exactly; no unit
conversion is performed. \code{size_columns} defaults to \code{NULL}; declared sizes
must be finite, nonnegative numeric values and are retained on both sides.
Sizes do not weight differences or establish replication.

Inputs must have at least one row and unique, nonempty column names. Keys are
plain character, logical, integer or double vectors. Integer and double keys
are compatible; other corresponding key types must match. Missing, nonfinite
or empty character keys reject. Factors and classed key/value/size columns
reject. Summary key/value/unit/size roles must be disjoint. Key and value column
lists are distinct within each role. Target and reference mappings may share a
context column, such as a common batch key.

Duplicate summary composite keys, duplicate directed pairs (even with different
metadata), absent matches, nonnumeric or nonfinite values, negative sizes,
missing units, mismatched paired unit labels and nonfinite subtraction results
reject the entire run. Validation covers all declared summary columns, including
unused summary rows. A reference may be reused by distinct targets. Explicit
self pairs and finite zeros are allowed. All pair-map columns are retained;
they must be plain character, logical or numeric vectors.

The output \code{contrasts} is an \code{obs_table} of type
\code{keyed_group_contrast}, entity kind \code{directed_group_pair_value}.
Rows follow pair-input order, then \code{value_columns} order. Columns include
\code{pair_row}, every original map column under \code{pair__}, paired summary
keys under \code{target_key__}/\code{reference_key__}, \code{value_column},
\code{target_value}, \code{reference_value}, \code{difference}, \code{unit},
and declared sizes under \code{target_size__}/\code{reference_size__}.
The paired numeric values are emitted as doubles, typed keys and sizes preserve
their input types. An undeclared unit is \code{NA_character_}; metadata records
\code{unit_policy = "not_declared"}. The metadata also records mappings,
direction, fixed rejection policies and row order.

Whole input/output tables are materialized in R. Exact columnwise matching uses
time proportional to summary rows times pair rows times key count, with no
cartesian intermediate. This method is intended for bounded group summaries;
no large-table performance qualification is implied.

This ABI4 operation uses public non-cell table readers and the owned terminal
primitive writer. It works on a bundle with no cells. Use explicit run or artifact
references for staged or retained table reuse, including the output name
\code{contrasts}. Existing six operations retain their accepted declarations
and scientific implementations.
}
