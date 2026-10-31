\name{keyed_numeric_compare}
\alias{keyed_numeric_compare}
\alias{scwbstatistics::keyed_numeric_compare}
\title{Keyed Paired Numeric Comparison}
\description{
Compare numeric observation tables through explicit corresponding keys and value
columns. This operation computes paired errors and descriptive metrics, without
inferring experimental design, biological replication or statistical significance.
}
\details{
Invoke \code{scwbstatistics::keyed_numeric_compare} through
\code{scworkbench::wb_session_run_op()} with \code{a} and \code{b}, both
\code{wb_prim_obs_table()} inputs. Zero-cell bundles are supported by the existing
ABI4 non-cell table route. No cell identity is manufactured.

Required parameters \code{a_keys}/\code{b_keys} are equally sized ordered vectors
of corresponding composite key columns. \code{a_values}/\code{b_values} are
equally sized ordered vectors of corresponding numeric columns; names can differ
between tables. \code{compare_space} is REQUIRED, either \code{"raw"} or
\code{"rank"}; there is no implicit rank default. Raw space compares original
numeric magnitudes. Rank space applies average-tie ranks independently to each
side within each matched group/value pair, then compares those ranks. It does not
measure magnitude preservation.

\code{group_keys=NULL} means one summary/rank universe per value pair; otherwise
it is a distinct subset of \code{a_keys}. Corresponding grouping columns in b
follow the declared positional key mapping. Groups retain first-appearance order
in a; summary rows then follow value-pair order. Grouping does not create weights
or imply replication. Every matched row has equal weight within its summary.

Optional \code{a_units}/\code{b_units} default to NULL. Both must otherwise name
one character-label column per value pair; repeated unit columns are allowed.
Labels must match on both sides and be constant within each summary. No unit
conversion is performed. Optional \code{a_sizes}/\code{b_sizes} independently
name finite, nonnegative numeric columns to retain; they do not weight errors.

Inputs must be nonempty with unique, nonempty column names. Keys are plain
character, logical, integer or double vectors without missing values; character
keys must be nonempty and numeric keys finite. Integer/double keys are compatible;
other corresponding key types must agree. Duplicate composite keys on either
side and unmatched key sets reject: there is no implicit intersection, row
dropping, positional alignment or cartesian join. Matching compares sorted key
columns directly, without encoding key values with a delimiter.

Value columns must be finite real numeric vectors, including finite zeros.
Missing values, NaN, infinities, nonnumeric values, missing/incompatible unit
labels, negative/nonfinite sizes and overflow in differences/squared errors
reject the entire run. A nonfinite result from Pearson arithmetic also rejects.
Key/value/unit/size roles must be disjoint within each
table; keys, values and sizes are distinct within each role. Classed columns and
matrix/list columns are unsupported in declared roles. Validation covers all
declared rows, not a silently selected finite subset.

Output \code{comparison}, an obs_table of type \code{keyed_numeric_compare},
retains \code{pair_row} (a input row), both typed key sets under
\code{a_key__}/\code{b_key__}, declared sizes under \code{a_size__}/\code{b_size__},
\code{a_value_column}/\code{b_value_column}, paired raw values \code{a}/\code{b},
compared values \code{a_cmp}/\code{b_cmp}, \code{delta=a_cmp-b_cmp},
\code{abs_delta}, and \code{squared_error=delta^2}. Numeric paired values are
doubles; key and size types are retained. Rows follow a input order then value
pair order. \code{unit} is the declared original measurement label or NA when
undeclared; \code{compare_unit} is that label in raw space and \code{"rank"} in
rank space. Squared errors and MSE have squared comparison units.

Output \code{summary}, type \code{keyed_numeric_compare_summary}, contains
\code{group__} keys, value-column names, comparison space, units, \code{n_pairs},
mean signed error, MAE, MSE, RMSE, Pearson correlation, uncentered cosine and
\code{raw_sign_agreement}. The error formulas follow existing
\code{cell_vector_compare}: a minus b, mean absolute error and square root of
mean squared error. It additionally emits squared error components and MSE.
Raw sign agreement always compares the original numeric signs, including zeros;
all other summary metrics compare the explicitly selected comparison space.

One matched pair is sufficient for errors. Pearson is NA with status
\code{fewer_than_two_pairs} for n=1, or \code{constant_values} when either
compared vector is constant. There is no inherited three-cell constraint.
Cosine is the ordinary dot product divided by norms, evaluated after safe
positive rescaling; a zero compared norm gives NA with status \code{zero_norm},
including when both raw vectors are zero. Nonzero constant vectors can have
defined cosine and undefined Pearson. Otherwise metric status is \code{ok}.
Ranked constant/zero raw vectors have positive equal average ranks: their cosine
is a rank-space metric, not raw-vector shape. Raw mode must be selected for raw
zero-norm shape and magnitude preservation. Metadata records direction, policies,
column mappings and ordering. Both outputs share one promotion closure.

The existing seven operation declarations and scientific implementations are
unchanged. This method reuses its owning package's plain key-type helper and
standard subtraction/rank/error conventions; it does not invoke another pack's
private helpers. Whole inputs and outputs are materialized in R. Sorted matching
and grouping avoid a cartesian intermediate; rank/ordering costs scale with row
sorting and requested value columns. No large-table, GPU or biological
qualification is implied.
}
\examples{
\dontrun{
library(scworkbench)
wb_operation_pack_load("scwbStatistics")
b <- wb_init_bundle("/new/private/comparison.bundle")
fit <- wb_session_run_op(wb_session_new(), b,
  "scwbstatistics::keyed_numeric_compare", inputs = list(
    a = wb_prim_obs_table(data.frame(id=c("u","v"), estimate=c(1,3))),
    b = wb_prim_obs_table(data.frame(key=c("v","u"), observed=c(1,1))),
    a_keys="id", b_keys="key", a_values="estimate", b_values="observed",
    compare_space="raw"))
wb_session_promote_current(b, fit$session, outputs="comparison")
}
}
