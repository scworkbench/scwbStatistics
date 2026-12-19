\name{keyed_identifier_map}
\alias{keyed_identifier_map}
\title{Apply an Explicit Identifier Crosswalk}
\description{The operation \code{scwbstatistics::keyed_identifier_map} consumes
supplied, provenance-bound observation tables and emits non-destructive
correspondence and audit tables.}
\details{
The \code{records} input declares one character \code{record_key}.
The \code{mapping} input declares distinct character \code{source_key} and
\code{target_key} columns. Source and target namespaces are required nonblank
strings. Identifiers are compared literally as UTF-8 strings.

The \code{matches} output retains the original \code{source_id}, one-based
\code{record_row}, matched \code{target_id} and one-based \code{mapping_row}.
Every valid matching mapping row is retained, including duplicate pairs. Rows
follow input record order, then supplied mapping order. A row with no valid match
has a missing target and mapping ordinal. Missing and empty source IDs receive
\code{missing_source}; other unmatched IDs receive \code{unmatched}. A source
with more than one distinct valid target receives \code{ambiguous}. A source
with one distinct target receives \code{matched}, including duplicate records.

The distinct target count per source and source count per target report
one-to-many and many-to-one relationships. \code{duplicate_pair_count} counts
supplied identical valid source/target pairs. Values reflect the entire valid
mapping, including sources absent from the records input.
\code{mapping_audit} retains every mapping row and marks missing source,
missing target, missing both or valid. Incomplete mapping rows never match.
\code{summary} counts input, mapping, expansion, ambiguity and duplicate rows.
Duplicate mapping rows counts extra occurrences beyond the first valid pair.

Original record payload columns remain in the source table and are linked by
\code{record_row}. Mapping payload columns remain linked by \code{mapping_row}.
Namespaces and declared keys are retained in output metadata, and namespaces
also appear in the correspondence and audit rows. Promotion retains all three
outputs together.

Inputs are read once through core-issued typed table readers, which materialize
the authenticated tables. Supply \code{memory_bytes} to check estimated working memory
after materialization and before expanding the join. The pack imposes no
memory ceiling by default. The separate \code{max_output_rows} limit
defaults to one million.
The operation changes no graph payload or identity. Reconstruction and any score
aggregation require separate explicit operations.
}
\value{The public operation emits \code{matches}, \code{mapping_audit} and
\code{summary} observation-table primitives.}
