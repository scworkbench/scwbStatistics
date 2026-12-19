.idmap_require <- function(ok, message) {
  if (!isTRUE(ok)) stop(paste0("keyed_identifier_map: ", message), call.=FALSE)
}

.idmap_column <- function(tab, column, label) {
  .idmap_require(is.data.frame(tab) && !anyDuplicated(names(tab)) &&
    column %in% names(tab), paste(label, "requires a distinct declared key column."))
  value <- tab[[column]]
  .idmap_require(is.character(value) && !is.object(value) &&
    all(is.na(value) | validUTF8(value)), paste(label, "identifiers must be UTF-8 character values."))
  value
}

.idmap_missing <- function(value) is.na(value) | !nzchar(value)

.identifier_map <- function(records, mapping, params) {
  .idmap_require(nzchar(trimws(params$source_namespace)) &&
    nzchar(trimws(params$target_namespace)), "namespaces must be nonblank.")
  input <- .idmap_column(records, params$record_key, "records")
  from <- .idmap_column(mapping, params$source_key, "mapping source")
  to <- .idmap_column(mapping, params$target_key, "mapping target")
  .idmap_require(params$source_key != params$target_key, "mapping source and target keys must differ.")
  budget <- params$memory_bytes
  if (!is.null(budget)) {
    estimate <- as.numeric(object.size(records)) + as.numeric(object.size(mapping)) +
      (length(input) + length(from)) * 256
    .idmap_require(is.finite(estimate) && estimate <= budget,
      "materialization estimate exceeds memory_bytes.")
  }
  missing_from <- .idmap_missing(from)
  missing_to <- .idmap_missing(to)
  valid <- !missing_from & !missing_to
  valid_rows <- which(valid)
  pairs <- data.frame(source_id=from[valid], target_id=to[valid], mapping_row=valid_rows)
  pair_count <- integer(length(from))
  source_targets <- integer(length(from))
  target_sources <- integer(length(from))
  distinct <- pairs[FALSE, c("source_id", "target_id"), drop=FALSE]
  if (nrow(pairs)) {
    ordered <- order(pairs$source_id, pairs$target_id, method="radix")
    a <- pairs$source_id[ordered]
    b <- pairs$target_id[ordered]
    starts <- c(TRUE, a[-1L] != a[-length(a)] | b[-1L] != b[-length(b)])
    groups <- integer(length(ordered))
    groups[ordered] <- cumsum(starts)
    pair_count[valid_rows] <- tabulate(groups)[groups]
    distinct <- pairs[!duplicated(groups), c("source_id", "target_id"), drop=FALSE]
    source_ids <- unique(distinct$source_id)
    target_ids <- unique(distinct$target_id)
    source_counts <- tabulate(match(distinct$source_id, source_ids))
    target_counts <- tabulate(match(distinct$target_id, target_ids))
    source_targets[valid_rows] <- source_counts[match(from[valid], source_ids)]
    target_sources[valid_rows] <- target_counts[match(to[valid], target_ids)]
  }
  source_ids <- unique(pairs$source_id)
  counts <- tabulate(match(pairs$source_id, source_ids), nbins=length(source_ids))
  match_count <- counts[match(input, source_ids)]
  match_count[is.na(match_count) | .idmap_missing(input)] <- 0L
  output_rows <- sum(pmax(1, as.double(match_count)))
  .idmap_require(output_rows <= params$max_output_rows, "expanded mapping exceeds max_output_rows.")
  if (!is.null(budget)) {
    .idmap_require(estimate + output_rows * 512 <= budget,
      "expanded mapping estimate exceeds memory_bytes.")
  }
  left <- data.frame(source_id=input, record_row=seq_along(input))
  # Invalid mapping keys never participate in the join, including missing keys.
  joined <- merge(left, pairs, by="source_id", all.x=TRUE, sort=FALSE)
  joined <- joined[order(joined$record_row, joined$mapping_row, na.last=TRUE), , drop=FALSE]
  rownames(joined) <- NULL
  j <- joined$mapping_row
  joined$source_target_count <- source_targets[j]
  joined$target_source_count <- target_sources[j]
  joined$duplicate_pair_count <- pair_count[j]
  for (column in c("source_target_count", "target_source_count", "duplicate_pair_count"))
    joined[[column]][is.na(joined[[column]])] <- 0L
  joined$status <- as.character(ifelse(.idmap_missing(joined$source_id), "missing_source",
    ifelse(is.na(j), "unmatched", ifelse(joined$source_target_count > 1L, "ambiguous", "matched"))))
  joined$source_namespace <- rep(params$source_namespace, nrow(joined))
  joined$target_namespace <- rep(params$target_namespace, nrow(joined))
  audit <- data.frame(mapping_row=seq_along(from), source_id=from, target_id=to,
    status=as.character(ifelse(missing_from & missing_to, "missing_both",
      ifelse(missing_from, "missing_source", ifelse(missing_to, "missing_target", "valid")))),
    source_target_count=source_targets, target_source_count=target_sources,
    duplicate_pair_count=pair_count,
    source_namespace=rep(params$source_namespace, length(from)),
    target_namespace=rep(params$target_namespace, length(from)), stringsAsFactors=FALSE)
  summary <- data.frame(input_rows=length(input), mapping_rows=length(from),
    valid_mapping_rows=sum(valid), invalid_mapping_rows=sum(!valid),
    output_rows=nrow(joined), matched_input_rows=sum(match_count > 0L),
    unmatched_input_rows=sum(match_count == 0L & !.idmap_missing(input)),
    missing_input_rows=sum(.idmap_missing(input)),
    ambiguous_input_rows=length(unique(joined$record_row[joined$status == "ambiguous"])),
    duplicate_mapping_rows=nrow(pairs) - nrow(distinct),
    stringsAsFactors=FALSE)
  list(matches=joined, mapping_audit=audit, summary=summary)
}

.run_keyed_identifier_map <- function(readers, writers, params, context) {
  result <- .identifier_map(readers$records()$table, readers$mapping()$table, params)
  for (name in names(result)) {
    writers$write_terminal_primitive(name, scworkbench::wb_prim_obs_table(result[[name]],
      table_type=paste0("identifier_map_", name), entity_kind="generic", meta=list(
        record_key=params$record_key, source_key=params$source_key, target_key=params$target_key,
        source_namespace=params$source_namespace, target_namespace=params$target_namespace)))
  }
  invisible(NULL)
}
