.g4_require <- function(ok, message) {
  if (!isTRUE(ok)) stop(paste0("keyed_group_contrast: ", message), call. = FALSE)
}

.g4_table <- function(value, label) {
  .g4_require(inherits(value, "wb_primitive") && identical(value$kind, "obs_table") &&
    is.data.frame(value$table), paste(label, "must be an obs_table primitive."))
  tab <- value$table
  .g4_require(nrow(tab) > 0L && length(names(tab)) > 0L &&
    !anyNA(names(tab)) && all(nzchar(names(tab))) && !anyDuplicated(names(tab)),
    paste(label, "must be nonempty with distinct, nonempty column names."))
  tab
}

.g4_columns <- function(tab, columns, label) {
  .g4_require(all(columns %in% names(tab)), paste(label, "contains absent columns."))
}

.g4_key_type <- function(value) {
  if (is.object(value) || !is.null(dim(value))) return("unsupported")
  if (is.character(value)) return("character")
  if (is.logical(value)) return("logical")
  if (is.integer(value) || is.double(value)) return("numeric")
  "unsupported"
}

.g4_validate_keys <- function(tab, columns, label) {
  for (column in columns) {
    value <- tab[[column]]; type <- .g4_key_type(value)
    .g4_require(type != "unsupported" && !anyNA(value),
      paste(label, "keys must be plain character, numeric or logical without missing values."))
    if (type == "numeric") .g4_require(all(is.finite(value)), paste(label, "keys must be finite."))
    if (type == "character") .g4_require(all(nzchar(value)), paste(label, "keys must be nonempty."))
  }
}

.g4_match_rows <- function(summary, pairs, summary_keys, pair_keys) {
  # Compare each key column directly. No pasted composite keys, cartesian join,
  # row-position pairing, type coercion or first-match duplicate resolution.
  vapply(seq_len(nrow(pairs)), function(i) {
    found <- rep(TRUE, nrow(summary))
    for (j in seq_along(summary_keys)) {
      found <- found & summary[[summary_keys[[j]]]] == pairs[[pair_keys[[j]]]][[i]]
    }
    rows <- which(found)
    .g4_require(length(rows) == 1L, paste("pair row", i, "has no unique summary match."))
    rows[[1L]]
  }, integer(1))
}

.run_keyed_group_contrast <- function(readers, writers, params, context) {
  summary <- .g4_table(readers$summaries(), "summaries")
  pairs <- .g4_table(readers$pairs(), "pairs")
  keys <- .chars(params$summary_keys)
  targets <- .chars(params$target_keys)
  references <- .chars(params$reference_keys)
  values <- .chars(params$value_columns)
  units <- .chars(.param(params, "unit_columns", character()))
  sizes <- .chars(.param(params, "size_columns", character()))
  .g4_require(length(keys) > 0L && length(keys) == length(targets) && length(keys) == length(references),
    "summary_keys, target_keys and reference_keys must have the same positive length.")
  .g4_require(length(values) > 0L && !anyDuplicated(keys) && !anyDuplicated(targets) &&
    !anyDuplicated(references) && !anyDuplicated(values) && !anyDuplicated(sizes),
    "key, value and size column lists must be distinct within each role.")
  .g4_require(length(units) == 0L || length(units) == length(values),
    "unit_columns must be empty or correspond one-for-one to value_columns.")
  .g4_require(!length(intersect(keys, c(values, units, sizes))) &&
    !length(intersect(values, c(units, sizes))) && !length(intersect(sizes, units)),
    "summary key, value, unit and size roles must not overlap.")
  .g4_columns(summary, c(keys, values, units, sizes), "summary column declaration")
  .g4_columns(pairs, c(targets, references), "pair key declaration")
  .g4_validate_keys(summary, keys, "summary")
  .g4_validate_keys(pairs, unique(c(targets, references)), "pair")
  for (j in seq_along(keys)) {
    type <- .g4_key_type(summary[[keys[[j]]]])
    .g4_require(identical(type, .g4_key_type(pairs[[targets[[j]]]])) &&
      identical(type, .g4_key_type(pairs[[references[[j]]]])), "corresponding key types must agree.")
  }
  .g4_require(!anyDuplicated(summary[keys]), "duplicate summary composite keys are rejected.")
  .g4_require(!anyDuplicated(pairs[unique(c(targets, references))]),
    "duplicate directed target/reference pairs are rejected.")
  .g4_require(all(vapply(pairs, function(x) !is.object(x) && is.null(dim(x)) &&
    (is.character(x) || is.logical(x) || is.integer(x) || is.double(x)), logical(1))),
    "pair metadata columns must be plain character, logical or numeric vectors.")
  for (column in c(values, sizes)) {
    x <- summary[[column]]
    .g4_require(.g4_key_type(x) == "numeric" && all(is.finite(x)),
      paste("numeric column", column, "must contain finite values, without missing values."))
    if (column %in% sizes) .g4_require(all(x >= 0), "group sizes must be nonnegative.")
  }
  for (column in unique(units)) .g4_require(is.character(summary[[column]]) &&
    !is.object(summary[[column]]) && !anyNA(summary[[column]]) && all(nzchar(summary[[column]])),
    "unit columns must contain nonempty, nonmissing character labels.")
  ti <- .g4_match_rows(summary, pairs, keys, targets)
  ri <- .g4_match_rows(summary, pairs, keys, references)
  if (length(units)) for (column in unique(units)) .g4_require(
    all(summary[[column]][ti] == summary[[column]][ri]), "paired value units must agree exactly.")

  pair_index <- rep(seq_len(nrow(pairs)), each = length(values))
  value_index <- rep(seq_along(values), times = nrow(pairs))
  out <- data.frame(pair_row = pair_index, stringsAsFactors = FALSE)
  for (column in names(pairs)) out[[paste0("pair__", column)]] <- pairs[[column]][pair_index]
  for (column in keys) {
    out[[paste0("target_key__", column)]] <- summary[[column]][ti[pair_index]]
    out[[paste0("reference_key__", column)]] <- summary[[column]][ri[pair_index]]
  }
  out$value_column <- values[value_index]
  out$target_value <- as.numeric(unlist(lapply(seq_len(nrow(pairs)), function(i)
    vapply(values, function(column) summary[[column]][ti[[i]]], numeric(1))), use.names = FALSE))
  out$reference_value <- as.numeric(unlist(lapply(seq_len(nrow(pairs)), function(i)
    vapply(values, function(column) summary[[column]][ri[[i]]], numeric(1))), use.names = FALSE))
  out$difference <- out$target_value - out$reference_value
  .g4_require(all(is.finite(out$difference)), "target-minus-reference overflowed to a nonfinite difference.")
  out$unit <- if (length(units)) vapply(seq_along(pair_index), function(i)
    summary[[units[[value_index[[i]]]]]][ti[[pair_index[[i]]]]], character(1)) else rep(NA_character_, nrow(out))
  for (column in sizes) {
    out[[paste0("target_size__", column)]] <- summary[[column]][ti[pair_index]]
    out[[paste0("reference_size__", column)]] <- summary[[column]][ri[pair_index]]
  }
  meta <- list(direction = "target_minus_reference", summary_keys = keys,
    target_keys = targets, reference_keys = references, value_columns = values,
    unit_columns = units, size_columns = sizes, duplicate_policy = "reject",
    missing_match_policy = "reject", nonfinite_policy = "reject",
    unit_policy = if (length(units)) "exact_paired_labels" else "not_declared",
    row_order = "pair_input_then_value_columns", n_pairs = nrow(pairs))
  writers$write_terminal_primitive("contrasts", scworkbench::wb_prim_obs_table(out,
    table_type = "keyed_group_contrast", entity_kind = "directed_group_pair_value", meta = meta))
  invisible(NULL)
}
