.g5_require <- function(ok, message) {
  if (!isTRUE(ok)) stop(paste0("keyed_numeric_compare: ", message), call. = FALSE)
}

.g5_table <- function(value, label) {
  .g5_require(inherits(value, "wb_primitive") && identical(value$kind, "obs_table") &&
    is.data.frame(value$table), paste(label, "must be an obs_table primitive."))
  tab <- value$table
  .g5_require(nrow(tab) > 0L && length(names(tab)) > 0L && !anyNA(names(tab)) &&
    all(nzchar(names(tab))) && !anyDuplicated(names(tab)),
    paste(label, "must be nonempty with distinct, nonempty column names."))
  tab
}

.g5_validate <- function(tab, keys, values, units, sizes, label) {
  .g5_require(length(keys) > 0L && length(values) > 0L && !anyDuplicated(keys) &&
    !anyDuplicated(values) && !anyDuplicated(sizes), "key/value/size lists must be distinct within each role.")
  .g5_require(all(c(keys, values, units, sizes) %in% names(tab)), paste(label, "contains absent declared columns."))
  .g5_require(!length(intersect(keys, c(values, units, sizes))) &&
    !length(intersect(values, c(units, sizes))) && !length(intersect(sizes, units)),
    "key, value, unit and size roles must not overlap.")
  for (column in keys) {
    x <- tab[[column]]; type <- .g4_key_type(x)
    .g5_require(type != "unsupported" && !anyNA(x), "keys must be plain character, numeric or logical without missing values.")
    if (type == "character") .g5_require(all(nzchar(x)), "character keys must be nonempty.")
    if (type == "numeric") .g5_require(all(is.finite(x)), "numeric keys must be finite.")
  }
  .g5_require(!anyDuplicated(tab[keys]), paste(label, "has duplicate composite keys."))
  for (column in c(values, sizes)) {
    x <- tab[[column]]
    .g5_require(.g4_key_type(x) == "numeric" && all(is.finite(x)),
      paste(label, "numeric columns must be finite without missing values."))
    if (column %in% sizes) .g5_require(all(x >= 0), "declared sizes must be nonnegative.")
  }
  for (column in unique(units)) .g5_require(.g4_key_type(tab[[column]]) == "character" &&
    !anyNA(tab[[column]]) && all(nzchar(tab[[column]])), "unit labels must be nonempty, nonmissing characters.")
}

.g5_order <- function(tab, keys) {
  do.call(order, c(unname(as.list(tab[keys])), list(method = "radix")))
}

.g5_align <- function(a, b, a_keys, b_keys) {
  .g5_require(length(a_keys) == length(b_keys), "a_keys and b_keys must correspond one-for-one.")
  .g5_require(nrow(a) == nrow(b), "unmatched rows are rejected; key sets must be equal.")
  for (j in seq_along(a_keys)) .g5_require(identical(.g4_key_type(a[[a_keys[[j]]]]),
    .g4_key_type(b[[b_keys[[j]]]])), "corresponding key types must agree.")
  ao <- .g5_order(a, a_keys); bo <- .g5_order(b, b_keys)
  for (j in seq_along(a_keys)) .g5_require(all(a[[a_keys[[j]]]][ao] == b[[b_keys[[j]]]][bo]),
    "unmatched rows are rejected; key sets must be equal.")
  matched <- integer(nrow(a)); matched[ao] <- bo
  matched
}

.g5_groups <- function(a, keys) {
  if (!length(keys)) return(list(seq_len(nrow(a))))
  ordered <- .g5_order(a, keys); boundary <- rep(FALSE, nrow(a)); boundary[[1L]] <- TRUE
  if (nrow(a) > 1L) for (column in keys) {
    x <- a[[column]][ordered]
    boundary[-1L] <- boundary[-1L] | x[-1L] != x[-length(x)]
  }
  codes <- integer(nrow(a)); codes[ordered] <- cumsum(boundary)
  split(seq_len(nrow(a)), factor(codes, levels = unique(codes)))
}

.g5_pearson <- function(x, y) {
  if (length(x) < 2L) return(list(value = NA_real_, status = "fewer_than_two_pairs"))
  if (length(unique(x)) == 1L || length(unique(y)) == 1L)
    return(list(value = NA_real_, status = "constant_values"))
  value <- suppressWarnings(as.numeric(stats::cor(x, y, method = "pearson")))
  .g5_require(is.finite(value), "Pearson arithmetic produced a nonfinite result.")
  list(value = value, status = "ok")
}

.g5_cosine <- function(x, y) {
  # Scale before the ordinary dot/norm formula to avoid overflowing norms.
  sx <- max(abs(x)); sy <- max(abs(y))
  if (sx == 0 || sy == 0) return(list(value = NA_real_, status = "zero_norm"))
  x <- x / sx; y <- y / sy
  value <- sum(x * y) / sqrt(sum(x * x) * sum(y * y))
  .g5_require(is.finite(value), "cosine arithmetic produced a nonfinite result.")
  list(value = max(-1, min(1, value)), status = "ok")
}

.run_keyed_numeric_compare <- function(readers, writers, params, context) {
  a <- .g5_table(readers$a(), "a"); b <- .g5_table(readers$b(), "b")
  ak <- .chars(params$a_keys); bk <- .chars(params$b_keys)
  av <- .chars(params$a_values); bv <- .chars(params$b_values)
  au <- .chars(.param(params, "a_units", character())); bu <- .chars(.param(params, "b_units", character()))
  az <- .chars(.param(params, "a_sizes", character())); bz <- .chars(.param(params, "b_sizes", character()))
  grouping <- .chars(.param(params, "group_keys", character()))
  space <- as.character(params$compare_space)[[1L]]
  .g5_require(space %in% c("raw", "rank"), "compare_space must be explicitly raw or rank.")
  .g5_require(length(av) == length(bv), "a_values and b_values must correspond one-for-one.")
  .g5_require((!length(au) && !length(bu)) || (length(au) == length(av) && length(bu) == length(bv)),
    "a_units and b_units must both be omitted or correspond to every value pair.")
  .g5_require(all(grouping %in% ak) && !anyDuplicated(grouping), "group_keys must be a distinct subset of a_keys.")
  .g5_validate(a, ak, av, au, az, "a"); .g5_validate(b, bk, bv, bu, bz, "b")
  matched <- .g5_align(a, b, ak, bk); groups <- .g5_groups(a, grouping)
  nvalues <- length(av); rows <- rep(seq_len(nrow(a)), each = nvalues)
  which_value <- rep(seq_along(av), times = nrow(a))
  out <- data.frame(pair_row = rows, stringsAsFactors = FALSE)
  for (column in ak) out[[paste0("a_key__", column)]] <- a[[column]][rows]
  for (column in bk) out[[paste0("b_key__", column)]] <- b[[column]][matched[rows]]
  for (column in az) out[[paste0("a_size__", column)]] <- a[[column]][rows]
  for (column in bz) out[[paste0("b_size__", column)]] <- b[[column]][matched[rows]]
  out$a_value_column <- av[which_value]; out$b_value_column <- bv[which_value]
  out$a <- out$b <- out$a_cmp <- out$b_cmp <- numeric(length(rows))
  out$unit <- rep(NA_character_, length(rows))
  summaries <- list()
  for (indices in groups) for (j in seq_along(av)) {
    positions <- (indices - 1L) * nvalues + j
    x <- as.numeric(a[[av[[j]]]][indices]); y <- as.numeric(b[[bv[[j]]]][matched[indices]])
    unit <- NA_character_
    if (length(au)) {
      ux <- a[[au[[j]]]][indices]; uy <- b[[bu[[j]]]][matched[indices]]
      .g5_require(all(ux == uy) && length(unique(ux)) == 1L,
        "paired units must agree and be constant within each group/value summary.")
      unit <- ux[[1L]]
    }
    xc <- if (space == "rank") rank(x, ties.method = "average") else x
    yc <- if (space == "rank") rank(y, ties.method = "average") else y
    delta <- xc - yc; squared <- delta ^ 2
    .g5_require(all(is.finite(delta)) && all(is.finite(squared)), "difference or squared error overflowed.")
    pearson <- .g5_pearson(xc, yc); cosine <- .g5_cosine(xc, yc)
    row <- list()
    for (column in grouping) row[[paste0("group__", column)]] <- a[[column]][indices[[1L]]]
    row <- c(row, list(a_value_column = av[[j]], b_value_column = bv[[j]], compare_space = space,
      n_pairs = length(indices), unit = unit, compare_unit = if (space == "rank") "rank" else unit,
      mean_delta = mean(delta), mean_abs_delta = mean(abs(delta)), mse = mean(squared),
      rmse = sqrt(mean(squared)), pearson = pearson$value, pearson_status = pearson$status,
      cosine = cosine$value, cosine_status = cosine$status,
      raw_sign_agreement = mean(sign(x) == sign(y))))
    summaries[[length(summaries) + 1L]] <- as.data.frame(row, check.names = FALSE, stringsAsFactors = FALSE)
    out$a[positions] <- x; out$b[positions] <- y
    out$a_cmp[positions] <- xc; out$b_cmp[positions] <- yc; out$unit[positions] <- unit
  }
  out$compare_unit <- if (space == "rank") rep("rank", nrow(out)) else out$unit
  out$delta <- out$a_cmp - out$b_cmp; out$abs_delta <- abs(out$delta); out$squared_error <- out$delta ^ 2
  meta <- list(compare_space = space, ties_method = "average", direction = "a_minus_b",
    a_keys = ak, b_keys = bk, a_values = av, b_values = bv, group_keys = grouping,
    a_units = au, b_units = bu, a_sizes = az, b_sizes = bz,
    duplicate_policy = "reject", unmatched_policy = "reject", nonfinite_policy = "reject",
    unit_policy = if (length(au)) "exact_paired_and_summary_labels" else "not_declared",
    pearson_policy = "NA_if_fewer_than_two_or_constant", cosine_policy = "NA_if_zero_norm",
    comparison_order = "a_input_then_value_pairs", summary_order = "group_first_appearance_then_value_pairs")
  writers$write_terminal_primitive("summary", scworkbench::wb_prim_obs_table(do.call(rbind, summaries),
    table_type = "keyed_numeric_compare_summary", entity_kind = "keyed_value_pair_group", meta = meta))
  writers$write_terminal_primitive("comparison", scworkbench::wb_prim_obs_table(out,
    table_type = "keyed_numeric_compare", entity_kind = "keyed_value_pair", meta = meta))
  invisible(NULL)
}
