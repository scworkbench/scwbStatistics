.g4_fixture <- function() {
  list(summaries = data.frame(
    plate = c("p2", "p1", "p1", "p1", "p2", "x\ry", "x"),
    group = c("R", "B", "R", "A", "A", "z", "y\rz"),
    mean = c(10, 0, 2, 5, 10, 7, 19), score = c(-1, 3, 0, 4, -1, 2, 5),
    expression_unit = rep("counts_scaled", 7), score_unit = rep("dimensionless", 7),
    n = c(4L, 7L, 6L, 3L, 8L, 2L, 9L), stringsAsFactors = FALSE),
    pairs = data.frame(plate = c("p1", "p2", "p1", "x\ry", "x"),
      target = c("A", "A", "B", "z", "y\rz"), reference = c("R", "R", "R", "z", "y\rz"),
      label = c("one", "two", "shared", "collision1", "collision2"), stringsAsFactors = FALSE),
    params = list(summary_keys = c("plate", "group"), target_keys = c("plate", "target"),
      reference_keys = c("plate", "reference"), value_columns = c("mean", "score"),
      unit_columns = c("expression_unit", "score_unit"), size_columns = "n"))
}

.g4_inputs <- function(fixture) c(list(
  summaries = wb_prim_obs_table(fixture$summaries, table_type = "group_summary", entity_kind = "group"),
  pairs = wb_prim_obs_table(fixture$pairs, table_type = "directed_pair_map", entity_kind = "group_pair")),
  fixture$params)

.g4_public <- function(bundle, fixture) {
  wb_operation_pack_sdk_run(bundle, "scwbstatistics::keyed_group_contrast", .g4_inputs(fixture))
}

test_keyed_contrast_hand_oracle_and_reordering <- function() {
  statistics_activate_pack(); b <- wb_init_bundle(tempfile("keyed-groups-")); on.exit(wb_close_bundle(b))
  stopifnot(length(wb_cells(b)) == 0L)
  f <- .g4_fixture(); r <- .g4_public(b, f); stopifnot(r$ok)
  out <- r$result$run$outputs$contrasts; t <- out$table
  stopifnot(identical(t$difference, c(3, 4, 0, 0, -2, 3, 0, 0, 0, 0)),
    identical(t$target_value, c(5, 4, 10, -1, 0, 3, 7, 2, 19, 5)),
    identical(t$reference_value, c(2, 0, 10, -1, 2, 0, 7, 2, 19, 5)),
    identical(t$target_size__n, rep(c(3L, 8L, 7L, 2L, 9L), each = 2)),
    identical(t$reference_size__n, rep(c(6L, 4L, 6L, 2L, 9L), each = 2)),
    identical(t$unit, rep(c("counts_scaled", "dimensionless"), 5)),
    identical(t$pair__label, rep(f$pairs$label, each = 2)),
    identical(t$target_key__plate, rep(f$pairs$plate, each = 2)),
    identical(t$reference_key__group, rep(f$pairs$reference, each = 2)),
    identical(out$meta$direction, "target_minus_reference"))
  wb_session_discard(r$result$session)
  f$summaries <- f$summaries[rev(seq_len(nrow(f$summaries))), , drop = FALSE]
  r <- .g4_public(b, f); stopifnot(r$ok, identical(out, r$result$run$outputs$contrasts))
  wb_session_discard(r$result$session)
  f$pairs <- f$pairs[5:1, , drop = FALSE]
  r <- .g4_public(b, f); stopifnot(r$ok)
  reordered <- r$result$run$outputs$contrasts$table
  idx <- match(paste(t$pair__label, t$value_column), paste(reordered$pair__label, reordered$value_column))
  for (column in setdiff(names(t), "pair_row")) stopifnot(identical(t[[column]], reordered[[column]][idx]))
  wb_session_discard(r$result$session)
  f$params$unit_columns <- rep("expression_unit", 2)
  r <- .g4_public(b, f); stopifnot(r$ok,
    all(r$result$run$outputs$contrasts$table$unit == "counts_scaled"))
  wb_session_discard(r$result$session)
  TRUE
}

test_keyed_contrast_numeric_keys_and_optional_metadata <- function() {
  statistics_activate_pack(); b <- wb_init_bundle(tempfile("keyed-numeric-")); on.exit(wb_close_bundle(b))
  f <- list(summaries = data.frame(id = c(2L, 1L), value = c(0, -3)),
    pairs = data.frame(to = 2, from = 1), params = list(summary_keys = "id",
      target_keys = "to", reference_keys = "from", value_columns = "value"))
  r <- .g4_public(b, f); stopifnot(r$ok)
  o <- r$result$run$outputs$contrasts
  stopifnot(identical(o$table$difference, 3), identical(o$table$target_key__id, 2L),
    is.na(o$table$unit), o$meta$unit_policy == "not_declared")
  wb_session_discard(r$result$session)
  f$summaries$id <- c(TRUE, FALSE); f$pairs$to <- TRUE; f$pairs$from <- FALSE
  r <- .g4_public(b, f); stopifnot(r$ok, identical(r$result$run$outputs$contrasts$table$difference, 3))
  wb_session_discard(r$result$session)
  TRUE
}

test_keyed_contrast_rejections_leave_bundle_unchanged <- function() {
  statistics_activate_pack(); b <- wb_init_bundle(tempfile("keyed-negative-")); on.exit(wb_close_bundle(b))
  base <- .g4_fixture(); cases <- list()
  add <- function(name, mutate) { f <- base; cases[[name]] <<- mutate(f) }
  add("duplicate_summary", function(f) { f$summaries <- rbind(f$summaries, f$summaries[1, ]); f })
  add("duplicate_pair", function(f) { f$pairs <- rbind(f$pairs, f$pairs[1, ]); f$pairs$label[6] <- "different"; f })
  add("missing_target", function(f) { f$pairs$target[1] <- "absent"; f })
  add("missing_reference", function(f) { f$pairs$reference[1] <- "absent"; f })
  add("missing_key", function(f) { f$summaries$group[1] <- NA_character_; f })
  add("empty_key", function(f) { f$pairs$target[1] <- ""; f })
  add("key_type", function(f) { f$pairs$target <- seq_len(nrow(f$pairs)); f })
  add("nonfinite_value", function(f) { f$summaries$mean[1] <- Inf; f })
  add("missing_value", function(f) { f$summaries$mean[1] <- NA_real_; f })
  add("nan_value", function(f) { f$summaries$mean[1] <- NaN; f })
  add("character_value", function(f) { f$summaries$mean <- as.character(f$summaries$mean); f })
  add("negative_size", function(f) { f$summaries$n[1] <- -1L; f })
  add("nonfinite_size", function(f) { f$summaries$n <- as.numeric(f$summaries$n); f$summaries$n[1] <- Inf; f })
  add("unit_mismatch", function(f) { f$summaries$score_unit[4] <- "other"; f })
  add("missing_unit", function(f) { f$summaries$score_unit[1] <- NA_character_; f })
  add("unit_count", function(f) { f$params$unit_columns <- "score_unit"; f })
  add("key_count", function(f) { f$params$target_keys <- "target"; f })
  add("overlapping_roles", function(f) { f$params$size_columns <- "mean"; f })
  add("absent_column", function(f) { f$params$value_columns <- c("absent", "score"); f })
  add("empty_summary", function(f) { f$summaries <- f$summaries[FALSE, ]; f })
  add("empty_pairs", function(f) { f$pairs <- f$pairs[FALSE, ]; f })
  add("overflow", function(f) { f$summaries$mean[4] <- .Machine$double.xmax; f$summaries$mean[3] <- -.Machine$double.xmax; f })
  for (name in names(cases)) {
    r <- .g4_public(b, cases[[name]])
    if (r$ok || !r$unchanged) stop("negative did not reject atomically: ", name)
    cat("PASS_G4_NEGATIVE ", name, ": ", conditionMessage(r$error), "\n", sep = "")
  }
  # Retry the same operation after all rejected calls.
  r <- .g4_public(b, base); stopifnot(r$ok); wb_session_discard(r$result$session)
  TRUE
}
