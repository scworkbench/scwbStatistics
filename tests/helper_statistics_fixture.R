statistics_activate_pack <- function() {
  core_source <- Sys.getenv("SCWORKBENCH_TEST_CORE_SOURCE", unset = "")
  if (nzchar(core_source)) {
    if (!requireNamespace("devtools", quietly = TRUE)) stop("devtools is required for source tests")
    devtools::load_all(core_source, quiet = TRUE)
  } else {
    library(scworkbench)
  }
  source <- Sys.getenv("SCWBSTATISTICS_TEST_SOURCE", unset = "")
  if (!requireNamespace("scwbStatistics", quietly = TRUE))
    stop("Install the matching scwbStatistics archive into a private library first")
  if (nzchar(source)) {
    installed <- system.file("scworkbench", "operation-pack.json", package = "scwbStatistics")
    expected <- file.path(source, "inst", "scworkbench", "operation-pack.json")
    stopifnot(nzchar(installed), identical(readBin(installed, "raw", file.info(installed)$size),
      readBin(expected, "raw", file.info(expected)$size)))
  }
  # Activation authenticates the matching installed current declaration.
  wb_operation_pack_load("scwbStatistics")
  invisible(TRUE)
}

statistics_fixture <- function() {
  statistics_activate_pack()
  bundle <- wb_init_bundle(tempfile("scwbStatistics-test-"))
  cells <- paste0("cell_", sprintf("%02d", 1:12))
  features <- paste0("gene_", 1:5)
  values <- matrix(c(0:11, 11:0, rep(c(0, 1), 6), rep(c(4, 2, 0), 4),
    c(0, 0, 1, 0, 2, 1, 3, 1, 5, 2, 8, 3)), nrow = 5L, byrow = TRUE,
    dimnames = list(features, cells))
  wb_define_cells(bundle, cells)
  wb_attach_matrix(bundle, "fixture_matrix", mat = Matrix::Matrix(values, sparse = TRUE), feature_type = "gene")
  matrix_input <- "fixture_matrix"
  list(bundle = bundle, cells = cells, features = features, matrix = matrix_input,
    continuous = wb_prim_cell_vector(stats::setNames(seq_along(cells), cells), "continuous"),
    reverse = wb_prim_cell_vector(stats::setNames(rev(seq_along(cells)), cells), "continuous"),
    groups = wb_prim_cell_vector(stats::setNames(rep(c("A", "B"), each = 6L), cells), "categorical"),
    groups_b = wb_prim_cell_vector(stats::setNames(rep(c("X", "Y"), 6L), cells), "categorical"))
}

statistics_execute <- function(fixture, name, inputs, params = list()) {
  # JSON array fixtures enter the public R interface as character vectors.
  params <- lapply(params, function(x) if (is.list(x) &&
    all(vapply(x, is.character, logical(1)))) as.character(unlist(x, use.names = FALSE)) else x)
  result <- wb_operation_pack_sdk_run(fixture$bundle, paste0("scwbstatistics::", name),
    c(inputs, params, list(min_cells = 1L)))
  if (!result$ok) stop(result$error)
  on.exit(wb_session_discard(result$result$session))
  list(outputs = result$result$run$outputs, reads = result$read_observations,
    completion = "complete")
}

statistics_expect_code <- function(expr, code) {
  error <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(error, "wb_operation_pack_error"),
    identical(as.character(error$code), code))
  invisible(error)
}
