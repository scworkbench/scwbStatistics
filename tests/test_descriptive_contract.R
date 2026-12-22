test_cell_totals <- function() {
  statistics_activate_pack()
  b <- wb_init_bundle(tempfile())
  on.exit(wb_close_bundle(b))
  cells <- paste0("c",1:4)
  wb_define_cells(b,cells)
  x <- rbind(one=c(0,2,1,0),two=c(0,5,0,9))
  colnames(x) <- cells
  for (type in c("peak","gene"))
    wb_attach_matrix(b,type,Matrix::Matrix(x,sparse=TRUE),feature_type=type)
  wb_cell_set_set(b,"selected",cells[c(1,4)])
  r <- wb_session_run_op(wb_session_new(),b,"scwbstatistics::matrix_cell_totals",
    inputs=list(matrix="peak",chunk_size=1L,min_cells=1L))
  out <- r$run$outputs$totals
  stopifnot(all(out$key=="total"), identical(out$cell_id,cells),
    identical(as.numeric(out$value),c(0,7,1,9)))
  if (requireNamespace("scwbGenePrograms",quietly=TRUE)) {
    wb_operation_pack_load("scwbGenePrograms")
    groups <- wb_prim_cell_vector(setNames(c("A","A","B","B"),cells),"categorical")
    qc <- wb_session_run_op(r$session,b,"scwbgeneprograms::cell_vector_family_qc",
      inputs=list(signal=wb_ref_run(r$run$run_id,"totals"),grouping=groups,min_cells=1L))
    r$session <- qc$session
    grouped <- qc$run$outputs$group_summary$table
    stopifnot(identical(grouped$group_id,c("A","B")),
      identical(grouped$score_mean,c(3.5,5)), all(grouped$key=="total"))
  }
  wb_session_discard(r$session)
  for (width in c(3L,8192L)) {
    block <- statistics_execute(list(bundle=b),"matrix_cell_totals",
      list(matrix="peak",chunk_size=width))$outputs$totals
    stopifnot(identical(block$cell_id,cells), identical(block$value,out$value))
  }
  sub <- statistics_execute(list(bundle=b),"matrix_cell_totals",
    list(matrix="gene",features="two",cell_set="set:selected"))$outputs$totals
  stopifnot(identical(sub$cell_id,cells[c(1,4)]), identical(as.numeric(sub$value),c(0,9)))
  TRUE
}

test_groups_vector <- function() {
  f <- statistics_fixture()
  on.exit(wb_close_bundle(f$bundle))
  out <- statistics_execute(f,"matrix_group_reduce",
    list(matrix=f$matrix,groups=f$groups,features="gene_1"))$outputs$summaries$table
  stopifnot(identical(out$n_positive,c(5L,6L)), identical(out$positive_fraction,c(5/6,1)),
    identical(out$score_mean,c(2.5,8.5)),all(out$n_valid==6L))
  TRUE
}

test_label_counts <- function() {
  f <- statistics_fixture()
  on.exit(wb_close_bundle(f$bundle))
  labels <- wb_prim_cell_vector(setNames(c(rep("X",8),rep("Y",3),NA),f$cells),"categorical")
  inputs <- list(a=f$groups,b=labels,method="counts")
  stopifnot(!wb_operation_pack_sdk_run(f$bundle,"scwbstatistics::cell_vector_association",
    c(inputs,list(min_cells=1L)))$ok)
  out <- statistics_execute(f,"cell_vector_association",inputs,list(missing_label_policy="drop"))$outputs
  x <- out$detail$table
  stopifnot(identical(x$observed,c(6L,2L,0L,3L)), out$summary$table$n_dropped==1,
    identical(x$a_total,c(6L,5L,6L,5L)), identical(x$b_total,c(8L,8L,3L,3L)),
    identical(x$fraction_within_a,c(1,2/5,0,3/5)), identical(x$fraction_within_b,c(.75,.25,0,1)))
  TRUE
}

test_retained_rank <- function() {
  f <- statistics_fixture()
  on.exit(wb_close_bundle(f$bundle))
  score <- function(v) wb_prim_cell_vector(setNames(c(v,rep(NA_real_,12-length(v))),f$cells),"continuous")
  out <- statistics_execute(f,"cell_vector_compare",list(
    a=score(c(0,.25,.5,.75,1,NA)), b=score(c(0,NA,1/3,NA,1,2/3)),
    compare_space="relative_rank"))$outputs
  x <- out$comparison$table
  y <- out$summary$table
  stopifnot(nrow(x)==12, y$n_shared_cells==3, y$n_exited==2,y$n_entered==1,y$n_union==6,
    x$missing_a[6], x$missing_b[2], x$delta[3]==.5-1/3,
    all(is.na(x$delta[x$status!="shared"])), isTRUE(all.equal(y$mean_abs_delta,1/18)))
  TRUE
}

test_descriptive_small_populations <- function() {
  out <- list()
  writers <- list(write_terminal_primitive=function(k,v) out[[k]] <<- v)
  scwbStatistics:::.write_label_counts(writers,c("A","A"),c("x","y"),"error")
  stopifnot(all(out$detail$table$fraction_within_b==1),
    all(out$detail$table$fraction_within_a==.5))
  cv <- function(x) wb_prim_cell_vector(setNames(x,c("a","b","c")),"continuous")
  compare <- function(a,b) scwbStatistics:::.run_cell_vector_compare(
    list(a=function()cv(a),b=function()cv(b)), writers,
    list(compare_space="relative_rank"),list())
  compare(c(1,NA,NA),c(NA,0,NA))
  stopifnot(out$summary$table$n_shared_cells==0,
    is.na(out$summary$table$mean_delta),is.na(out$summary$table$max_abs_delta),
    identical(out$comparison$table$status,c("exited","entered","neither")))
  compare(c(1,NA,0),c(.5,0,NA))
  stopifnot(out$summary$table$n_shared_cells==1, out$summary$table$mean_delta==.5,
    is.na(out$summary$table$pearson),
    inherits(try(compare(c(2,1,0),c(0,.5,1)),silent=TRUE),"try-error"))
  TRUE
}

test_cell_totals_replay <- function() {
  statistics_activate_pack()
  root <- tempfile()
  b <- wb_init_bundle(root)
  on.exit(wb_close_bundle(b))
  cells <- paste0("c",1:4)
  wb_define_cells(b,cells)
  x <- rbind(one=c(0,2,1,0),two=c(0,5,0,9),three=c(1,0,1,0))
  colnames(x) <- cells
  wb_attach_matrix(b,"peak",Matrix::Matrix(x,sparse=TRUE),feature_type="peak")
  for (ids in list(NULL, c("three","two"))) {
    args <- list(matrix="peak", chunk_size=3L, min_cells=1L)
    if (!is.null(ids)) args$features <- ids
    r <- wb_session_run_op(wb_session_new(),b,"scwbstatistics::matrix_cell_totals",inputs=args)
    expected <- colSums(if (is.null(ids)) x else x[ids,,drop=FALSE])
    stopifnot(identical(as.numeric(r$run$outputs$totals$value),unname(expected)))
    saved <- wb_session_promote_current(b,r$session,outputs="totals")
    wb_session_discard(r$session)
    sid <- saved$provenance_snapshot_id
    wb_close_bundle(b)
    b <- wb_open_bundle(root)
    spec <- wb_prov_run_replay_inputs(b,r$run$run_id,sid)
    stopifnot(identical(unlist(spec$inputs$features,use.names=FALSE),ids))
    replay <- wb_prov_validate_replay(b,sid,profile="strict",strict=TRUE)
    stopifnot(isTRUE(replay$summary$valid),all(replay$per_output$output_match))
    wb_session_discard(replay$replay_session)
  }
  TRUE
}
