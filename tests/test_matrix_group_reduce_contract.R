.mgr_fixture <- function(values = rbind(x=c(0,2,4,6),y=c(2,0,0,8)),labels=c('B','A','B','A')) {
  statistics_activate_pack();b<-wb_init_bundle(tempfile('matrix-group-'))
  cells<-paste0('c',seq_len(ncol(values)));colnames(values)<-cells
  wb_define_cells(b,cells,metadata=data.frame(cell_id=rev(cells),group=rev(labels)));wb_attach_matrix(b,'values',Matrix::Matrix(values,sparse=TRUE),feature_type='gene')
  list(bundle=b,matrix='values',cells=cells)
}
test_matrix_group_reduce_axes_zeros_chunk_contract <- function(){
  f<-.mgr_fixture();on.exit(wb_close_bundle(f$bundle))
  run<-function(chunk,extra=list())statistics_execute(f,'matrix_group_reduce',
    c(list(matrix='values',group_field='group'),extra),list(chunk_size=chunk))
  a<-run(1L);b<-run(2L);tab<-a$outputs$summaries$table
  stopifnot(identical(tab,b$outputs$summaries$table),identical(tab$feature_id,c('x','x','y','y')),
    identical(tab$group_id,c('B','A','B','A')),identical(tab$score_mean,c(2,4,1,4)),
    all(tab$n_cells_group==2L),all(tab$n_valid==2L),all(tab$n_dropped==0L),
    a$reads[[1L]]$call_count==2L,b$reads[[1L]]$call_count==1L)
  wb_cell_set_set(f$bundle,'selected',c('c4','c2'))
  wb_cell_set_set(f$bundle,'single','c3')
  subset<-run(1L,list(cell_set='set:selected',features='y'))$outputs$summaries$table
  stopifnot(nrow(subset)==1L,subset$group_id=='A',subset$score_mean==4,subset$n_cells_group==2L)
  single<-run(1L,list(cell_set='set:single'))$outputs$summaries$table
  stopifnot(identical(single$score_mean,c(4,0)),all(single$n_valid==1L))
  TRUE
}
test_matrix_group_reduce_policies_contract <- function(){
  f<-.mgr_fixture(rbind(x=c(0,2,NA,6),y=c(Inf,0,0,8)))
  on.exit(wb_close_bundle(f$bundle))
  result<-function(...)wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::matrix_group_reduce',
    c(list(matrix='values',group_field='group',min_cells=1L,chunk_size=1L),list(...)))
  stopifnot(!result()$ok)
  a<-result(nonfinite_policy='omit');wb_operation_pack_sdk_assert(a);on.exit(wb_session_discard(a$result$session),add=TRUE)
  t<-a$result$run$outputs$summaries$table
  stopifnot(identical(t$score_mean,c(0,4,0,4)),identical(as.integer(t$n_valid),c(1L,2L,1L,2L)),all(t$n_cells_group==2L))
  missing <- .mgr_fixture(rbind(x=c(0,2,NA,6),y=c(Inf,0,0,8)),c(NA,'A','B','A'))
  on.exit(wb_close_bundle(missing$bundle),add=TRUE)
  missing_run <- function(...) wb_operation_pack_sdk_run(missing$bundle,'scwbstatistics::matrix_group_reduce',
    c(list(matrix='values',group_field='group',min_cells=1L,nonfinite_policy='omit'),list(...)))
  stopifnot(!missing_run()$ok)
  dropped<-missing_run(missing_group_policy='drop')
  wb_operation_pack_sdk_assert(dropped);on.exit(wb_session_discard(dropped$result$session),add=TRUE)
  d<-dropped$result$run$outputs$summaries$table
  stopifnot(identical(d$group_id,c('A','B','A','B')),is.na(d$score_mean[[2L]]),d$n_valid[[2L]]==0L,d$n_cells_group[[2L]]==1L)
  TRUE
}


test_matrix_group_reduce_lossless_metadata_label_contract <- function(){
  integer <- .mgr_fixture(labels=c(2L,1L,2L,1L));on.exit(wb_close_bundle(integer$bundle))
  out <- statistics_execute(integer,'matrix_group_reduce',list(matrix='values',group_field='group'))$outputs$summaries$table
  stopifnot(identical(out$group_id,c('2','1','2','1')),identical(out$score_mean,c(2,4,1,4)))
  real <- .mgr_fixture(matrix(c(0,8),1,dimnames=list('x',NULL)),c(0.1+0.2,0.3));on.exit(wb_close_bundle(real$bundle),add=TRUE)
  r <- wb_operation_pack_sdk_run(real$bundle,'scwbstatistics::matrix_group_reduce',list(matrix='values',group_field='group',min_cells=1L))
  stopifnot(!r$ok,r$unchanged,grepl('lossless TEXT/INTEGER',conditionMessage(r$error),fixed=TRUE))
  TRUE
}
