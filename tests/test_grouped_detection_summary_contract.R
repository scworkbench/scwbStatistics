.gds_params <- function(...) {defaults<-list(group_field='group',stratum_field=NULL,pairs=list(),
 detection_threshold=0,cell_chunk_size=3L,max_buffer_values=16777216L,max_output_rows=100000L,
 missing_label_policy='error',nonfinite_policy='omit');args<-list(...);defaults[names(args)]<-args;defaults}
.gds_mock <- function(x,group,stratum=NULL,params=.gds_params(),sparse=FALSE) {
 cells<-colnames(x);features<-rownames(x);cursor<-0L;answer<-NULL
 fields<-list(list(parameter='group_field',name='group',value_type='categorical',storage_type='TEXT',values=lapply(group,function(v)if(is.na(v))NULL else v)))
 if(!is.null(stratum)) {params$stratum_field<-'stratum';fields[[2L]]<-list(parameter='stratum_field',name='stratum',value_type='categorical',storage_type='TEXT',values=lapply(stratum,function(v)if(is.na(v))NULL else v))}
 readers<-list(cell_labels=function()list(schema='scworkbench.ordered_cell_metadata.snapshot.v1',cell_id=as.list(cells),fields=fields),
 matrix_chunks=function(){ids<-seq.int(cursor+1L,min(length(cells),cursor+params$cell_chunk_size));cursor<<-max(ids);v<-x[,ids,drop=FALSE];if(sparse)v<-Matrix::Matrix(v,sparse=TRUE);list(cell_id=cells[ids],feature_id=features,values=v)})
 scwbStatistics:::.run_grouped_detection_summary(readers,list(write_terminal_primitive=function(name,value)answer<<-value),params,list(inputs=list(matrix=list(cells=cells,features=features))))
 stopifnot(cursor==length(cells));answer
}
.gds_oracle <- function(table,x,group,stratum=NULL,threshold=0) {
 for(i in seq_len(nrow(table))) {
  z<-table[i,];ids<-which(!is.na(group)&nzchar(group)&group==z$group_id)
  if(!is.null(stratum))ids<-ids[!is.na(stratum[ids])&nzchar(stratum[ids])&stratum[ids]==z$stratum_id]
  a<-x[z$feature_a,ids];pair<-z$summary_kind=='pair';b<-if(pair)x[z$feature_b,ids] else a
  keep<-is.finite(a)&is.finite(b);a<-a[keep]>threshold;b<-b[keep]>threshold
  stopifnot(z$n_cells_group==length(ids),z$n_eligible==sum(keep),z$n_missing==sum(!keep),
   z$detected_count==sum(a&b),z$detected_a==sum(a),
   isTRUE(all.equal(z$detected_fraction,if(length(a))mean(a&b)else NA_real_)))
  if(pair)stopifnot(z$detected_b==sum(b),z$n00==sum(!a&!b),z$n01==sum(!a&b),z$n10==sum(a&!b),z$n11==sum(a&b),
   z$n00+z$n01+z$n10+z$n11==z$n_eligible)
 }
 TRUE
}
test_grouped_detection_summary_oracle_chunk_sparse_contract <- function() {
 statistics_activate_pack();set.seed(20261118)
 for(seed in seq_len(30L)) {
  x<-matrix(sample(c(NA,NaN,Inf,-Inf,-1,0,0,0,1,2,4),3L*37L,replace=TRUE),3L,
   dimnames=list(c('Igkv','Igkc','Iglc3'),paste0('c',seq_len(37L))))
  group<-sample(c('tumor','healthy','g/1',NA,''),37L,TRUE);group[1:2]<-c('tumor','healthy')
  stratum<-sample(c('depth_low','depth_high','s/1',NA,''),37L,TRUE)
  pairs<-list(list(key='kappa',feature_a='Igkv',feature_b='Igkc'),list(key='light',feature_a='Igkc',feature_b='Iglc3'))
  threshold<-c(-1,0,1)[(seed-1L)%%3L+1L]
  p<-.gds_params(pairs=pairs,missing_label_policy='drop',detection_threshold=threshold)
  a<-.gds_mock(x,group,stratum,p)$table
  b<-.gds_mock(x,group,stratum,modifyList(p,list(cell_chunk_size=37L)),TRUE)$table
  stopifnot(any(a$summary_kind=='pair'),identical(a,b),.gds_oracle(a,x,group,stratum,threshold))
 }
 TRUE
}
test_grouped_detection_summary_missing_empty_shared_denominator_contract <- function() {
 statistics_activate_pack()
 x<-rbind(Igkv=c(1,NA,0,NA),Igkc=c(1,1,0,Inf),Iglc3=c(0,1,0,NA));colnames(x)<-paste0('c',1:4)
 p<-.gds_params(pairs=list(list(key='k',feature_a='Igkv',feature_b='Igkc')))
 t<-.gds_mock(x,c('B','B','A','empty'),params=p)$table
 stopifnot(.gds_oracle(t,x,c('B','B','A','empty')),identical(t$group_id[1:3],c('B','A','empty')))
 pair<-t[t$summary_kind=='pair'&t$group_id=='B',];single<-t[t$summary_kind=='feature'&t$feature_a=='Igkc'&t$group_id=='B',]
 stopifnot(pair$n_eligible==1L,pair$detected_b==1L,single$n_eligible==2L,single$detected_count==2L,
  all(t$n_eligible[t$group_id=='empty']==0L),all(is.na(t$detected_fraction[t$group_id=='empty'])))
 expect_error<-function(expr)stopifnot(inherits(try(force(expr),silent=TRUE),'try-error'))
 expect_error(.gds_mock(x,c(NA,'B','A','A'),params=p))
 expect_error(.gds_mock(x,c('B','B','A','A'),params=modifyList(p,list(nonfinite_policy='error'))))
 expect_error(.gds_mock(x,c('B','B','A','A'),params=modifyList(p,list(max_buffer_values=1L))))
 expect_error(.gds_mock(x,c('B','B','A','A'),params=modifyList(p,list(max_output_rows=1L))))
 p$pairs[[1L]]$feature_b<-'missing';expect_error(.gds_mock(x,c('B','B','A','A'),params=p))
 TRUE
}
test_grouped_detection_summary_public_selection_contract <- function() {
 statistics_activate_pack();b<-wb_init_bundle(tempfile('grouped-detection-public-'));on.exit(wb_close_bundle(b))
 cells<-paste0('c',1:6);x<-rbind(Igkv=c(0,1,2,0,1,0),Igkc=c(0,2,0,1,1,0),Iglc3=c(1,0,1,0,1,0));colnames(x)<-cells
 group<-c('B','A','B','A','B','A');stratum<-c('low','high','low','high','high','high')
 wb_define_cells(b,cells,metadata=data.frame(cell_id=rev(cells),group=rev(group),stratum=rev(stratum)))
 wb_attach_matrix(b,'rna',Matrix::Matrix(x,sparse=TRUE),feature_type='gene')
 wb_cell_set_set(b,'subset',c('c5','c1','c3'))
 params<-list(matrix='rna',features=c('Iglc3','Igkc','Igkv'),group_field='group',stratum_field='stratum',
  pairs=list(list(key='light',feature_a='Igkv',feature_b='Igkc')),cell_chunk_size=2L,cell_set='set:subset',min_cells=1L)
 result<-wb_operation_pack_sdk_run(b,'scwbstatistics::grouped_detection_summary',params)
 if(!result$ok)stop(result$error);on.exit(wb_session_discard(result$result$session),add=TRUE)
 rec <- result$result$run$inputs$scientific_arguments$pairs
 stopifnot(identical(unlist(rec$selected),params$features),
   identical(rec$definitions,params$pairs),rec$universe$count==nrow(x))
 t<-result$result$run$outputs$summaries$table;ids<-which(cells%in%c("c5","c1","c3"))
 stopifnot(.gds_oracle(t,x[,ids,drop=FALSE],group[ids],stratum[ids]),result$read_observations[[1L]]$call_count==2L,
   identical(unique(t$feature_a[1:6]),c('Iglc3','Igkc','Igkv')))
 bad<-params;bad$pairs[[1L]]$feature_a<-'foreign'
 failed<-wb_operation_pack_sdk_run(b,'scwbstatistics::grouped_detection_summary',bad)
 stopifnot(!failed$ok,failed$unchanged)
 TRUE
}
test_grouped_detection_summary_metadata_type_recipe_contract <- function() {
 statistics_activate_pack();b<-wb_init_bundle(tempfile('grouped-detection-labels-'));on.exit(wb_close_bundle(b))
 cells<-paste0('c',1:4);x<-rbind(a=c(0,1,0,2),b=c(1,1,0,2));colnames(x)<-cells
 wb_define_cells(b,cells,metadata=data.frame(cell_id=cells,group_integer=c(2L,1L,2L,1L),group_real=c(.1+.2,.3,.3,.1+.2),depth=c(0,5,10,20),tumor=c('T','T','H','H')))
 wb_attach_matrix(b,'counts',Matrix::Matrix(x,sparse=TRUE),feature_type='gene')
 args<-list(matrix='counts',features=c('a','b'),group_field='group_integer',min_cells=1L)
 r<-wb_operation_pack_sdk_run(b,'scwbstatistics::grouped_detection_summary',args)
 if(!r$ok)stop(r$error);invisible(wb_session_discard(r$result$session))
 stopifnot(identical(unique(r$result$run$outputs$summaries$table$group_id),c('2','1')))
 args$group_field<-wb_metadata_field_resolve(b,'group_integer')$field_id[[1L]]
 stable<-wb_operation_pack_sdk_run(b,'scwbstatistics::grouped_detection_summary',args)
 if(!stable$ok)stop(stable$error);invisible(wb_session_discard(stable$result$session))
 stopifnot(identical(stable$result$run$outputs$summaries$table,r$result$run$outputs$summaries$table))
 args$group_field<-'group_real';bad<-wb_operation_pack_sdk_run(b,'scwbstatistics::grouped_detection_summary',args)
 stopifnot(!bad$ok,bad$unchanged,grepl('lossless TEXT/INTEGER',conditionMessage(bad$error),fixed=TRUE))
 source(system.file('examples','grouped_detection_recipe.R',package='scwbStatistics'),local=TRUE)
 prepare_depth_strata(b,'depth',c(-Inf,5,Inf),c('low','high'),'depth_bin')
 subsets<-tumor_detection_subsets(b,'counts','tumor','T','a','b')
 stopifnot(identical(as.character(subsets$tumor),c('c1','c2')),identical(as.character(subsets$both_positive),'c2'))
 r<-run_grouped_detection_recipe(b,'counts',c('a','b'),'group_integer','depth_bin',list(list(key='ab',feature_a='a',feature_b='b')))
 stopifnot(any(r$run$outputs$summaries$table$summary_kind=='pair'));invisible(wb_session_discard(r$session))
 TRUE
}
