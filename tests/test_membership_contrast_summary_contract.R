.mcs_test_fixture <- function(){
 wb_operation_pack_load('scwbStatistics')
 h<-rbind(g1=c(0,10,10,10),g2=c(-2,0,2,4),zero=c(0,0,0,0));colnames(h)<-paste0('h',1:4)
 q<-rbind(g1=c(0,0,100),g2=c(-1,1,3),zero=c(0,0,0));colnames(q)<-paste0('q',1:3)
 membership<-data.frame(query_cell_id=c('q1',rep('q2',3),rep('q3',3)),cell_id=c('h1','h2','h3','h4','h2','h3','h4'))
 design<-data.frame(query_cell_id=c('q3','q1','q2','q1','q3'),self_cell_id=c('q3','q1','q2','q1','q3'),cohort_id=c('A','A','A','B','B'))
 root<-tempfile('membership-contract-');b<-wb_init_bundle(root);wb_define_cells(b,c(colnames(h),colnames(q)))
 invisible(wb_attach_apply(b,matrices=list(reference=list(mat=Matrix::Matrix(h,sparse=TRUE),layer='scaled',feature_type='gene'),query=list(mat=Matrix::Matrix(q,sparse=TRUE),layer='scaled',feature_type='gene'))))
 source<-list(inputs=list(wb_source_input(source_id='owned_membership_design',role='design_map',format='wb_primitive',scope='in_memory')))
 mr<-wb_import_table(b,wb_prim_obs_table(membership,'explicit_memberships','query_member'),'owned_memberships',source,key_columns=c('query_cell_id','cell_id'))
 qr<-wb_import_table(b,wb_prim_obs_table(design,'query_design','query_cohort'),'owned_queries',source,key_columns=c('query_cell_id','cohort_id'))
 list(root=root,bundle=b,h=h,q=q,membership=membership,design=design,members_ref=mr,queries_ref=qr)
}
.mcs_test_close <- function(f,session=NULL){if(!is.null(session))try(wb_session_discard(session),silent=TRUE);try(wb_close_bundle(f$bundle),silent=TRUE);unlink(f$root,recursive=TRUE)}
.mcs_test_args <- function(f)list(reference_matrix='reference',query_matrix='query',
 memberships=f$members_ref,
 queries=f$queries_ref,query_unit='assay_units',reference_unit='assay_units',
 cell_ids=colnames(f$q),min_cells=1L,feature_chunk_size=2L,cell_chunk_size=2L,query_chunk_size=2L)
.mcs_test_oracle <- function(f,keys=rownames(f$h),baseline='median',threshold=0,tolerance=0){
 rows<-list()
 for(key in keys)for(cohort in unique(f$design$cohort_id)){
  ids<-f$design$query_cell_id[f$design$cohort_id==cohort]
  y<-f$q[key,ids];groups<-lapply(ids,function(q)f$h[key,f$membership$cell_id[f$membership$query_cell_id==q]])
  means<-vapply(groups,mean,numeric(1));medians<-vapply(groups,stats::median,numeric(1))
  reference<-if(baseline=='mean')means else medians;delta<-y-reference
  z<-stats::quantile(delta,c(.25,.5,.75),type=7,names=FALSE)
  rows[[length(rows)+1L]]<-data.frame(signal_id=key,cohort_id=cohort,
   mean_query_value=mean(y),mean_reference_mean=mean(means),mean_reference_median=mean(medians),
   mean_reference_baseline=mean(reference),mean_paired_delta=mean(delta),q25_paired_delta=z[1],median_paired_delta=z[2],
   q75_paired_delta=z[3],iqr_paired_delta=z[3]-z[1],fraction_positive=mean(delta>tolerance),
   fraction_negative=mean(delta< -tolerance),fraction_tied=mean(abs(delta)<=tolerance),
   mean_query_detection=mean(y>threshold),mean_reference_detection=mean(vapply(groups,function(x)mean(x>threshold),numeric(1))),
   mean_detection_delta=mean((y>threshold)-vapply(groups,function(x)mean(x>threshold),numeric(1))),stringsAsFactors=FALSE)
 }
 do.call(rbind,rows)
}

test_membership_contrast_hand_oracle_chunks_and_families <- function(){
 f<-.mcs_test_fixture();current<-wb_session_new();on.exit(.mcs_test_close(f,current))
 for(baseline in c('mean','median'))for(chunks in list(c(1L,1L,1L),c(2L,2L,2L),c(3L,4L,3L))){
  a<-.mcs_test_args(f);a$baseline<-baseline;a$feature_chunk_size<-chunks[1];a$cell_chunk_size<-chunks[2];a$query_chunk_size<-chunks[3]
  r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
  actual<-r$run$outputs$summaries$table;expected<-.mcs_test_oracle(f,baseline=baseline)
  stopifnot(isTRUE(all.equal(actual[names(expected)],expected,tolerance=1e-12)),nrow(actual)==6L,
   all(actual$n_queries_used==actual$n_queries_requested),all(actual$n_reference_measurements_missing==0))
  if(baseline=='mean')stopifnot(actual$mean_reference_mean[1]==20/3,actual$mean_reference_mean[1]!=60/7)
 }
 a<-.mcs_test_args(f);a$features<-'g2';a$detection_threshold<-2;a$direction_tolerance<-1
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 expected<-.mcs_test_oracle(f,keys='g2',threshold=2,tolerance=1)
 stopifnot(isTRUE(all.equal(r$run$outputs$summaries$table[names(expected)],expected,tolerance=1e-12)))
 for(compact in c(FALSE,TRUE)){
  make<-function(x)if(compact)wb_prim_cell_vector_family(rownames(x),colnames(x),x,row_order='key_major')else
   wb_prim_cell_vector_family(rep(rownames(x),each=ncol(x)),rep(colnames(x),times=nrow(x)),as.double(t(x)))
  a<-.mcs_test_args(f);a$reference_matrix<-a$query_matrix<-NULL
  a$reference_signal<-make(f$h);a$query_signal<-make(f$q);a$signal_keys<-c('g2','g1')
  r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
  expected<-.mcs_test_oracle(f,keys=c('g2','g1'))
  stopifnot(isTRUE(all.equal(r$run$outputs$summaries$table[names(expected)],expected,tolerance=1e-12)))
 }
 TRUE
}

test_membership_contrast_policies_and_axis_negatives <- function(){
 f<-.mcs_test_fixture();on.exit(.mcs_test_close(f));base<-.mcs_test_args(f)
 bads<-list()
 add<-function(name,a)bads[[name]]<<-a
 a<-base;a$memberships<-wb_prim_obs_table(rbind(f$membership,f$membership[1,]),'explicit_memberships','query_member');add('duplicate_member',a)
 a<-base;a$queries<-wb_prim_obs_table(rbind(f$design,f$design[1,]),'query_design','query_cohort');add('duplicate_cohort',a)
 a<-base;a$reference_unit<-'other';add('units',a)
 a<-base;a$features<-'absent';add('wrong_key',a)
 a<-base;a$cell_ids<-'h1';add('wrong_query_axis',a)
 a<-base;a$query_matrix<-'reference';add('wrong_source',a)
 a<-base;a$max_output_rows<-1L;add('output_cap',a)
 a<-base;a$max_buffer_values<-1L;add('buffer_cap',a)
 a<-base;a$weights<-1;add('implicit_weights_forbidden',a)
 a<-base;a$reference_matrix<-NULL;add('incomplete_source_pair',a)
 for(a in bads){r<-wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::membership_contrast_summary',a);stopifnot(!r$ok,r$unchanged,r$staging_unchanged)}
 missing<-f$membership;missing$cell_id[1]<-'foreign';a<-base;a$memberships<-wb_prim_obs_table(missing,'explicit_memberships','query_member')
 r<-wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::membership_contrast_summary',a);stopifnot(!r$ok,r$unchanged)
 a$missing_member_policy<-'drop';a$empty_query_policy<-'drop'
 r<-wb_session_run_op(wb_session_new(),f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a)
 stopifnot(all(r$run$outputs$summaries$table$n_queries_dropped==1L));wb_session_discard(r$session)
 make<-function(x)wb_prim_cell_vector_family(rownames(x),colnames(x),x,row_order='key_major')
 a<-base;a$reference_matrix<-a$query_matrix<-NULL;h<-f$h;h['g1','h2']<-NA_real_;q<-f$q;q['g2','q1']<-NA_real_
 a$reference_signal<-make(h);a$query_signal<-make(q)
 r<-wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::membership_contrast_summary',a);stopifnot(!r$ok,r$unchanged)
 a$nonfinite_policy<-'omit';a$empty_query_policy<-'drop'
 r<-wb_session_run_op(wb_session_new(),f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a)
 t<-r$run$outputs$summaries$table;stopifnot(all(t$n_queries_dropped[t$signal_id=='g2']==1L),identical(as.numeric(t$n_reference_measurements_nonfinite[t$signal_id=='g1']),c(2,1)))
 wb_session_discard(r$session)
 # Old non-cell operation still executes on a bundle without cells.
 empty<-wb_init_bundle(tempfile('membership-old-noncell-'));on.exit(wb_close_bundle(empty),add=TRUE)
 r<-wb_session_run_op(wb_session_new(),empty,'scwbstatistics::table_group_reduce',inputs=list(table=wb_prim_obs_table(data.frame(g='a',v=2)),group_columns='g',value_columns='v'))
 stopifnot(r$run$outputs$summaries$table$score_mean==2);wb_session_discard(r$session)
 TRUE
}

test_membership_contrast_native_lifecycle_rollback <- function(){
 f<-.mcs_test_fixture();current<-wb_session_new();on.exit(.mcs_test_close(f,current))
 wb_operation_pack_load('scwbMembershipSourceTest',lib.loc=.mcs_source_library())
 sources<-wb_session_run_op(current,f$bundle,'membershipsourcetest::emit',inputs=list(reference_matrix='reference',query_matrix='query',min_cells=1L));current<-sources$session
 a<-.mcs_test_args(f);a$reference_matrix<-a$query_matrix<-NULL
 a$reference_signal<-wb_ref_run(sources$run$run_id,'reference_signal');a$query_signal<-wb_ref_run(sources$run$run_id,'query_signal')
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 expected<-r$run$outputs$summaries
 for(fault in c('after_first_terminal','before_publication')){
  failed<-wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::membership_contrast_summary',a,session=current,fault=fault)
  stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
 }
 before<-wb_operation_pack_sdk_state(f$bundle)
 opts<-options(scworkbench.promotion_transaction_test_hook=function(event,...)if(event=='after_payload_move_before_database_commit')stop('MEMBERSHIP_ROLLBACK'))
 outputs<-list(wb_ref_run(sources$run$run_id,'reference_signal'),wb_ref_run(r$run$run_id,'summaries'))
 failed<-tryCatch(wb_session_promote_current(f$bundle,current,outputs=outputs),error=identity,finally=options(opts))
 stopifnot(inherits(failed,'error'),grepl('MEMBERSHIP_ROLLBACK',conditionMessage(failed),fixed=TRUE),identical(before,wb_operation_pack_sdk_state(f$bundle)))
 kept<-wb_session_promote_current(f$bundle,current,outputs=outputs)
 rid<-kept$promoted$artifact_id[kept$promoted$output=='reference_signal'];qid<-kept$promoted$artifact_id[kept$promoted$output=='query_signal'];sid<-kept$promoted$artifact_id[kept$promoted$output=='summaries']
 stopifnot(length(rid)==1,length(qid)==1,length(sid)==1)
 invisible(wb_session_discard(current));current<-wb_session_new();stopifnot(wb_finalize_recipient_bundle(f$bundle)$ready);wb_close_bundle(f$bundle)
 moved<-paste0(f$root,'-relocated');stopifnot(file.rename(f$root,moved));f$root<-moved
 f$bundle<-wb_open_bundle(moved,read_only=TRUE);loaded<-wb_art_load(f$bundle,sid);stopifnot(identical(loaded$table,expected$table),isTRUE(all.equal(loaded,expected,tolerance=1e-12)));wb_close_bundle(f$bundle)
 f$bundle<-wb_open_bundle(moved);a$reference_signal<-wb_ref_artifact(rid,'reference_signal');a$query_signal<-wb_ref_artifact(qid,'query_signal')
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 stopifnot(isTRUE(all.equal(r$run$outputs$summaries,expected,tolerance=1e-12)))
 TRUE
}

test_membership_contrast_sparse_absence_and_empty <- function(){
 f<-.mcs_test_fixture();current<-wb_session_new();on.exit(.mcs_test_close(f,current));a<-.mcs_test_args(f)
 long<-function(x)wb_prim_cell_vector_family(rep(rownames(x),each=ncol(x)),rep(colnames(x),times=nrow(x)),as.double(t(x)))
 h<-long(f$h);keep<-!(h$key=='g1'&h$cell_id=='h2');for(n in c('key','cell_id','value'))h[[n]]<-h[[n]][keep]
 a$reference_matrix<-a$query_matrix<-NULL;a$reference_signal<-h;a$query_signal<-long(f$q)
 failed<-wb_operation_pack_sdk_run(f$bundle,'scwbstatistics::membership_contrast_summary',a)
 stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
 a$missing_member_policy<-'drop'
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 t<-r$run$outputs$summaries$table
 stopifnot(identical(t$n_reference_measurements_missing[t$signal_id=='g1'],c(2,1)),all(t$n_reference_measurements_missing[t$signal_id=='zero']==0),all(t$mean_reference_detection[t$signal_id=='zero']==0))
 h<-f$h;h['g1',]<-NA_real_;a$reference_signal<-wb_prim_cell_vector_family(rownames(h),colnames(h),h,row_order='key_major')
 a$nonfinite_policy<-'omit';a$empty_query_policy<-'drop'
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 t<-r$run$outputs$summaries$table;stopifnot(all(t$status[t$signal_id=='g1']=='no_valid_queries'),all(is.na(t$mean_paired_delta[t$signal_id=='g1'])),all(t$n_queries_used[t$signal_id=='g1']==0))
 # Native matrix singleton plus selected feature order.
 a<-.mcs_test_args(f);a$memberships<-wb_prim_obs_table(f$membership[f$membership$query_cell_id=='q1',],'explicit_memberships','query_member')
 a$queries<-wb_prim_obs_table(f$design[f$design$query_cell_id=='q1',],'query_design','query_cohort');a$cell_ids<-'q1';a$features<-c('g2','g1')
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 t<-r$run$outputs$summaries$table;stopifnot(identical(unique(t$signal_id),c('g2','g1')),all(t$n_queries_used==1),all(t$iqr_paired_delta==0),all(t$mean_paired_delta==t$median_paired_delta))
 TRUE
}

test_membership_contrast_source_current_guard <- function(){
 f<-.mcs_test_fixture();current<-wb_session_new();on.exit(.mcs_test_close(f,current))
 wb_operation_pack_load('scwbMembershipSourceTest',lib.loc=.mcs_source_library())
 sources<-wb_session_run_op(current,f$bundle,'membershipsourcetest::emit',inputs=list(reference_matrix='reference',query_matrix='query',min_cells=1L));current<-sources$session
 a<-.mcs_test_args(f);a$reference_matrix<-a$query_matrix<-NULL
 a$reference_signal<-wb_ref_run(sources$run$run_id,'reference_signal');a$query_signal<-wb_ref_run(sources$run$run_id,'query_signal')
 view<-wb_session_view(current);relative<-sources$run$outputs$reference_signal$rectangular$payload$path
 path<-file.path(view$dir,relative);stopifnot(file.exists(path));backup<-tempfile();stopifnot(file.copy(path,backup));mtime<-file.info(path)$mtime
 before<-wb_operation_pack_sdk_state(f$bundle);seen<-FALSE
 opts<-options(scworkbench.operation_pack_v2_test_hook=function(event,...){if(event=='audited'&&!seen){seen<<-TRUE;con<-file(path,'ab');writeBin(as.raw(c(1,2)),con);close(con)}})
 failed<-tryCatch(wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a),error=identity,finally={options(opts);file.copy(backup,path,overwrite=TRUE);Sys.setFileTime(path,mtime);unlink(backup)})
 stopifnot(seen,inherits(failed,'error'),identical(before,wb_operation_pack_sdk_state(f$bundle)))
 r<-wb_session_run_op(current,f$bundle,'scwbstatistics::membership_contrast_summary',inputs=a);current<-r$session
 stopifnot(all(r$run$outputs$summaries$table$status=='ok'))
 TRUE
}
