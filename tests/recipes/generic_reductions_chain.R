# Owned numerical qualification and runnable public recipe. No SQL, private core
# helpers, file-path capability construction or driver-side scientific adapters.
generic_reductions_producer <- function(root) {
  dir.create(root,recursive=TRUE,showWarnings=FALSE)
  stopifnot('wb_import_table'%in%getNamespaceExports('scworkbench'))
  wb_operation_pack_load('scwbStatistics')
  b<-wb_init_bundle(file.path(root,'producer.bundle'));on.exit(try(wb_close_bundle(b),silent=TRUE),add=TRUE)
  cells<-paste0('c',1:4)
  values<-rbind(x=c(0,2,4,6),y=c(2,0,0,8));colnames(values)<-cells
  wb_define_cells(b,cells,metadata=data.frame(cell_id=rev(cells),group=c('A','B','A','B')))
  wb_attach_matrix(b,'counts',Matrix::Matrix(values,sparse=TRUE),layer='counts',feature_type='gene')
  pairs<-data.frame(pair_id=c('p1','p2'),prediction_feature=c('x','y'),
    target_feature=c('x','y'),target_group=c('B','B'),
    reference_feature=c('x','y'),reference_group=c('A','A'))
  source<-list(inputs=list(wb_source_input(source_id='owned_pair_design',role='design_map',
    format='wb_primitive',scope='in_memory')))
  map<-wb_import_table(b,wb_prim_obs_table(pairs,table_type='directed_design',entity_kind='pair'),
    'pair_design',source,key_columns='pair_id')
  costs<-list()
  execute<-function(label,session,op,inputs){
    start<-proc.time()[['elapsed']]
    result<-wb_session_run_op(session,b,paste0('scwbstatistics::',op),inputs=c(inputs,list(min_cells=1L)))
    costs[[label]]<<-proc.time()[['elapsed']]-start
    result
  }
  matrix<-execute('matrix',wb_session_new(),'matrix_group_reduce',list(
    matrix='counts',group_field='group',features=c('y','x'),chunk_size=1L))
  table<-execute('table',matrix$session,'table_group_reduce',list(
    table=wb_ref_run(matrix$run$run_id,'summaries'),group_columns='feature_id',value_columns='score_mean'))
  contrast<-execute('contrast',table$session,'keyed_group_contrast',list(
    summaries=wb_ref_run(matrix$run$run_id,'summaries'),pairs=map,
    summary_keys=c('feature_id','group_id'),target_keys=c('target_feature','target_group'),
    reference_keys=c('reference_feature','reference_group'),value_columns='score_mean',size_columns='n_cells_group'))
  projected<-execute('projection',contrast$session,'keyed_project',list(
    source=wb_ref_run(table$run$run_id,'summaries'),map=map,source_keys='feature_id',map_keys='prediction_feature',
    source_columns='score_mean',output_columns='prediction'))
  comparison<-execute('comparison',projected$session,'keyed_numeric_compare',list(
    a=wb_ref_run(projected$run$run_id,'projected'),b=wb_ref_run(contrast$run$run_id,'contrasts'),
    a_keys='pair_id',b_keys='pair__pair_id',a_values='prediction',b_values='difference',compare_space='raw'))
  # Independent hand expectations, used only by this owned qualification fixture.
  stopifnot(identical(matrix$run$outputs$summaries$table$feature_id,c('y','y','x','x')),
    identical(matrix$run$outputs$summaries$table$score_mean,c(1,4,2,4)),
    identical(table$run$outputs$summaries$table$score_mean,c(2.5,3)),
    identical(projected$run$outputs$projected$table$prediction,c(3,2.5)),
    identical(contrast$run$outputs$contrasts$table$difference,c(-2,-3)),
    identical(comparison$run$outputs$summary$table$mse,27.625))
  start<-proc.time()[['elapsed']]
  promoted<-wb_session_promote_current(b,comparison$session,
    outputs=list(wb_ref_run(comparison$run$run_id,'summary')))
  costs$promotion<-proc.time()[['elapsed']]-start
  terminal <- promoted$promoted[promoted$promoted$run_id==comparison$run$run_id,,drop=FALSE]
  stopifnot(nrow(terminal)==2L,all(terminal$status=='ok'),!any(promoted$promoted$status=='error'))
  wb_session_discard(comparison$session)
  id<-promoted$promoted$artifact_id[promoted$promoted$run_id==comparison$run$run_id & promoted$promoted$output=='summary'][[1L]]
  stopifnot(identical(wb_art_load(b,id)$table$mse,27.625),nrow(wb_art_load(b,'pair_design')$table)==2L)
  start<-proc.time()[['elapsed']];stopifnot(wb_finalize_recipient_bundle(b)$ready);costs$finalize<-proc.time()[['elapsed']]-start
  wb_close_bundle(b);b<-NULL
  fs::dir_copy(file.path(root,'producer.bundle'),file.path(root,'relocated.bundle'))
  jsonlite::write_json(list(status='PASS_PUBLIC_COMPOSED_PRODUCER',expected_mse=27.625,
    summary_artifact=id,cost_seconds=costs,new_fits=0,operations=c('matrix_group_reduce','table_group_reduce','keyed_group_contrast','keyed_project','keyed_numeric_compare')),
    file.path(root,'RESULT.json'),pretty=TRUE,auto_unbox=TRUE)
  TRUE
}

generic_reductions_recipient <- function(source_dir,output_root) {
  dir.create(output_root,recursive=TRUE,showWarnings=FALSE)
  b<-wb_open_bundle(source_dir,read_only=TRUE);on.exit(wb_close_bundle(b),add=TRUE)
  stopifnot(length(wb_list_ops())==5L)
  artifacts<-wb_art_list(b,include_provenance=TRUE)
  ids<-Filter(function(id)identical(wb_art_load(b,id)$table_type,'keyed_numeric_compare_summary'),artifacts$artifact_id)
  stopifnot(length(ids)==1L,identical(wb_art_load(b,ids[[1L]])$table$mse,27.625))
  wb_operation_pack_load('scwbStatistics')
  plan<-wb_target_reproduction_plan(b,paste0('artifact:',ids[[1L]]))
  expected<-paste0('scwbstatistics::',c('matrix_group_reduce','table_group_reduce','keyed_group_contrast','keyed_project','keyed_numeric_compare'))
  stopifnot(plan$status=='ok',length(plan$run_order)==5L,setequal(plan$runs$op_name,expected))
  destination<-wb_init_bundle(file.path(output_root,'replay.bundle'))
  # Copy only the declared ground count/metadata boundary, not scientific results.
  counts<-as.matrix(wb_slice(b,'counts'))
  meta<-wb_meta(b,cells=colnames(counts),cols=c('cell_id','group'))
  wb_define_cells(destination,colnames(counts),metadata=meta)
  wb_attach_matrix(destination,'counts',Matrix::Matrix(counts,sparse=TRUE),layer='counts',feature_type='gene')
  ground<-artifacts[artifacts$source_op=='source_table_import',,drop=FALSE]
  stopifnot(nrow(ground)==1L)
  for(i in seq_len(nrow(ground))){
    id<-ground$artifact_id[[i]];params<-jsonlite::fromJSON(ground$provenance_json[[i]],simplifyVector=FALSE)$params
    wb_import_table(destination,wb_art_load(b,id),id,params$source_identity,
      key_columns=as.character(unlist(params$key_columns,use.names=FALSE)))
  }
  wb_close_bundle(destination)
  writeLines(wb_target_emit_r_script(plan,file.path(output_root,'replay.bundle')),file.path(output_root,'emitted-replay.R'))
  start<-proc.time()[['elapsed']];result<-wb_target_execute_plan(plan,file.path(output_root,'replay.bundle'));elapsed<-proc.time()[['elapsed']]-start
  stopifnot(result$status=='promoted_and_verified',all(result$verification$equivalence_verified==1L),
    all(result$verification$replay_equivalence_policy=='exact_canonical_value'))
  actual<-wb_open_bundle(file.path(output_root,'replay.bundle'),read_only=TRUE)
  hits<-Filter(function(id)identical(wb_art_load(actual,id)$table_type,'keyed_numeric_compare_summary'),wb_art_list(actual)$artifact_id)
  stopifnot(length(hits)==1L,identical(wb_art_load(actual,hits[[1L]])$table,wb_art_load(b,ids[[1L]])$table))
  wb_close_bundle(actual)
  report<-wb_bundle_validation_report(source_dir,'recipient');stopifnot(report$ok,nrow(report$diagnostics)==0L,nrow(report$skipped_checks)==0L)
  write<-tryCatch({con<-file(file.path(source_dir,'kernel-write-probe'),'wb');close(con);NULL},error=identity)
  stopifnot(inherits(write,'error'))
  saveRDS(plan,file.path(output_root,'plan.rds'));saveRDS(result,file.path(output_root,'replay-result.rds'))
  jsonlite::write_json(list(status='PASS_PUBLIC_COMPOSED_RECIPIENT_REPLAY',native_replay=result$status,
    analytical_runs=length(plan$run_order),verification=result$verification,
    source_diagnostics=report$diagnostics,source_skips=report$skipped_checks,
    source_boundary='public count/metadata attachment and wb_import_table; no analytical result copied',
    kernel_RO_write_rejected=TRUE,replay_seconds=elapsed,new_fits=0),file.path(output_root,'RESULT.json'),pretty=TRUE,auto_unbox=TRUE)
  TRUE
}
