.run_membership_contrast_summary <- function(readers,writers,params,context) {
  membership<-.gr_table(readers$memberships(),'memberships')
  design<-.gr_table(readers$queries(),'queries')
  qc<-params$query_column;mc<-params$member_column;cc<-params$cohort_column;sc<-params$self_column
  .mcs_assert(qc!=mc&&cc!=qc&&cc!=sc,'query/member/cohort column roles collide.')
  .gr_columns(membership,c(qc,mc),'membership columns');.gr_columns(design,unique(c(qc,cc,sc)),'query design columns')
  .mcs_assert(nrow(design)>0L&&nrow(membership)<=params$max_membership_rows,'empty query design or membership control limit exceeded.')
  for(name in c(qc,mc)).mcs_ids(membership[[name]],name)
  for(name in unique(c(qc,cc,sc))).mcs_ids(design[[name]],name)
  .mcs_assert(!anyDuplicated(membership[c(qc,mc)]),'duplicate query/member tuples.')
  .mcs_assert(!anyDuplicated(design[c(qc,cc)]),'duplicate query/cohort tuples.')
  query_ids<-unique(design[[qc]]);qmap<-match(design[[qc]],query_ids)
  first<-match(query_ids,design[[qc]]);self<-design[[sc]][first]
  .mcs_assert(identical(unname(self[qmap]),unname(design[[sc]]))&&!anyDuplicated(self),'query-self mapping must be consistent and one-to-one.')
  .mcs_assert(all(membership[[qc]]%in%query_ids),'memberships contain an undeclared query.')
  .mcs_assert(all(self%in%as.character(context$effective_cells)),'query design exceeds the selected engine cell axis.')
  cohorts<-unique(design[[cc]])
  matrix_mode<-all(c('reference_matrix','query_matrix')%in%names(readers))
  family_mode<-all(c('reference_signal','query_signal')%in%names(readers))
  .mcs_assert(xor(matrix_mode,family_mode)&&
    sum(c('reference_matrix','query_matrix','reference_signal','query_signal')%in%names(readers))==2L,
    'supply exactly one complete matrix pair or one complete reference-family pair.')
  rn<-if(matrix_mode)'reference_matrix'else'reference_signal';qn<-if(matrix_mode)'query_matrix'else'query_signal'
  rg<-context$inputs[[rn]];qg<-context$inputs[[qn]]
  keys<-if(matrix_mode)as.character(rg$features)else as.character(if(is.null(params$signal_keys))rg$keys else params$signal_keys)
  available_query<-if(matrix_mode)qg$features else qg$keys
  .mcs_assert(length(keys)>0L&&!anyNA(keys)&&!anyDuplicated(keys)&&all(keys%in%available_query)&&
    (matrix_mode||all(keys%in%rg$keys)),'signals must be unique and present in both sources.')
  .mcs_assert(matrix_mode||is.null(params$features),'features selects matrices; use signal_keys for families.')
  .mcs_assert(!matrix_mode||is.null(params$signal_keys),'signal_keys selects families; use features for matrices.')
  .mcs_assert(identical(params$query_unit,params$reference_unit),'declared query and reference units must agree exactly.')
  .mcs_assert(all(self%in%qg$cells),'query-self IDs are absent from the query source.')
  .mcs_assert(as.double(length(keys))*length(cohorts)<=params$max_output_rows,'cohort summary cardinality limit exceeded before value reads.')
  present<-membership[[mc]]%in%rg$cells
  .mcs_assert(params$missing_member_policy=='drop'||all(present),'reference member IDs absent from source.')
  requested<-tabulate(match(membership[[qc]],query_ids),nbins=length(query_ids))
  admitted<-membership[present,,drop=FALSE]
  grouped<-split(admitted[[mc]],factor(admitted[[qc]],levels=query_ids),drop=FALSE)
  # Canonical ID order avoids input-row-order-dependent arithmetic folding.
  grouped<-lapply(grouped,function(x)sort(x,method='radix'))
  reference_cells<-unique(as.character(rg$cells))
  needed<-reference_cells[reference_cells%in%unique(admitted[[mc]])]
  .mcs_assert(params$empty_query_policy=='drop'||all(lengths(grouped)>0L),'empty admitted query membership.')
  # Build the source-ID index once, rather than rebuilding its hash per query.
  member_index<-match(unlist(grouped,use.names=FALSE),needed)
  groups<-split(member_index,factor(rep(seq_along(grouped),lengths(grouped)),
    levels=seq_along(grouped)),drop=FALSE)
  estimate<-min(length(keys),params$feature_chunk_size)*(length(needed)+10*length(query_ids)+
    3*max(c(0L,lengths(groups)))*min(length(query_ids),params$query_chunk_size))
  .mcs_assert(estimate<=params$max_buffer_values,'estimated transient value budget exceeded; reduce chunk sizes.')
  pieces<-list();tile<-0L
  for(part in scworkbench::wb_partition_axis(keys,params$feature_chunk_size)) {
    reference<-.mcs_read(readers[[rn]],rg,part,needed,if(matrix_mode)'matrix'else'family',params$cell_chunk_size,params)
    query<-.mcs_read(readers[[qn]],qg,part,self,if(matrix_mode)'matrix'else'family',params$cell_chunk_size,params)
    local<-.mcs_local(reference,groups,params$query_chunk_size,params$detection_threshold)
    for(cohort in cohorts) {
      rows<-which(design[[cc]]==cohort);indices<-qmap[rows]
      tile<-tile+1L;pieces[[tile]]<-.mcs_cohort(part,cohort,indices,query,local,requested,params)
    }
  }
  out<-do.call(rbind,pieces)
  out<-out[order(match(out$signal_id,keys),match(out$cohort_id,cohorts)),,drop=FALSE];rownames(out)<-NULL
  meta<-list(baseline=params$baseline,query_weighting='equal_valid_query',local_weighting='unweighted_members',
    duplicate_policy='reject_query_member_and_query_cohort_tuples',overlap_policy='allowed_across_queries_and_cohorts',
    quantile_type=7L,quantile_probabilities=c(.25,.5,.75),row_order='signal_then_first_cohort_occurrence',
    missing_member_policy=params$missing_member_policy,nonfinite_policy=params$nonfinite_policy,
    empty_query_policy=params$empty_query_policy,detection_threshold=params$detection_threshold,
    direction_tolerance=params$direction_tolerance,sparse_implicit_zeros='observed',absent_measurements='never_zero_filled',
    query_unit=params$query_unit,reference_unit=params$reference_unit,fraction_unit='dimensionless',source_kind=if(matrix_mode)'matrix'else'cell_vector_family')
  writers$write_terminal_primitive('summaries',scworkbench::wb_prim_obs_table(out,
    table_type='membership_contrast_summary',entity_kind='signal_cohort',meta=meta))
  invisible(NULL)
}
