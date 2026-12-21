.detection_masks <- function(x, threshold = 0) {
  valid <- is.finite(x)
  list(valid = valid, positive = valid & x > threshold)
}

.gds_assert <- function(ok,message) {
  if(!isTRUE(ok))stop(paste0('grouped_detection_summary: ',message),call.=FALSE)
}

# Aggregate only; scratch values and masks live for one bounded cell block.
.run_grouped_detection_summary <- function(readers,writers,params,context) {
  grant<-context$inputs$matrix;cells<-as.character(grant$cells);features<-as.character(grant$features)
  .gds_assert(length(cells)>0L&&length(features)>0L,'selected matrix domain is empty.')
  .gds_assert(length(features)<=256L&&length(features)*min(length(cells),params$cell_chunk_size)<=params$max_buffer_values,
    'transient value budget exceeded; select fewer features or reduce cell_chunk_size.')
  .gds_assert(is.finite(params$detection_threshold),'detection_threshold must be finite.')
  .gds_assert(is.character(params$group_field)&&length(params$group_field)==1L,'group_field is required.')
  metadata<-readers$cell_labels();wanted<-c(params$group_field,params$stratum_field)
  .gds_assert(identical(metadata$schema,'scworkbench.ordered_cell_metadata.snapshot.v1')&&
    identical(as.character(unlist(metadata$cell_id,use.names=FALSE)),cells),'metadata cell order differs from matrix grant.')
  .gds_assert(length(metadata$fields)==length(wanted)&&
    identical(vapply(metadata$fields,`[[`,'','parameter'),c('group_field',if(!is.null(params$stratum_field))'stratum_field'))&&
    all(vapply(metadata$fields,function(x)identical(x$value_type,'categorical')&&x$storage_type%in%c('TEXT','INTEGER'),logical(1))),
    'group/stratum fields must be distinct lossless TEXT/INTEGER categorical labels; REAL metadata is rejected.')
  labels<-lapply(metadata$fields,function(field){
    .gds_assert(length(field$values)==length(cells),'metadata cardinality differs from selected cells.')
    vapply(field$values,function(x)if(is.null(x))NA_character_ else as.character(x)[[1L]],character(1))
  })
  group<-labels[[1L]];stratum<-if(length(labels)==2L)labels[[2L]] else rep(NA_character_,length(cells))
  missing<-is.na(group)|!nzchar(group)
  if(length(labels)==2L)missing<-missing|is.na(stratum)|!nzchar(stratum)
  .gds_assert(params$missing_label_policy=='drop'||!any(missing),'missing/empty group or stratum label; select missing_label_policy=drop explicitly.')
  .gds_assert(any(!missing),'no labelled selected cells remain.')
  # Integer tuple codes avoid delimiter collisions in arbitrary source labels.
  code<-paste(match(group,unique(group)),match(stratum,unique(stratum)),sep='/')
  levels<-unique(code[!missing]);first<-match(levels,code);ng<-length(levels)
  gi<-match(code,levels);gi[missing]<-NA_integer_;sizes<-tabulate(gi,nbins=ng)
  pairs<-params$pairs
  if(length(pairs)) {
    keys<-vapply(pairs,`[[`,'','key');a<-vapply(pairs,`[[`,'','feature_a');b<-vapply(pairs,`[[`,'','feature_b')
    .gds_assert(!anyDuplicated(keys)&&all(a%in%features)&&all(b%in%features)&&all(a!=b),
      'pair keys must be unique; pair features must be distinct and explicitly selected.')
  } else {keys<-a<-b<-character()}
  nf<-length(features);nr<-nf+length(pairs)
  .gds_assert(as.double(nr)*ng<=params$max_output_rows,'summary cardinality limit exceeded before matrix value reads.')
  ai<-c(seq_len(nf),match(a,features));bi<-c(rep(NA_integer_,nf),match(b,features))
  eligible<-detected<-marginal_a<-marginal_b<-matrix(0L,nr,ng)
  offset<-0L
  for(part in scworkbench::wb_partition_axis(cells,params$cell_chunk_size)) {
    view<-readers$matrix_chunks()
    .gds_assert(identical(as.character(view$cell_id),part)&&identical(as.character(view$feature_id),features),
      'bounded matrix read axes changed.')
    masks <- .detection_masks(as.matrix(view$values), params$detection_threshold)
    valid <- masks$valid
    positive <- masks$positive
    selected_groups<-gi[seq.int(offset+1L,offset+length(part))];offset<-offset+length(part)
    .gds_assert(params$nonfinite_policy=='omit'||all(valid[,!is.na(selected_groups),drop=FALSE]),
      'nonfinite measured values in labelled cells; select nonfinite_policy=omit explicitly.')
    for(g in unique(selected_groups[!is.na(selected_groups)])) {
      columns<-which(selected_groups==g)
      for(i in seq_len(nr)) {
        ok<-valid[ai[[i]],columns]
        if(!is.na(bi[[i]]))ok<-ok&valid[bi[[i]],columns]
        pa<-positive[ai[[i]],columns]&ok
        pb<-if(is.na(bi[[i]]))pa else positive[bi[[i]],columns]&ok
        eligible[i,g]<-eligible[i,g]+sum(ok);marginal_a[i,g]<-marginal_a[i,g]+sum(pa)
        marginal_b[i,g]<-marginal_b[i,g]+sum(pb);detected[i,g]<-detected[i,g]+sum(pa&pb)
      }
    }
  }
  rows<-lapply(seq_len(nr),function(i){
    n<-eligible[i,];both<-detected[i,];pair<-i>nf
    data.frame(summary_kind=if(pair)'pair'else'feature',summary_key=if(pair)keys[[i-nf]]else features[[i]],
      feature_a=features[[ai[[i]]]],feature_b=if(pair)features[[bi[[i]]]]else NA_character_,
      group_id=group[first],stratum_id=stratum[first],n_cells_group=as.integer(sizes),
      n_eligible=as.integer(n),n_missing=as.integer(sizes-n),detected_count=as.integer(both),
      detected_fraction=ifelse(n>0,both/n,NA_real_),detected_a=as.integer(marginal_a[i,]),
      detected_b=if(pair)as.integer(marginal_b[i,])else NA_integer_,
      n00=if(pair)as.integer(n-marginal_a[i,]-marginal_b[i,]+both)else NA_integer_,
      n01=if(pair)as.integer(marginal_b[i,]-both)else NA_integer_,
      n10=if(pair)as.integer(marginal_a[i,]-both)else NA_integer_,n11=if(pair)as.integer(both)else NA_integer_,
      status=ifelse(n>0,'ok','no_eligible_measurements'),stringsAsFactors=FALSE)
  })
  out<-do.call(rbind,rows);rownames(out)<-NULL
  writers$write_terminal_primitive('summaries',scworkbench::wb_prim_obs_table(out,
    table_type='grouped_detection_summary',entity_kind='feature_group_stratum',meta=list(
      detection='strict_value_greater_than_threshold',detection_threshold=params$detection_threshold,
      pair_denominator='both_features_finite_in_same_labelled_cells',single_denominator='feature_finite_in_labelled_cells',
      row_order='selected_features_then_explicit_pairs_then_first_group_stratum_tuple_occurrence',
      missing_label_policy=params$missing_label_policy,nonfinite_policy=params$nonfinite_policy,
      n_missing_label_cells=as.integer(sum(missing)),sparse_implicit_zeros='observed_measurements',
      absent_group_stratum_tuples='not_synthesized',empty_eligible_denominator='zero_counts_NA_fraction',
      group_field=params$group_field,stratum_field=params$stratum_field)))
  invisible(NULL)
}
