# Bounded common numeric kernel. No bundle/storage paths or biological labels.
.mcs_assert <- function(ok,message) {
  if(!isTRUE(ok))stop(paste0('membership_contrast_summary: ',message),call.=FALSE)
}
.mcs_ids <- function(x,label) {
  .mcs_assert(is.character(x)&&!is.object(x)&&!anyNA(x)&&all(nzchar(x)),paste0(label,' must be plain nonempty character IDs.'))
  x
}
.mcs_read <- function(reader,grant,keys,cells,kind,width,params) {
  values<-matrix(NA_real_,length(keys),length(cells),dimnames=list(keys,cells))
  present<-matrix(FALSE,length(keys),length(cells))
  for(part in scworkbench::wb_partition_axis(cells,width)) {
    columns<-match(part,cells)
    if(kind=='matrix') {
      x<-reader(features=keys,cells=part)
      .mcs_assert(identical(x$feature_id,keys)&&identical(x$cell_id,part),'matrix read axes changed.')
      values[,columns]<-as.matrix(x$values);present[,columns]<-TRUE
    } else {
      x<-reader(keys=keys,cells=part)
      .mcs_assert(x$kind=='cell_vector_family'&&identical(x$value_type,'continuous')&&all(x$key%in%keys)&&all(x$cell_id%in%part), 'family slice axes changed.')
      i<-match(x$key,keys);j<-match(x$cell_id,cells)
      .mcs_assert(!anyDuplicated(data.frame(i=i,j=j)),'duplicate family tuples.')
      values[cbind(i,j)]<-x$value;present[cbind(i,j)]<-TRUE
    }
  }
  .mcs_assert(params$missing_member_policy=='drop'||all(present),'missing signal/cell measurements; absent tuples are not zeros.')
  .mcs_assert(params$nonfinite_policy=='omit'||all(is.finite(values[present])),'nonfinite measured values.')
  values[!is.finite(values)]<-NA_real_
  list(values=values,present=present)
}

.mcs_double_matrix <- function(x) {
  if(typeof(x)!='double')storage.mode(x)<-'double'
  x
}
.mcs_local <- function(source,groups,query_chunk_size,threshold) {
  .Call(C_scwbstats_membership_local,.mcs_double_matrix(source$values),source$present,
    groups,as.double(threshold),as.integer(query_chunk_size))
}

.mcs_cohort <- function(keys,cohort,indices,query,local,degree_requested,params) {
  fields<-c('mean','median','detection','n_valid','n_present')
  z<-.Call(C_scwbstats_membership_cohort,.mcs_double_matrix(query$values),
    lapply(local[fields],.mcs_double_matrix),as.integer(indices),
    if(params$baseline=='mean')0L else 1L,as.double(params$detection_threshold),
    as.double(params$direction_tolerance),params$empty_query_policy=='drop')
  n<-as.integer(z$n_queries_used);requested<-sum(degree_requested[indices])
  out<-data.frame(signal_id=keys,cohort_id=cohort,measurement_unit=params$query_unit,
    n_queries_requested=length(indices),n_queries_used=n,n_queries_dropped=as.integer(length(indices)-n),
    n_reference_memberships_requested=requested,
    n_reference_measurements_present=z$n_reference_measurements_present,
    n_reference_measurements_finite=z$n_reference_measurements_finite,
    n_reference_measurements_missing=requested-z$n_reference_measurements_present,
    n_reference_measurements_nonfinite=z$n_reference_measurements_present-z$n_reference_measurements_finite,
    n_reference_measurements_used=z$n_reference_measurements_used,
    mean_query_value=z$mean_query_value,mean_reference_mean=z$mean_reference_mean,
    mean_reference_median=z$mean_reference_median,mean_reference_baseline=z$mean_reference_baseline,
    mean_paired_delta=z$mean_paired_delta,q25_paired_delta=z$q25_paired_delta,
    median_paired_delta=z$median_paired_delta,q75_paired_delta=z$q75_paired_delta,iqr_paired_delta=z$iqr_paired_delta,
    fraction_positive=z$fraction_positive,fraction_negative=z$fraction_negative,fraction_tied=z$fraction_tied,
    mean_query_detection=z$mean_query_detection,mean_reference_detection=z$mean_reference_detection,
    mean_detection_delta=z$mean_detection_delta,status=ifelse(n>0,'ok','no_valid_queries'),stringsAsFactors=FALSE)
  numbers<-out[vapply(out,is.numeric,logical(1))]
  .mcs_assert(all(vapply(numbers,function(x)all(is.na(x)|is.finite(x)),logical(1))),'cohort arithmetic overflowed.')
  out
}
