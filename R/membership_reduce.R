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

.mcs_local <- function(source,groups,query_chunk_size,threshold) {
  nf<-nrow(source$values);nq<-length(groups)
  create<-function()matrix(NA_real_,nf,nq)
  average<-median<-detection<-create();valid<-present<-matrix(0,nf,nq)
  degree<-lengths(groups)
  # Within each degree bucket a single compiled column reducer handles every
  # feature/query pair. No scalar R statistic call per local neighborhood.
  for(part in scworkbench::wb_partition_axis(as.character(seq_len(nq)),query_chunk_size)) {
    ids<-as.integer(part)
    for(bucket in split(ids,degree[ids])) {
      k<-degree[bucket[[1L]]];if(!k)next
      index<-unlist(groups[bucket],use.names=FALSE)
      arrange<-function(x)matrix(aperm(array(x[,index,drop=FALSE],c(nf,k,length(bucket))),c(2L,1L,3L)),k)
      x<-arrange(source$values);p<-arrange(source$present)
      n<-colSums(!is.na(x));mu<-colMeans(x,na.rm=TRUE)
      med<-matrixStats::colMedians(x,na.rm=TRUE,useNames=FALSE)
      detected<-colSums(x>threshold,na.rm=TRUE)/n
      mu[n==0]<-med[n==0]<-detected[n==0]<-NA_real_
      average[,bucket]<-mu;median[,bucket]<-med;detection[,bucket]<-detected
      valid[,bucket]<-n;present[,bucket]<-colSums(p)
    }
  }
  list(mean=average,median=median,detection=detection,n_valid=valid,n_present=present)
}

.mcs_type7 <- function(x) {
  probs<-c(.25,.5,.75);out<-matrix(NA_real_,nrow(x),3L)
  if(!ncol(x))return(out)
  if(anyNA(x)) {
    # At most feature-tile x cohort calls, never one call per neighborhood.
    for(i in seq_len(nrow(x)))if(any(!is.na(x[i,])))
      out[i,]<-stats::quantile(x[i,],probs=probs,type=7,names=FALSE,na.rm=TRUE)
    return(out)
  }
  index<-1+(ncol(x)-1)*probs;lo<-floor(index);hi<-ceiling(index)
  ranks<-unique(c(lo,hi));ordered<-lapply(ranks,function(rank)
    matrixStats::rowOrderStats(x,which=as.integer(rank),useNames=FALSE))
  for(j in seq_along(probs)) {
    a<-ordered[[match(lo[j],ranks)]];b<-ordered[[match(hi[j],ranks)]];w<-index[j]-lo[j]
    out[,j]<-if(w==0)a else (1-w)*a+w*b
  }
  out
}

.mcs_cohort <- function(keys,cohort,indices,query,local,degree_requested,params) {
  y<-query$values[,indices,drop=FALSE]
  baseline<-local[[params$baseline]][,indices,drop=FALSE]
  delta<-y-baseline
  .mcs_assert(all(is.na(delta)|is.finite(delta)),'finite paired subtraction overflowed.')
  valid<-!is.na(y)&!is.na(baseline)
  .mcs_assert(params$empty_query_policy=='drop'||all(valid),'empty reference or invalid query-self pair; select empty_query_policy=drop explicitly.')
  delta[!valid]<-NA_real_;n<-rowSums(valid)
  average<-function(x){x[!valid]<-NA_real_;v<-rowMeans(x,na.rm=TRUE);v[n==0]<-NA_real_;v}
  fraction<-function(x){v<-rowSums(x&valid,na.rm=TRUE)/n;v[n==0]<-NA_real_;v}
  quantiles<-.mcs_type7(delta)
  detected_query<-y>params$detection_threshold
  detected_reference<-local$detection[,indices,drop=FALSE]
  out<-data.frame(signal_id=keys,cohort_id=cohort,measurement_unit=params$query_unit,
    n_queries_requested=length(indices),n_queries_used=as.integer(n),n_queries_dropped=as.integer(length(indices)-n),
    n_reference_memberships_requested=sum(degree_requested[indices]),
    n_reference_measurements_present=rowSums(local$n_present[,indices,drop=FALSE]),
    n_reference_measurements_finite=rowSums(local$n_valid[,indices,drop=FALSE]),
    n_reference_measurements_missing=sum(degree_requested[indices])-rowSums(local$n_present[,indices,drop=FALSE]),
    n_reference_measurements_nonfinite=rowSums(local$n_present[,indices,drop=FALSE]-local$n_valid[,indices,drop=FALSE]),
    n_reference_measurements_used=rowSums(local$n_valid[,indices,drop=FALSE]*valid),
    mean_query_value=average(y),mean_reference_mean=average(local$mean[,indices,drop=FALSE]),
    mean_reference_median=average(local$median[,indices,drop=FALSE]),mean_reference_baseline=average(baseline),
    mean_paired_delta=average(delta),q25_paired_delta=quantiles[,1],median_paired_delta=quantiles[,2],
    q75_paired_delta=quantiles[,3],iqr_paired_delta=quantiles[,3]-quantiles[,1],
    fraction_positive=fraction(delta>params$direction_tolerance),
    fraction_negative=fraction(delta< -params$direction_tolerance),
    fraction_tied=fraction(abs(delta)<=params$direction_tolerance),
    mean_query_detection=average(detected_query),mean_reference_detection=average(detected_reference),
    mean_detection_delta=average(detected_query-detected_reference),
    status=ifelse(n>0,'ok','no_valid_queries'),stringsAsFactors=FALSE)
  numbers<-out[vapply(out,is.numeric,logical(1))]
  .mcs_assert(all(vapply(numbers,function(x)all(is.na(x)|is.finite(x)),logical(1))),'cohort arithmetic overflowed.')
  out
}
