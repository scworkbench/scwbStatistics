test_membership_compiled_numeric_contract <- function(){
set.seed(17112026)
for(iter in 1:80){
 nf<-sample(1:5,1);nr<-sample(1:9,1);nq<-sample(1:9,1)
 x<-matrix(sample(c(-3:5,NA_real_),nf*nr,replace=TRUE),nf,nr);present<-matrix(sample(c(TRUE,TRUE,TRUE,FALSE),nf*nr,replace=TRUE),nf,nr);x[!present]<-NA_real_
 groups<-lapply(seq_len(nq),function(i)sample.int(nr,sample(0:nr,1)));y<-matrix(sample(c(-3:5,NA_real_),nf*nq,replace=TRUE),nf,nq)
 z<-scwbStatistics:::.mcs_local(list(values=x,present=present),groups,sample(1:nq,1),0)
 for(i in seq_len(nf))for(q in seq_len(nq)){
  v<-x[i,groups[[q]]];v<-v[is.finite(v)]
  stopifnot(z$n_valid[i,q]==length(v),z$n_present[i,q]==sum(present[i,groups[[q]]]))
  for(n in c('mean','median','detection')){want<-if(!length(v))NA_real_ else switch(n,mean=mean(v),median=stats::median(v),detection=mean(v>0));stopifnot(isTRUE(all.equal(z[[n]][i,q],want,tolerance=1e-12)))}
 }
 for(baseline in c('mean','median')){
  p<-list(baseline=baseline,query_unit='test',empty_query_policy='drop',detection_threshold=0,direction_tolerance=.5)
  got<-scwbStatistics:::.mcs_cohort(paste0('s',seq_len(nf)),'C',seq_len(nq),list(values=y),z,lengths(groups),p)
  for(i in seq_len(nf)){
   base<-vapply(groups,function(g){v<-x[i,g];v<-v[is.finite(v)];if(!length(v))NA_real_ else if(baseline=='mean')mean(v)else median(v)},0)
   ok<-is.finite(y[i,])&is.finite(base);delta<-(y[i,]-base)[ok];qs<-if(length(delta))quantile(delta,c(.25,.5,.75),type=7,names=FALSE)else rep(NA_real_,3)
   want<-c(if(length(delta))mean(delta)else NA_real_,qs,qs[3]-qs[1]);actual<-unname(unlist(got[i,c('mean_paired_delta','q25_paired_delta','median_paired_delta','q75_paired_delta','iqr_paired_delta')]))
   stopifnot(isTRUE(all.equal(actual,want,tolerance=1e-12)),got$n_queries_used[i]==sum(ok))
  }
 }
}

 # Match the frozen column reducer; scalar mean applies a different correction.
 x<-matrix(c(1e16,1,-1e16),1L);z<-scwbStatistics:::.mcs_local(list(values=x,present=matrix(TRUE,1L,3L)),list(1:3),1L,0)
 stopifnot(isTRUE(all.equal(z$mean[1,1],colMeans(matrix(x,3L))[[1L]],tolerance=1e-15)))
 x<-matrix(rep(1e308,2L),1L);z<-scwbStatistics:::.mcs_local(list(values=x,present=matrix(TRUE,1L,2L)),list(1:2),1L,0)
 stopifnot(z$mean[1,1]==1e308,z$median[1,1]==1e308)
 for(g in list(0L,NA_integer_,3L))stopifnot(inherits(tryCatch(scwbStatistics:::.mcs_local(
   list(values=x,present=matrix(TRUE,1L,2L)),list(g),1L,0),error=identity),'error'))
 TRUE
}
