# Shared plain-table validation, with no change to existing keyed operations.
.gr_table <- function(value,label) {
  .assert(inherits(value,'wb_primitive') && identical(value$kind,'obs_table') && is.data.frame(value$table),
    paste0(label,': expected obs_table.'))
  tab<-value$table
  .assert(length(names(tab))>0L && !anyNA(names(tab)) && all(nzchar(names(tab))) && !anyDuplicated(names(tab)),
    paste0(label,': column names must be distinct and nonempty.'))
  .assert(all(vapply(tab,function(x)is.null(attributes(x)) && typeof(x)%in%c('integer','double','logical','character'),logical(1))),
    paste0(label,': ordinary scalar columns are required.'))
  tab
}
.gr_columns <- function(tab,cols,label) {
  .assert(length(cols)>0L && !anyDuplicated(cols) && all(cols%in%names(tab)),paste0(label,': columns must be distinct, existing and nonempty.'))
}
.gr_missing_keys <- function(tab,keys) {
  missing<-rep(FALSE,nrow(tab))
  for(k in keys){x<-tab[[k]];missing<-missing|is.na(x)
    if(is.character(x))missing<-missing|!nzchar(x)
    if(is.numeric(x)) .assert(all(is.na(x)|is.finite(x)),'Infinite numeric group/key values are rejected.')
  }
  missing
}
.run_table_group_reduce <- function(readers,writers,params,context) {
  tab<-.gr_table(readers$table(),'table_group_reduce')
  keys<-.chars(params$group_columns);values<-.chars(params$value_columns)
  .gr_columns(tab,keys,'group_columns');.gr_columns(tab,values,'value_columns')
  reserved<-c('value_column','score_mean','n_rows_group','n_valid','n_dropped')
  .assert(!length(intersect(keys,c(values,reserved))), 'table_group_reduce: grouping columns collide with value roles or reserved output names.')
  .assert(all(vapply(tab[values],function(x)typeof(x)%in%c('integer','double'),logical(1))),
    'table_group_reduce: value columns must be ordinary integer/double vectors.')
  missing<-.gr_missing_keys(tab,keys)
  .assert(params$missing_group_policy=='drop'||!any(missing),
    'table_group_reduce: missing/empty group keys; select missing_group_policy=drop explicitly.')
  tab<-tab[!missing,,drop=FALSE]
  groups<-if(nrow(tab)) .g5_groups(tab,keys) else list()
  pieces<-lapply(groups,function(indices){
    out<-tab[rep(indices[[1L]],length(values)),keys,drop=FALSE]
    averages<-numeric(length(values));valid_counts<-integer(length(values))
    for(j in seq_along(values)){
      x<-tab[[values[[j]]]][indices];valid<-is.finite(x)
      .assert(params$nonfinite_policy=='omit'||all(valid),
        'table_group_reduce: nonfinite value; select nonfinite_policy=omit explicitly.')
      used<-sum(valid);average<-if(used)mean(x[valid])else NA_real_
      .assert(!used||is.finite(average),'table_group_reduce: finite-value mean overflowed.')
      averages[[j]]<-average;valid_counts[[j]]<-used
    }
    out$value_column<-values;out$score_mean<-averages;out$n_rows_group<-rep.int(length(indices),length(values))
    out$n_valid<-valid_counts;out$n_dropped<-out$n_rows_group-out$n_valid;out
  })
  if(length(pieces))out<-do.call(rbind,pieces)else{
    out<-tab[0,keys,drop=FALSE];out$value_column<-character();out$score_mean<-numeric()
    out$n_rows_group<-integer();out$n_valid<-integer();out$n_dropped<-integer()
  }
  rownames(out)<-NULL
  writers$write_terminal_primitive('summaries',scworkbench::wb_prim_obs_table(out,
    table_type='table_group_reduce',entity_kind='observation_group_value',meta=list(
      reduction='unweighted_arithmetic_mean',row_order='first_group_occurrence_then_value_columns',
      repeated_observations='included',missing_group_policy=params$missing_group_policy,
      nonfinite_policy=params$nonfinite_policy,n_missing_group_rows=sum(missing),
      denominator='per_group_value_finite_observations')))
  invisible(NULL)
}
