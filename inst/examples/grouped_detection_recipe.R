# Generic preparation/selection recipe. Not run during pack activation.
# Preparation is external to the statistics operation and writes metadata only
# when the caller explicitly invokes this helper on an authorized bundle.
prepare_depth_strata <- function(bundle, depth_field, breaks, labels,
                                 stratum_field='depth_stratum') {
  cells<-scworkbench::wb_cells(bundle,cell_set='all')
  meta<-scworkbench::wb_meta(bundle,cells=cells,cols=c('core:cell_id',depth_field))
  stopifnot(ncol(meta)==2L,is.numeric(meta[[2L]]),!anyDuplicated(breaks),
    length(labels)==length(breaks)-1L,all(diff(breaks)>0))
  stratum<-as.character(cut(meta[[2L]],breaks=breaks,labels=labels,
    include.lowest=TRUE,right=TRUE))
  frame<-data.frame(cell_id=cells,stringsAsFactors=FALSE);frame[[stratum_field]]<-stratum
  scworkbench::wb_attach_metadata(bundle,frame,source='explicit_external_depth_strata_recipe')
  invisible(stratum_field)
}

# Depth strata must already be categorical TEXT/INTEGER metadata. An existing
# field can be supplied directly; binning definitions are never inferred.
run_grouped_detection_recipe <- function(bundle,matrix_id,features,group_field,
                                        stratum_field=NULL,pairs=NULL,
                                        cell_set='all') {
  scworkbench::wb_operation_pack_load('scwbStatistics')
  scworkbench::wb_session_run_op(scworkbench::wb_session_new(),bundle,
    'scwbstatistics::grouped_detection_summary',inputs=list(
      matrix=matrix_id,features=features,group_field=group_field,
      stratum_field=stratum_field,pairs=pairs,cell_set=cell_set,min_cells=1L))
  # Keep the returned session; promote explicitly, or discard it after inspection.
}

# Example tumor subsets using existing selectors on integer counts. min=1 means
# strict count>0 here. Change column/value/feature IDs to the admitted dataset.
# These selectors return IDs with recipes; they do not compute new statistics.
tumor_detection_subsets <- function(bundle,matrix_id,tumor_field,tumor_values,
                                    feature_a,feature_b) {
  tumor<-scworkbench::wb_sel_meta(scworkbench::wb_sel_all(bundle,'all'),
    col=tumor_field,values=tumor_values)
  a<-scworkbench::wb_sel_expr(tumor,matrix_id,feature_a,min=1)
  b<-scworkbench::wb_sel_expr(tumor,matrix_id,feature_b,min=1)
  both<-scworkbench::wb_sel_and(a,b)
  list(tumor=tumor,feature_a_positive=a,feature_b_positive=b,both_positive=both)
  # Optional external retention: wb_cell_set_derive(bundle,'tumor_both',both).
  # Pass one returned vector as cell_ids, or a retained set as cell_set.
}
