.run_keyed_project <- function(readers,writers,params,context) {
  source<-.gr_table(readers$source(),'keyed_project source')
  map<-.gr_table(readers$map(),'keyed_project map')
  sk<-.chars(params$source_keys);mk<-.chars(params$map_keys)
  cols<-.chars(params$source_columns);names_out<-.chars(params$output_columns)
  .gr_columns(source,sk,'source_keys');.gr_columns(map,mk,'map_keys');.gr_columns(source,cols,'source_columns')
  .assert(length(sk)==length(mk),'keyed_project: source_keys/map_keys must correspond one-for-one.')
  .assert(length(cols)==length(names_out) && !anyDuplicated(names_out) && all(nzchar(names_out)) &&
    !length(intersect(names_out,names(map))), 'keyed_project: output names must be distinct, nonempty and not collide with map columns.')
  .assert(!any(.gr_missing_keys(source,sk)) && !any(.gr_missing_keys(map,mk)),
    'keyed_project: keys must be nonmissing and nonempty.')
  for(j in seq_along(sk)) .assert(identical(typeof(source[[sk[[j]]]]),typeof(map[[mk[[j]]]])),
    'keyed_project: corresponding key types must be identical; no implicit coercion.')
  .assert(!anyDuplicated(source[sk]),'keyed_project: duplicate composite source keys are rejected.')
  # Direct typed key columns, never pasted delimiter encodings or cartesian joins.
  source_key<-source[sk];map_key<-map[mk];names(map_key)<-sk
  combined<-rbind(source_key,map_key);nsource<-nrow(source)
  matching<-rep(NA_integer_,nrow(map))
  if(nrow(combined))for(indices in .g5_groups(combined,sk)){
    from<-indices[indices<=nsource];to<-indices[indices>nsource]-nsource
    if(length(from))matching[to]<-from[[1L]]
  }
  unmatched<-is.na(matching)
  .assert(params$unmatched_policy=='keep'||!any(unmatched),
    'keyed_project: unmatched map keys; select unmatched_policy=keep explicitly to retain typed missing projections.')
  out<-map
  for(j in seq_along(cols))out[[names_out[[j]]]]<-source[[cols[[j]]]][matching]
  rownames(out)<-NULL
  writers$write_terminal_primitive('projected',scworkbench::wb_prim_obs_table(out,
    table_type='keyed_project',entity_kind='mapped_observation',meta=list(
      source_keys=sk,map_keys=mk,source_columns=cols,output_columns=names_out,
      row_order='map_input',source_key_policy='unique_composite',map_key_policy='repeats_allowed',
      key_type_policy='exact_plain_scalar_type',unmatched_policy=params$unmatched_policy,
      n_source_rows=nsource,n_map_rows=nrow(map),n_unmatched=sum(unmatched))))
  invisible(NULL)
}
