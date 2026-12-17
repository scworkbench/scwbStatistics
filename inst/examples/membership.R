library(scworkbench)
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
f <- .mcs_test_fixture()
comparison <- wb_session_run_op(wb_session_new(), f$bundle,
  "scwbstatistics::membership_contrast_summary", inputs = .mcs_test_args(f))
print(head(comparison$run$outputs$summaries$table))
.mcs_test_close(f, comparison$session)
