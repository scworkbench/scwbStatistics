.emit<-function(readers,writers,params,context){
 for(n in c('reference','query')){
  x<-readers[[paste0(n,'_matrix')]]()
  writers$write_terminal_primitive(paste0(n,'_signal'),scworkbench::wb_prim_cell_vector_family(x$feature_id,x$cell_id,as.matrix(x$values),row_order='key_major'))
 }
}
register_operation_pack<-function()scworkbench::wb_operation_pack_register(system.file('scworkbench','operation-pack.json',package='scwbMembershipSourceTest'),list(`membershipsourcetest::emit`=.emit))
