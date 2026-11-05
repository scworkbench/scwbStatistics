.kp_run <- function(f,source,map,sk='id',mk='ref',cols='v',out='projected_value',...){
 statistics_execute(f,'keyed_project',list(source=wb_prim_obs_table(source),map=wb_prim_obs_table(map)),
  c(list(source_keys=sk,map_keys=mk,source_columns=cols,output_columns=out),list(...)))$outputs$projected$table
}
test_keyed_project_map_order_composite_types_contract <- function(){
 statistics_activate_pack();f<-list(bundle=wb_init_bundle(tempfile('key-project-')));on.exit(wb_close_bundle(f$bundle))
 source<-data.frame(k1=c('a|b','a'),k2=c('c','b|c'),v=c(10,20),n=c(1L,2L),flag=c(TRUE,FALSE),text=c('雪',NA_character_))
 map<-data.frame(row=c(3L,1L,2L),m1=c('a','a|b','a'),m2=c('b|c','c','b|c'))
 out<-.kp_run(f,source,map,c('k1','k2'),c('m1','m2'),c('v','n','flag','text'),c('number','integer','logical','label'))
 stopifnot(identical(out$row,map$row),identical(out$number,c(20,10,20)),
   identical(out$integer,c(2L,1L,2L)),identical(out$logical,c(FALSE,TRUE,FALSE)),identical(out$label,c(NA_character_,'雪',NA_character_)),nrow(out)==3L)
 empty<-.kp_run(f,data.frame(id=c('a','b'),v=c(10,20)),data.frame(ref=character()))
 stopifnot(nrow(empty)==0L,is.double(empty$projected_value),is.character(empty$ref))
 TRUE
}
test_keyed_project_unmatched_conflicts_empty_signedzero_contract <- function(){
 statistics_activate_pack();f<-list(bundle=wb_init_bundle(tempfile('key-project-edge-')));on.exit(wb_close_bundle(f$bundle))
 source<-data.frame(id=c('a','b'),v=c(10,20),n=c(1L,2L));map<-data.frame(ref=c('b','c','a'))
 stopifnot(inherits(try(.kp_run(f,source,map),silent=TRUE),'try-error'))
 keep<-.kp_run(f,source,map,cols=c('v','n'),out=c('v','n'),unmatched_policy='keep')
 stopifnot(identical(keep$v,c(20,NA_real_,10)),identical(keep$n,c(2L,NA_integer_,1L)),identical(keep$ref,map$ref))
 blank<-.kp_run(f,source[0,],map,unmatched_policy='keep');stopifnot(all(is.na(blank$projected_value)),is.double(blank$projected_value))
 stopifnot(inherits(try(.kp_run(f,rbind(source,source[1,,drop=FALSE]),map,unmatched_policy='keep'),silent=TRUE),'try-error'))
 stopifnot(inherits(try(.kp_run(f,source,map,out='ref',unmatched_policy='keep'),silent=TRUE),'try-error'))
 stopifnot(inherits(try(.kp_run(f,data.frame(id=1L,v=2),data.frame(ref=1)),silent=TRUE),'try-error'))
 stopifnot(inherits(try(.kp_run(f,source,data.frame(ref=NA_character_),unmatched_policy='keep'),silent=TRUE),'try-error'))
 bytes<-raw(8L);bytes[[if(.Platform$endian=='little')8L else 1L]]<-as.raw(128L)
 zero<-readBin(bytes,double(),1L,size=8L)
 z<-.kp_run(f,data.frame(id=c('a','b'),v=c(zero,Inf)),data.frame(ref=c('b','a','a')))
 stopifnot(is.infinite(z$projected_value[[1L]]),identical(writeBin(z$projected_value[[2L]],raw(),8L),bytes),
   identical(writeBin(z$projected_value[[3L]],raw(),8L),bytes))
 TRUE
}
