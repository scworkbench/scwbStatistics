.tgr_fixture <- function(){statistics_activate_pack();list(bundle=wb_init_bundle(tempfile('table-group-')))}
.tgr_run <- function(f,table,groups='g',values=c('v','w'),...){
 statistics_execute(f,'table_group_reduce',list(table=wb_prim_obs_table(table)),
   c(list(group_columns=groups,value_columns=values),list(...)))$outputs$summaries$table
}
test_table_group_reduce_order_values_duplicates_contract <- function(){
 f<-.tgr_fixture();on.exit(wb_close_bundle(f$bundle))
 tab<-data.frame(g=c('B','A','B','A'),v=c(0,2,4,6),w=c(2,0,0,8))
 out<-.tgr_run(f,tab)
 stopifnot(identical(out$g,c('B','B','A','A')),identical(out$value_column,c('v','w','v','w')),
   identical(out$score_mean,c(2,1,4,4)),all(out$n_rows_group==2L),all(out$n_valid==2L),all(out$n_dropped==0L))
 duplicate<-.tgr_run(f,rbind(tab,tab[1,,drop=FALSE]))
 stopifnot(isTRUE(all.equal(duplicate$score_mean,c(4/3,4/3,4,4),tolerance=1e-15)),
   identical(as.integer(duplicate$n_rows_group),c(3L,3L,2L,2L)))
 comp<-tab;comp$rep<-c(2L,1L,2L,1L)
 out2<-.tgr_run(f,comp,c('g','rep'),'v')
 stopifnot(identical(out2$rep,c(2L,1L)),identical(out2$score_mean,c(2,4)))
 empty<-.tgr_run(f,tab[0,]);stopifnot(nrow(empty)==0L,is.character(empty$g),is.double(empty$score_mean),is.integer(empty$n_valid))
 single<-.tgr_run(f,tab[1,,drop=FALSE]);stopifnot(identical(single$score_mean,c(0,2)),all(single$n_valid==1L))
 TRUE
}
test_table_group_reduce_missing_keys_counts_collisions_contract <- function(){
 f<-.tgr_fixture();on.exit(wb_close_bundle(f$bundle))
 tab<-data.frame(g=c('B','B','A'),v=c(0,NA,Inf),w=c(NA_real_,NA_real_,2))
 stopifnot(inherits(try(.tgr_run(f,tab),silent=TRUE),'try-error'))
 out<-.tgr_run(f,tab,nonfinite_policy='omit')
 stopifnot(identical(out$score_mean,c(0,NA_real_,NA_real_,2)),
   identical(as.integer(out$n_valid),c(1L,0L,0L,1L)),identical(as.integer(out$n_rows_group),c(2L,2L,1L,1L)))
 missing<-data.frame(g=c('B',NA_character_),v=c(1,Inf),w=c(2,Inf))
 stopifnot(inherits(try(.tgr_run(f,missing),silent=TRUE),'try-error'))
 drop<-.tgr_run(f,missing,missing_group_policy='drop');stopifnot(identical(drop$score_mean,c(1,2)))
 badkey<-data.frame(g=c(1,Inf),v=c(1,2),w=c(3,4))
 stopifnot(inherits(try(.tgr_run(f,badkey,missing_group_policy='drop',nonfinite_policy='omit'),silent=TRUE),'try-error'))
 reserved<-data.frame(value_column='a',v=1,w=2)
 stopifnot(inherits(try(.tgr_run(f,reserved,'value_column'),silent=TRUE),'try-error'))
 stopifnot(inherits(try(.tgr_run(f,data.frame(g='a',v=TRUE,w=2)),silent=TRUE),'try-error'))
 TRUE
}
