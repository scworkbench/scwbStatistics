.g5_fixture <- function() {
  a <- data.frame(group = c('g2','g1','g1','g1','g2','g2'), item = c('c','b','a','c','a','b'),
    v = c(2,2,1,3,-1,0), w = c(0,5,0,1,3,1),
    uv = rep('expression',6), uw = rep('score',6), n = 1:6, stringsAsFactors=FALSE)
  b <- data.frame(batch = a$group, observation = a$item,
    x = c(1,1,1,5,1,0), y = c(0,1,0,1,4,1),
    ux = rep('expression',6), uy = rep('score',6), m = 11:16, stringsAsFactors=FALSE)
  list(a=a,b=b[c(4,6,2,5,1,3),],params=list(a_keys=c('group','item'),
    b_keys=c('batch','observation'),a_values=c('v','w'),b_values=c('x','y'),
    compare_space='raw',group_keys='group',a_units=c('uv','uw'),b_units=c('ux','uy'),
    a_sizes='n',b_sizes='m'))
}

.g5_inputs <- function(f) c(list(a=wb_prim_obs_table(f$a,entity_kind='observation'),
  b=wb_prim_obs_table(f$b,entity_kind='observation')),f$params)

.g5_public <- function(b,f) wb_operation_pack_sdk_run(b,'scwbstatistics::keyed_numeric_compare',.g5_inputs(f))

.g5_ok <- function(r) {
  if(!r$ok)stop(conditionMessage(r$error))
  r$result$run$outputs
}

test_keyed_comparison_raw_hand_oracle_and_reordering <- function() {
  statistics_activate_pack(); b<-wb_init_bundle(tempfile('g5-raw-'));on.exit(wb_close_bundle(b))
  stopifnot(length(wb_cells(b))==0L)
  f<-.g5_fixture();r<-.g5_public(b,f);o<-.g5_ok(r);t<-o$comparison$table;s<-o$summary$table
  expected<-c(1,0,1,4,0,0,-2,0,-2,-1,0,0)
  stopifnot(identical(t$delta,expected),identical(t$squared_error,c(1,0,1,16,0,0,4,0,4,1,0,0)))
  # Explicit raw paired values, sizes and differing source column names.
  stopifnot(identical(t$a,c(2,0,2,5,1,0,3,1,-1,3,0,1)),
    identical(t$b,c(1,0,1,1,1,0,5,1,1,4,0,1)),
    identical(t$a_size__n,rep(1:6,each=2)),identical(t$b_size__m,rep(11:16,each=2)),
    identical(t$a_key__group,rep(f$a$group,each=2)),identical(t$b_key__batch,t$a_key__group),
    identical(t$unit,rep(c('expression','score'),6)),identical(t$compare_unit,t$unit),
    identical(s$group__group,rep(c('g2','g1'),each=2)),
    isTRUE(all.equal(s$mse,c(5/3,1/3,5/3,16/3),tolerance=1e-12)),
    isTRUE(all.equal(s$rmse,sqrt(c(5/3,1/3,5/3,16/3)),tolerance=1e-12)),
    isTRUE(all.equal(s$mean_delta,c(-1/3,-1/3,-1/3,4/3),tolerance=1e-12)),
    isTRUE(all.equal(s$mean_abs_delta,c(1,1/3,1,4/3),tolerance=1e-12)),
    isTRUE(all.equal(s$cosine,c(1/sqrt(10),13/sqrt(170),18/sqrt(378),6/sqrt(52)),tolerance=1e-12)),
    isTRUE(all.equal(s$raw_sign_agreement,c(2/3,1,1,1),tolerance=1e-12)),
    all(s$n_pairs==3L))
  wb_session_discard(r$result$session)
  f$b<-f$b[6:1,];r<-.g5_public(b,f);stopifnot(identical(o,.g5_ok(r)));wb_session_discard(r$result$session)
  f$a<-f$a[c(3,5,2,6,1,4),];r<-.g5_public(b,f);reordered<-.g5_ok(r)
  sort_table<-function(tab,keys)tab[do.call(order,c(unname(as.list(tab[keys])),list(method='radix'))),,drop=FALSE]
  old<-sort_table(t,c('a_key__group','a_key__item','a_value_column'))
  new<-sort_table(reordered$comparison$table,c('a_key__group','a_key__item','a_value_column'))
  for(column in setdiff(names(old),'pair_row'))stopifnot(identical(old[[column]],new[[column]]))
  old<-sort_table(s,c('group__group','a_value_column'));new<-sort_table(reordered$summary$table,c('group__group','a_value_column'))
  for(column in names(old))stopifnot(isTRUE(all.equal(old[[column]],new[[column]],tolerance=1e-12)))
  wb_session_discard(r$result$session);TRUE
}

test_keyed_comparison_rank_and_global_universe <- function() {
  statistics_activate_pack();b<-wb_init_bundle(tempfile('g5-rank-'));on.exit(wb_close_bundle(b))
  f<-.g5_fixture();f$params$compare_space<-'rank'
  r<-.g5_public(b,f);o<-.g5_ok(r)
  stopifnot(identical(o$comparison$table$delta,c(.5,0,.5,.5,-.5,0,0,-.5,-1.5,0,1,0)),
    isTRUE(all.equal(o$summary$table$mse,c(7/6,0,1/6,1/6),tolerance=1e-12)),
    all(o$comparison$table$compare_unit=='rank'),all(o$summary$table$compare_space=='rank'))
  wb_session_discard(r$result$session)
  f$params$group_keys<-NULL;r<-.g5_public(b,f);o<-.g5_ok(r)
  expected_a<-rank(f$a$v,ties.method='average');expected_b<-rank(c(1,1,1,5,1,0),ties.method='average')
  stopifnot(identical(o$comparison$table$a_cmp[seq(1,12,2)],expected_a),
    identical(o$comparison$table$b_cmp[seq(1,12,2)],expected_b),
    nrow(o$summary$table)==2L,all(o$summary$table$n_pairs==6L))
  wb_session_discard(r$result$session);TRUE
}

test_keyed_comparison_perfect_constant_zero_and_single_pair <- function() {
  statistics_activate_pack();b<-wb_init_bundle(tempfile('g5-controls-'));on.exit(wb_close_bundle(b))
  run<-function(x,y){f<-list(a=data.frame(id=seq_along(x),value=x),
    b=data.frame(key=seq_along(y),value=y),params=list(a_keys='id',b_keys='key',
      a_values='value',b_values='value',compare_space='raw'))
    r<-.g5_public(b,f);o<-.g5_ok(r);wb_session_discard(r$result$session);o}
  s<-run(c(-2,2),c(-2,2))$summary$table
  stopifnot(s$mse==0,s$rmse==0,abs(s$pearson-1)<1e-12,abs(s$cosine-1)<1e-12,s$n_pairs==2L)
  s<-run(c(2,2,2),c(1,1,1))$summary$table
  stopifnot(s$mse==1,s$rmse==1,is.na(s$pearson),s$pearson_status=='constant_values',abs(s$cosine-1)<1e-12)
  s<-run(c(0,0,0),c(1,-1,0))$summary$table
  stopifnot(abs(s$mse-2/3)<1e-12,is.na(s$pearson),is.na(s$cosine),s$cosine_status=='zero_norm')
  s<-run(c(0,0),c(0,0))$summary$table
  stopifnot(s$mse==0,s$rmse==0,is.na(s$cosine),is.na(s$pearson))
  s<-run(2,1)$summary$table
  stopifnot(s$mse==1,s$n_pairs==1L,is.na(s$pearson),s$pearson_status=='fewer_than_two_pairs',abs(s$cosine-1)<1e-12,is.na(s$unit))
  TRUE
}

test_keyed_comparison_collision_and_numeric_keys <- function() {
  statistics_activate_pack();b<-wb_init_bundle(tempfile('g5-keys-'));on.exit(wb_close_bundle(b))
  f<-list(a=data.frame(k1=c('x\ry','x'),k2=c('z','y\rz'),v=c(1,2)),
    b=data.frame(q1=c('x','x\ry'),q2=c('y\rz','z'),w=c(12,11)),
    params=list(a_keys=c('k1','k2'),b_keys=c('q1','q2'),a_values='v',b_values='w',compare_space='raw'))
  r<-.g5_public(b,f);o<-.g5_ok(r);stopifnot(identical(o$comparison$table$b,c(11,12)))
  wb_session_discard(r$result$session)
  f<-list(a=data.frame(k=c(2L,1L),v=c(5,0)),b=data.frame(q=c(1,2),w=c(1,3)),
    params=list(a_keys='k',b_keys='q',a_values='v',b_values='w',compare_space='raw'))
  r<-.g5_public(b,f);o<-.g5_ok(r);stopifnot(identical(o$comparison$table$delta,c(2,-1)))
  wb_session_discard(r$result$session);TRUE
}

test_keyed_comparison_negatives_are_atomic <- function() {
  statistics_activate_pack();b<-wb_init_bundle(tempfile('g5-negative-'));on.exit(wb_close_bundle(b))
  base<-.g5_fixture();cases<-list();patterns<-list()
  add<-function(name,pattern,mutate){cases[[name]]<<-mutate(base);patterns[[name]]<<-pattern}
  add('duplicate_a','duplicate composite',function(f){f$a<-rbind(f$a,f$a[1,]);f})
  add('duplicate_b','duplicate composite',function(f){f$b<-rbind(f$b,f$b[1,]);f})
  add('absent_row','unmatched rows',function(f){f$b<-f$b[-1,];f})
  add('absent_key','unmatched rows',function(f){f$b$observation[1]<-'absent';f})
  add('key_type','key types',function(f){f$b$batch<-seq_len(nrow(f$b));f})
  add('missing_key','without missing',function(f){f$a$item[1]<-NA_character_;f})
  add('empty_key','nonempty',function(f){f$b$observation[1]<-'';f})
  add('nonfinite_key','finite',function(f){f$a$item<-as.numeric(1:6);f$a$item[1]<-Inf;f})
  add('nonnumeric_a','numeric columns',function(f){f$a$v<-as.character(f$a$v);f})
  add('nonnumeric_b','numeric columns',function(f){f$b$x<-as.character(f$b$x);f})
  add('infinite_value','finite',function(f){f$a$v[1]<-Inf;f})
  add('missing_value','finite',function(f){f$b$x[1]<-NA_real_;f})
  add('nan_value','finite',function(f){f$a$w[1]<-NaN;f})
  add('negative_size','sizes must be nonnegative',function(f){f$a$n[1]<- -1L;f})
  add('nonfinite_size','finite',function(f){f$b$m<-as.numeric(f$b$m);f$b$m[1]<-Inf;f})
  add('unit_mismatch','paired units',function(f){f$a$uv[1]<-'different';f})
  add('mixed_summary_units','paired units',function(f){f$a$uv[1]<-'other';f$b$ux[5]<-'other';f})
  add('unit_missing','unit labels',function(f){f$b$uy[1]<-NA_character_;f})
  add('one_sided_units','both be omitted',function(f){f$params$b_units<-NULL;f})
  add('unit_count','every value pair',function(f){f$params$a_units<-'uv';f})
  add('value_count','a_values and b_values',function(f){f$params$b_values<-'x';f})
  add('invalid_group','group_keys',function(f){f$params$group_keys<-'v';f})
  add('role_overlap','roles must not overlap',function(f){f$params$a_sizes<-'v';f})
  add('absent_column','absent declared',function(f){f$params$a_values<-c('absent','w');f})
  add('empty_a','must be nonempty',function(f){f$a<-f$a[FALSE,];f})
  add('empty_b','must be nonempty',function(f){f$b<-f$b[FALSE,];f})
  add('difference_overflow','overflowed',function(f){f$a$v[1]<-.Machine$double.xmax;f$b$x[]<--.Machine$double.xmax;f})
  add('square_overflow','overflowed',function(f){f$a$v[1]<-1e200;f})
  add('space_required','compare_space',function(f){f$params$compare_space<-NULL;f})
  for(name in names(cases)){
    r<-.g5_public(b,cases[[name]])
    stopifnot(!r$ok,r$unchanged)
    message<-conditionMessage(r$error)
    if(!grepl(patterns[[name]],message,fixed=TRUE))stop(name,': unexpected rejection: ',message)
    cat('PASS_G5_NEGATIVE ',name,': ',message,'\n',sep='')
  }
  r<-.g5_public(b,base);.g5_ok(r);wb_session_discard(r$result$session);TRUE
}
