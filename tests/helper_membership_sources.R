.mcs_source_library <- local({cached<-NULL;function(){
 if(!is.null(cached))return(cached)
 root<-Sys.getenv('SCWB_STATISTICS_SOURCE_ROOT',unset='.');lib<-tempfile();dir.create(lib);log<-tempfile()
 stopifnot(system2(file.path(R.home('bin'),'R'),c('CMD','INSTALL',paste0('--library=',lib),file.path(root,'tests/fixtures/membership-sources')),stdout=log,stderr=log)==0L)
 cached<<-lib;lib
}})
