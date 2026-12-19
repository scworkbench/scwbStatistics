idmap_fixture <- function() list(
  records=data.frame(node_id=c("b", "a", "x", NA, "c", "a")),
  mapping=data.frame(from=c("a", "b", "a", "a", "c", NA, "z"),
    to=c("A", "B", "A2", "A", "B", "invalid", NA)),
  params=list(record_key="node_id", source_key="from", target_key="to",
    source_namespace="source", target_namespace="target",
    memory_bytes=536870912, max_output_rows=1000000L))

test_keyed_identifier_map_science <- function() {
  f <- idmap_fixture()
  map <- getFromNamespace(".identifier_map", "scwbStatistics")
  x <- map(f$records, f$mapping, f$params)
  no_budget <- f$params
  no_budget$memory_bytes <- NULL
  stopifnot(identical(x, map(f$records, f$mapping, no_budget)))
  manifest <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json", package="scwbStatistics"))
  op <- Filter(function(o) o$name == "keyed_identifier_map", manifest$operations)[[1]]
  stopifnot(!"default" %in% names(op$params_schema$properties$memory_bytes))
  stopifnot(identical(x$matches$source_id,c("b","a","a","a","x",NA,"c","a","a","a")),
    identical(x$matches$target_id,c("B","A","A2","A",NA,NA,"B","A","A2","A")),
    identical(x$matches$mapping_row,c(2L,1L,3L,4L,NA_integer_,NA_integer_,5L,1L,3L,4L)),
    identical(x$matches$source_target_count,c(1L,2L,2L,2L,0L,0L,1L,2L,2L,2L)),
    identical(x$matches$target_source_count,c(2L,1L,1L,1L,0L,0L,2L,1L,1L,1L)),
    identical(x$matches$duplicate_pair_count,c(1L,2L,1L,2L,0L,0L,1L,2L,1L,2L)),
    identical(x$matches$status,c("matched","ambiguous","ambiguous","ambiguous",
      "unmatched","missing_source","matched","ambiguous","ambiguous","ambiguous")),
    x$summary$duplicate_mapping_rows==1L, x$summary$ambiguous_input_rows==2L,
    x$summary$invalid_mapping_rows==2L)
  empty <- map(f$records[FALSE,,drop=FALSE], f$mapping[FALSE,,drop=FALSE], f$params)
  stopifnot(nrow(empty$matches)==0L,nrow(empty$mapping_audit)==0L,
    is.character(empty$matches$status),is.character(empty$mapping_audit$status))
  reordered <- map(f$records[6:1,,drop=FALSE],f$mapping[7:1,,drop=FALSE],f$params)
  stopifnot(identical(reordered$matches$source_id[1:3],rep("a",3)),
    identical(reordered$matches$target_id[1:3],c("A","A2","A")),
    reordered$summary$duplicate_mapping_rows==1L)
  # Keys containing separators and non-ASCII values are compared as literal strings.
  special <- map(data.frame(node_id=c("a\rb", "a", "é", "")),
    data.frame(from=c("a", "a\rb", "é", ""),to=c("b\rc","c","E","invalid")),f$params)
  stopifnot(identical(special$matches$target_id,c("c","b\rc","E",NA)),
    special$matches$status[4]=="missing_source")
  fail <- function(records=f$records,mapping=f$mapping,params=f$params,pattern) {
    error <- tryCatch(map(records,mapping,params),error=identity)
    stopifnot(inherits(error,"error"),grepl(pattern,conditionMessage(error),fixed=TRUE))
  }
  bad <- f$params;bad$record_key <- "absent";fail(params=bad,pattern="key column")
  bad <- f$params;bad$target_key <- "from";fail(params=bad,pattern="keys must differ")
  bad <- f$params;bad$max_output_rows <- 9L;fail(params=bad,pattern="max_output_rows")
  bad <- f$params;bad$memory_bytes <- 1;fail(params=bad,pattern="memory_bytes")
  bad$memory_bytes <- as.numeric(object.size(f$records)) + as.numeric(object.size(f$mapping)) +
    (nrow(f$records) + nrow(f$mapping)) * 256
  fail(params=bad, pattern="expanded mapping estimate")
  no_budget$max_output_rows <- 1L
  fail(params=no_budget, pattern="max_output_rows")
  bad <- f$params;bad$source_namespace <- " ";fail(params=bad,pattern="nonblank")
  fail(records=data.frame(node_id=1:2),pattern="character")
  fail(mapping=data.frame(from=factor("a"),to="A"),pattern="character")
  TRUE
}
