#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(httr2);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
provider <- if(length(args))args[[1L]] else stop("Expected openalex or pubmed")
stopifnot(provider %in% c("openalex","pubmed"))
base <- fromJSON("user_input/s1_searches.json",simplifyVector=FALSE)
defs <- fromJSON("user_input/s1_subgroup_count_terms.json",simplifyVector=FALSE)
stopifnot(identical(base$search_id,"S1"),length(defs$groups)==22L)
root <- file.path("outputs","subgroup_counts",provider)
dir.create(root,recursive=TRUE,showWarnings=FALSE)
now <- function()format(Sys.time(),tz="UTC",format="%Y-%m-%dT%H:%M:%SZ")
or_terms <- function(terms)paste(terms,collapse=" OR ")
openalex_query <- function(g)paste(c(base$openalex$query,
   vapply(g$clauses,function(terms)sprintf("title-abstract has (%s)",or_terms(unlist(terms,use.names=FALSE))),character(1))),collapse=" AND ")
pubmed_query <- function(g)paste(c(base$pubmed$query,
   vapply(g$clauses,function(terms)sprintf("(%s)",
     paste(vapply(unlist(terms,use.names=FALSE),function(x)paste0("TITLE_ABS:",x),character(1)),collapse=" OR ")),character(1))),collapse=" AND ")
api_key <- Sys.getenv("OPENALEX_API_KEY")
if(!nzchar(api_key))api_key<-Sys.getenv("OPENALEX_API_TOKEN")
if(provider=="openalex" && !nzchar(api_key))stop("Missing OPENALEX_API_KEY / OPENALEX_API_TOKEN")
do_request <- function(q){
  if(provider=="openalex"){
    req <- request("https://api.openalex.org/") |>
      req_headers(Accept="application/json",Authorization=paste("Bearer",api_key)) |>
      req_url_query(oql=q,cursor="*")
  }else{
    req <- request("https://www.ebi.ac.uk/europepmc/webservices/rest/search") |>
      req_headers(Accept="application/json") |>
      req_url_query(query=q,format="json",resultType="core",pageSize=1,cursorMark="*",synonym="false")
  }
  last <- ""
  for(i in 1:6){
    res <- tryCatch(req_timeout(req,90) |> req_error(is_error=function(x)FALSE) |> req_perform(),error=identity)
    if(!inherits(res,"error")){
      status <- resp_status(res)
      if(status<400){
        obj <- fromJSON(resp_body_string(res),simplifyVector=FALSE)
        val <- if(provider=="openalex")obj$meta$count else obj$hitCount
        if(is.null(val)||length(val)!=1L||is.na(as.integer(val)))stop("API count unavailable")
        return(list(hits=as.integer(val),status=status))
      }
      last <- sprintf("HTTP %d: %s",status,substr(resp_body_string(res),1,500))
      if(status!=429 && status<500)stop(last)
    } else last <- conditionMessage(res)
    if(i<6)Sys.sleep(min(30,2^(i-1L)))
  }
  stop(last)
}
done <- list()
writeout <- function()write_json(list(schema="tgia-s1-subgroup-counts-results-v1",provider=provider,
   base_query=if(provider=="openalex")base$openalex$query else base$pubmed$query,
   timestamp_utc=now(),results=done),file.path(root,"counts.json"),pretty=TRUE,auto_unbox=TRUE,null="null")
writeout()
for(g in defs$groups){
  q <- if(provider=="openalex")openalex_query(g) else pubmed_query(g)
  r <- tryCatch(do_request(q),error=identity)
  record <- list(id=g$id,label=g$label,fields=if(provider=="openalex")"title-abstract; title (S1)"
       else "TITLE_ABS; TITLE (S1)",query=q,executed_at_utc=now(),
       hits=if(inherits(r,"error"))NULL else r$hits,
       error=if(inherits(r,"error"))conditionMessage(r) else NULL)
  done[[length(done)+1L]]<-record
  writeout()
  cat(sprintf("%s %s: %s\n",provider,g$id,if(inherits(r,"error"))paste("ERROR",record$error) else as.character(record$hits)))
  if(inherits(r,"error"))stop(sprintf("Count failure %s: %s",g$id,record$error))
  Sys.sleep(0.2)
}
stopifnot(length(done)==22L,all(vapply(done,function(x)!is.null(x$hits),logical(1))))
cat(sprintf("PASS %s: 22 verified subgroup hit counts\n",provider))
