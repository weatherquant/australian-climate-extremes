# ============================================================
# 13_discover_access_s2_seasonal_forecast_archive.R
# Read-only NCI THREDDS catalogue discovery for ACCESS-S2 (ux62)
# Run from repository root. Packages: data.table, curl, xml2, digest
# No bulk model data downloads. Does NOT claim to find operational vintages.
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(curl); library(xml2); library(digest)
})

output_dir <- file.path('tables','agricultural_forecasting')
raw_dir <- file.path('data-raw','agricultural_forecasting','access_s2_discovery')
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(raw_dir,recursive=TRUE,showWarnings=FALSE)
base <- 'https://thredds.nci.org.au'
# NCI collection catalog: catalogRef locations are resolved from live XML,
# not inferred from a model directory structure.
seed <- paste0(base,'/thredds/catalog/catalog.xml')
collection_id <- 'ux62'
max_catalogs <- 30L            # bounded metadata-only traversal
max_depth <- 5L
request_pause_seconds <- 0.3
overwrite_catalog_cache <- FALSE

# Catalog refs are relative to their containing catalog. Resolve URL paths
# without depending on guessed ACCESS-S2 filenames.
resolve_url <- function(parent,href) {
  if(grepl('^https?://',href)) return(href)
  if(startsWith(href,'/')) return(paste0(base,href))
  prefix <- sub('[^/]+$','',parent)
  combined <- paste0(prefix,href)
  # Collapse /./ and /../ path segments.
  bits <- strsplit(sub('^https?://[^/]+/','',combined),'/')[[1L]]
  stack <- character()
  for (bit in bits) {
    if(bit %in% c('', '.')) next
    if(bit=='..') {if(length(stack)) stack <- head(stack,-1L)}
    else stack <- c(stack,bit)
  }
  paste0(base,'/',paste(stack,collapse='/'))
}
fetch_catalog <- function(url) {
  cache <- file.path(raw_dir,paste0(digest::digest(url,algo='sha256'),'.xml'))
  if(!file.exists(cache) || overwrite_catalog_cache) {
    tmp <- paste0(cache,'.part')
    if(file.exists(tmp)) unlink(tmp)
    h <- curl::new_handle(timeout=90,connecttimeout=20,failonerror=TRUE,
                          followlocation=TRUE,useragent='R ACCESS-S2 metadata discovery')
    curl::curl_download(url,tmp,handle=h,quiet=TRUE)
    xml2::read_xml(tmp)  # validate before promoting to immutable cache
    if(!file.rename(tmp,cache)) stop('Could not promote XML: ',cache)
    Sys.sleep(request_pause_seconds)
  }
  list(doc=xml2::read_xml(cache),file=cache,
       sha256=digest::digest(file=cache,algo='sha256',serialize=FALSE))
}
get_refs <- function(doc,url) {
  nodes <- xml2::xml_find_all(doc,"//*[local-name()='catalogRef']")
  href <- vapply(nodes,function(node) {
    attrs <- xml2::xml_attrs(node)
    idx <- which(grepl('(^|:)href$',names(attrs)))
    if(length(idx)!=1L) return(NA_character_)
    unname(attrs[idx])
  },character(1))
  href <- href[!is.na(href) & nzchar(href)]
  unique(vapply(href,function(x) resolve_url(url,x),character(1)))
}
get_datasets <- function(doc,url) {
  nodes <- xml2::xml_find_all(doc,"//*[local-name()='dataset'][@urlPath]")
  if(!length(nodes)) return(data.table())
  data.table(catalog_url=url,
             dataset_name=xml2::xml_attr(nodes,'name'),
             dataset_path=xml2::xml_attr(nodes,'urlPath'),
             dataset_id=xml2::xml_attr(nodes,'ID'))
}

queue <- data.table(url=seed,depth=0L)
visited <- character(); log <- list(); dataset_tables <- list(); links <- list()
k <- 0L
while(nrow(queue) && k < max_catalogs) {
  item <- queue[1L]; queue <- queue[-1L]
  if(item$url %in% visited || item$depth>max_depth) next
  visited <- c(visited,item$url); k <- k+1L
  message('ACCESS-S2 catalogue [',k,'/',max_catalogs,'] ',item$url)
  fetched <- tryCatch(fetch_catalog(item$url),error=function(e)e)
  if(inherits(fetched,'error')) {
    log[[k]] <- data.table(url=item$url,depth=item$depth,status='error',
                           detail=conditionMessage(fetched),raw_file=NA_character_,sha256=NA_character_)
    next
  }
  log[[k]] <- data.table(url=item$url,depth=item$depth,status='ok',
                         detail='',raw_file=fetched$file,sha256=fetched$sha256)
  ds <- get_datasets(fetched$doc,item$url)
  if(nrow(ds)) dataset_tables[[length(dataset_tables)+1L]] <- ds
  refs <- get_refs(fetched$doc,item$url)
  if(length(refs)) links[[length(links)+1L]] <- data.table(parent=item$url,child=refs)
  # Top-level collection discovery: only descend into ux62 catalog.
  if(identical(item$url,seed)) {
    refs <- refs[grepl('ux62',refs,ignore.case=TRUE)]
    if(!length(refs)) message('No ux62 catalogRef at top level; inspect NCI collection access.')
  }
  if(length(refs)) queue <- rbindlist(list(queue,data.table(url=refs,depth=item$depth+1L)))
  queue <- unique(queue,by='url')
}
logs <- rbindlist(log,use.names=TRUE,fill=TRUE)
datasets <- if(length(dataset_tables)) rbindlist(dataset_tables,fill=TRUE) else data.table()
refs <- if(length(links)) rbindlist(links) else data.table()
if(nrow(datasets)) {
  datasets[,candidate_precipitation := grepl('(^|[/_])(pr|precip|rain)([/_.]|$)',
                                             paste(dataset_name,dataset_path),ignore.case=TRUE)]
  datasets[,candidate_seasonal := grepl('season|hindcast|forecast|realtime|operat',
                                        paste(dataset_name,dataset_path),ignore.case=TRUE)]
  datasets[,ncss_url := paste0(base,'/thredds/ncss/grid/',dataset_path)]
  datasets[,opendap_url := paste0(base,'/thredds/dodsC/',dataset_path)]
}
fwrite(logs,file.path(output_dir,'access_s2_catalog_discovery_audit_v1.csv'))
if(nrow(refs)) fwrite(refs,file.path(output_dir,'access_s2_catalog_links_v1.csv'))
if(nrow(datasets)) fwrite(datasets,file.path(output_dir,'access_s2_catalog_datasets_v1.csv'))

cat('\nACCESS-S2 DISCOVERY COMPLETE\n')
cat('Catalogues attempted:',nrow(logs),'\n')
cat('Successful:',sum(logs$status=='ok'),' Failed:',sum(logs$status!='ok'),'\n')
cat('Dataset entries:',nrow(datasets),'\n')
if(nrow(datasets)) {
  print(head(datasets[candidate_precipitation==TRUE,
                      .(dataset_name,dataset_path,catalog_url)],20L))
}
cat('\nNEXT: inspect candidate paths and confirm forecast init dates, member\n')
cat('dimension, precipitation units, valid times, model version, and access.\n')
cat('Catalog discovery alone does NOT establish operational forecast availability.\n')
