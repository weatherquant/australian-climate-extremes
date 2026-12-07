# 14_inspect_access_s2_calibrated_monthly_rainfall.R
# Bounded, metadata-only ACCESS-S2 calibrated monthly precipitation inspection.
# Run from repository root; requires xml2, curl, data.table, digest.
# No forecast arrays are downloaded and no forecast dimensions are assumed.
suppressPackageStartupMessages({
  library(xml2); library(curl); library(data.table); library(digest)
})
base <- 'https://thredds.nci.org.au'
start_url <- paste0(base,
                    '/thredds/catalog/ux62/access-s2/hindcast/calibrated/atmos/pr/monthly/catalog.xml')
raw_dir <- file.path('data-raw','agricultural_forecasting','access_s2_discovery')
out_dir <- file.path('tables','agricultural_forecasting')
dir.create(raw_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
max_catalogs <- 12L
max_depth <- 4L

resolve_ref <- function(parent,href) {
  if(grepl('^https?://',href)) return(href)
  if(startsWith(href,'/')) return(paste0(base,href))
  root <- sub('[^/]*$','',parent)
  parts <- strsplit(sub('^https?://[^/]+/','',paste0(root,href)),'/')[[1L]]
  stack <- character()
  for(part in parts) {
    if(part %in% c('', '.')) next
    if(part=='..') {if(length(stack)) stack <- head(stack,-1L)}
    else stack <- c(stack,part)
  }
  paste0(base,'/',paste(stack,collapse='/'))
}
read_catalog <- function(url) {
  cache <- file.path(raw_dir,paste0('monthly_pr_',digest(url,algo='sha256'),'.xml'))
  if(!file.exists(cache)) {
    tmp <- paste0(cache,'.part')
    if(file.exists(tmp)) unlink(tmp)
    handle <- curl::new_handle(timeout=90,connecttimeout=20,failonerror=TRUE,
                               followlocation=TRUE)
    curl::curl_download(url,tmp,handle=handle,quiet=TRUE)
    xml2::read_xml(tmp)
    if(!file.rename(tmp,cache)) stop('Failed to cache ',url)
    Sys.sleep(0.3)
  }
  list(doc=xml2::read_xml(cache),file=cache,
       sha256=digest(cache,file=TRUE,algo='sha256'))
}
queue <- data.table(url=start_url,depth=0L)
visited <- character(); audits <- list(); refs_out <- list(); ds_out <- list()
while(nrow(queue) && length(visited)<max_catalogs) {
  x <- queue[1L]; queue <- queue[-1L]
  if(x$url %in% visited || x$depth>max_depth) next
  visited <- c(visited,x$url)
  message('Monthly calibrated pr catalogue [',length(visited),'/',max_catalogs,'] ',x$url)
  result <- tryCatch(read_catalog(x$url),error=function(e)e)
  if(inherits(result,'error')) {
    audits[[length(audits)+1L]] <- data.table(catalog=x$url,depth=x$depth,
                                              status='error',detail=conditionMessage(result),raw_file=NA_character_,sha256=NA_character_)
    next
  }
  audits[[length(audits)+1L]] <- data.table(catalog=x$url,depth=x$depth,
                                            status='ok',detail='',raw_file=result$file,sha256=result$sha256)
  nodes <- xml_find_all(result$doc,"//*[local-name()='catalogRef']")
  if(length(nodes)) {
    hrefs <- vapply(nodes,function(n) {
      attrs <- xml_attrs(n)
      i <- which(grepl('(^|:)href$',names(attrs)))
      if(length(i)!=1L) NA_character_ else unname(attrs[i])
    },character(1))
    hrefs <- unique(hrefs[!is.na(hrefs) & nzchar(hrefs)])
    if(length(hrefs)) {
      urls <- vapply(hrefs,function(h) resolve_ref(x$url,h),character(1))
      refs_out[[length(refs_out)+1L]] <- data.table(parent=x$url,href=hrefs,url=urls)
      queue <- unique(rbindlist(list(queue,data.table(url=urls,depth=x$depth+1L))),by='url')
    }
  }
  ds <- xml_find_all(result$doc,"//*[local-name()='dataset'][@urlPath]")
  if(length(ds)) {
    ds_out[[length(ds_out)+1L]] <- data.table(catalog=x$url,
                                              name=xml_attr(ds,'name'),path=xml_attr(ds,'urlPath'),id=xml_attr(ds,'ID'))
  }
}
audit <- rbindlist(audits,fill=TRUE)
refs <- if(length(refs_out)) rbindlist(refs_out) else data.table()
datasets <- if(length(ds_out)) rbindlist(ds_out) else data.table()
fwrite(audit,file.path(out_dir,'access_s2_monthly_pr_catalog_audit_v1.csv'))
if(nrow(refs)) fwrite(refs,file.path(out_dir,'access_s2_monthly_pr_catalog_refs_v1.csv'))
if(nrow(datasets)) fwrite(datasets,file.path(out_dir,'access_s2_monthly_pr_dataset_inventory_v1.csv'))
cat('\nCALIBRATED MONTHLY RAINFALL DISCOVERY COMPLETE\n')
cat('Catalogues:',nrow(audit),' successful:',sum(audit$status=='ok'),'\n')
cat('Dataset entries:',nrow(datasets),'\n')
if(nrow(refs)) print(head(refs,20L))
if(nrow(datasets)) print(head(datasets,20L))
cat('Next: select ONE dataset path; inspect NetCDF header/dimensions and service access before any array download.\n')
