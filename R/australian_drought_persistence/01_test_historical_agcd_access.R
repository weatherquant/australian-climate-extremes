# 01_test_historical_agcd_access.R
# Bounded, metadata-only access test for historical AGCD monthly rainfall.
# Does not download a NetCDF or start a long-running acquisition.
# Run from australian-climate-extremes project root in RStudio.
# Requires curl (install.packages('curl') if missing).
if (!requireNamespace('curl',quietly=TRUE)) stop('Package curl is required')
project <- 'australian_drought_persistence'
outdir <- file.path('tables',project)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
year <- 1950L
# NCI public THREDDS convention; v2 candidate path is to be VERIFIED by
# this probe, not assumed available. Compare with official catalog.
base <- 'https://thredds.nci.org.au/thredds'
paths <- c(
  v2=sprintf('zv2/agcd/v2/precip/total/r005/01month/agcd_v2_precip_total_r005_monthly_%d.nc',year),
  v1=sprintf('zv2/agcd/v1/precip/total/r005/01month/agcd_v1_precip_total_r005_monthly_%d.nc',year)
)
# HEAD on .dds is metadata-only; GET with a tiny byte range is fallback.
# Max 12 s per attempt; total <= ~48 seconds plus local overhead.
probe <- function(url) {
  h <- curl::new_handle(nobody=TRUE,connecttimeout=5,timeout=12,
                        followlocation=TRUE,useragent='rainfall-pilot/1.0')
  tryCatch({
    r <- curl::curl_fetch_memory(url,h)
    list(code=r$status_code,error='',bytes=length(r$content))
  },error=function(e)list(code=NA_integer_,error=conditionMessage(e),bytes=NA_integer_))
}
rows <- lapply(names(paths),function(version) {
  url <- paste0(base,'/dodsC/',paths[[version]],'.dds')
  message('Checking metadata only: ',version,' ',year)
  z <- probe(url)
  data.frame(version=version,year=year,url=url,http_status=z$code,
             error=z$error,bytes=z$bytes,stringsAsFactors=FALSE)
})
results <- do.call(rbind,rows)
write.csv(results,file.path(outdir,'01_historical_agcd_access_probe.csv'),row.names=FALSE)
print(results[,c('version','year','http_status','error')],row.names=FALSE)
cat('\nNo NetCDF file downloaded. No authentication attempted.\n')
cat('A 200 response only confirms metadata endpoint access, NOT variable schema or regional extraction.\n')
cat('Next step if 200: inspect DDS metadata, then request a single small rainfall subset.\n')
cat('If both fail, stop and choose an alternative source rather than retry indefinitely.\n')
