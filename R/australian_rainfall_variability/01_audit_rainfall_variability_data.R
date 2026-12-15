# ================================================================
# 01_audit_rainfall_variability_data.R
# Bayesian changes in Australian rainfall variability: data audit
# Read-only; bounded-memory; NO climate-trend inference at this stage.
# Run from australian-climate-extremes project root in RStudio.
# Packages: data.table, ncdf4
# ================================================================
suppressPackageStartupMessages({library(data.table); library(ncdf4)})

project <- 'australian_rainfall_variability'
input_dir <- file.path('data-raw','bom_seasonal_forecast_verification','agcd_monthly_1981_2018')
out_dir <- file.path('tables',project)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)

expected_years <- 1981:2018
sample_years <- c(1981L,2000L,2018L)
# Read a single monthly slice at a time for sample years only.
# This is an archive audit, not an Australian land-average analysis.
expected_grid <- c(886L,691L,12L)
files <- file.path(input_dir,sprintf('agcd_r005_monthly_%04d.nc',expected_years))

inventory <- data.table(year=expected_years,file=files,
                        exists=file.exists(files))
inventory[,size_mb:=ifelse(exists,file.info(file)$size/1e6,NA_real_)]
if(any(!inventory$exists)) {
  fwrite(inventory,file.path(out_dir,'01_agcd_inventory.csv'))
  stop('Missing AGCD files for years: ',paste(inventory[exists==FALSE]$year,collapse=', '))
}

inspect_header <- function(y,path) {
  nc <- nc_open(path)
  on.exit(nc_close(nc),add=TRUE)
  if(!'precip' %in% names(nc$var)) stop('No precip variable in ',path)
  v <- nc$var$precip
  sizes <- as.integer(v$varsize)
  dims <- vapply(v$dim,function(z)z$name,character(1))
  if(!identical(sizes,expected_grid)) stop('Unexpected grid in ',path,': ',paste(sizes,collapse='x'))
  if(length(dims)!=3L) stop('Unexpected dimension count in ',path)
  data.table(year=y,file=path,grid_x=sizes[1],grid_y=sizes[2],months=sizes[3],
             dim_order=paste(dims,collapse=','),units=as.character(v$units),
             file_mb=as.numeric(file.info(path)$size)/1e6)
}
message('Checking AGCD file headers for 38 years...')
headers <- rbindlist(lapply(seq_along(expected_years),function(i)
  inspect_header(expected_years[i],files[i])))
fwrite(headers,file.path(out_dir,'01_agcd_headers.csv'))
if(uniqueN(headers$dim_order)!=1L || uniqueN(headers$units)!=1L)
  stop('Inconsistent dimension ordering or precipitation units')

# Sample actual data in three representative years, 12 months each.
# No attempt to interpret the global-grid mean as an Australian mean.
message('Checking 12 monthly fields in each of ',paste(sample_years,collapse=', '),'...')
samples <- rbindlist(lapply(sample_years,function(y) {
  path <- files[match(y,expected_years)]
  nc <- nc_open(path)
  on.exit(nc_close(nc),add=TRUE)
  rbindlist(lapply(1:12,function(m) {
    z <- as.vector(ncvar_get(nc,'precip',start=c(1L,1L,m),
                             count=c(expected_grid[1:2],1L),collapse_degen=FALSE))
    valid <- is.finite(z)&z>=0&z<1e19
    data.table(year=y,month=m,n_cells=length(z),
               valid_cells=sum(valid),missing_or_invalid=sum(!valid),
               negative_finite=sum(is.finite(z)&z<0),
               min_valid_mm=if(any(valid))min(z[valid]) else NA_real_,
               median_valid_mm=if(any(valid))median(z[valid]) else NA_real_,
               max_valid_mm=if(any(valid))max(z[valid]) else NA_real_)
  }))
}))
fwrite(samples,file.path(out_dir,'01_agcd_sample_monthly_quality.csv'))

# Index inventory, not an index-based scientific analysis.
index_dir <- file.path('data-raw','bom_seasonal_forecast_verification','climate_indices')
index_files <- c('nino34_hadisst.csv','dmi_had_monthly.txt','aao_cpc_monthly.txt')
index_inventory <- data.table(index=index_files,
                              path=file.path(index_dir,index_files))
index_inventory[,`:=`(exists=file.exists(path),
                      size_kb=ifelse(file.exists(path),file.info(path)$size/1024,NA_real_))]
fwrite(index_inventory,file.path(out_dir,'01_climate_index_inventory.csv'))

cat('\nRAINFALL VARIABILITY DATA AUDIT COMPLETE\n')
cat('AGCD annual files:',nrow(headers),' / 38\n')
cat('Unique precipitation units:',paste(unique(headers$units),collapse=', '),'\n')
cat('Sampled monthly fields:',nrow(samples),'\n')
print(samples[,.(year,months=.N,invalid_values=sum(missing_or_invalid),
                 negative_values=sum(negative_finite),largest_monthly_mm=max(max_valid_mm)),by=year])
cat('\nClimate-index files:\n');print(index_inventory[,.(index,exists,size_kb)])
cat('\nNo inference about mean, variance, extremes or change points has been made.\n')
cat('NEXT: establish defensible regional masks and test observational coverage,\n')
cat('then model changes in mean and dispersion separately.\n')
