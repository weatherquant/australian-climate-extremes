# ============================================================
# 26C_parallel_multiseason_acquisition.R
# Windows-safe process-isolated ACCESS-S2 multiseason acquisition.
# IMPORTANT: STOP script 26 and wait for it to exit before running this.
# Two workers by default. Each member has a hard wall-clock timeout.
# Existing completed files from script 26 are reused, never overwritten.
# No network operations except worker OPeNDAP reads.
# Run from australian-climate-extremes repository root in RStudio.
# Packages: data.table, ncdf4, digest, callr
# ============================================================

# SETTINGS: Start with a small test of 4 missing members.
max_workers <- 2L
max_new_members <- 4L       # Change to Inf after successful test
wall_timeout_seconds <- 180L
max_attempts_per_member <- 2L
retry_delay_seconds <- 5L
poll_seconds <- 1L
pilot_year_only <- FALSE   # Full historical manifest, but bounded by max_new_members

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
out_dir <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
state_dir <- file.path(tab_dir,'multiseason_parallel_controller')
manifest_file <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
controller_script <- normalizePath(
  'R/bom_seasonal_forecast_verification/26C_parallel_multiseason_acquisition.R',
  mustWork=TRUE)

# Worker runs in its OWN R process. All output paths are unique to member.
worker_main <- function(task_file) {
  suppressPackageStartupMessages({library(ncdf4);library(digest)})
  task <- readRDS(task_file)
  result_path <- task$result_file
  result_tmp <- paste0(result_path,'.part')
  partial <- paste0(task$output_file,'.part.nc')
  started <- Sys.time()
  result <- tryCatch({
    if(file.exists(task$output_file)) stop('Output appeared while task was queued')
    if(file.exists(partial)) stop('Active partial exists: ',partial)
    src <- nc_open(task$url)
    on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
    if(!'pr' %in% names(src$var)) stop('Missing pr variable')
    v <- src$var$pr
    if(!identical(vapply(v$dim,function(z)z$name,character(1)),c('lon','lat','time')))
      stop('Unexpected pr dimension order')
    units <- as.character(v$units)
    if(length(units)!=1L || is.na(units)) stop('Missing precipitation units')
    factor <- if(units=='kg m-2 s-1') 86400 else
      if(units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',units)
    lon <- as.numeric(src$dim$lon$vals)
    lat <- as.numeric(src$dim$lat$vals)
    if(length(lon)!=432L || length(lat)!=324L ||
       any(!is.finite(lon)) || any(!is.finite(lat)) ||
       any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Unexpected native grid')
    origin <- as.Date(task$forecast_origin)
    add_months <- function(date,n) {
      y <- as.integer(format(date,'%Y'))
      m <- as.integer(format(date,'%m'))
      k <- y*12L+m-1L+n
      as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
    }
    targets <- add_months(origin,1:3)
    units_t <- src$dim$time$units
    date_origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units_t)
    if(!grepl('^days since ',units_t) || is.na(as.Date(date_origin)))
      stop('Unsupported forecast time units')
    calendar <- ncatt_get(src,'time','calendar')
    if(isTRUE(calendar$hasatt) &&
       !calendar$value %in% c('standard','gregorian','proleptic_gregorian'))
      stop('Unsupported calendar')
    valid_dates <- as.Date(date_origin)+floor(as.numeric(src$dim$time$vals))
    valid_months <- as.Date(format(valid_dates,'%Y-%m-01'))
    if(anyDuplicated(valid_months)) stop('Duplicate valid months')
    ti <- match(targets,valid_months)
    if(anyNA(ti)) stop('Required target months missing')
    xd <- ncdim_def('lon','degrees_east',lon)
    yd <- ncdim_def('lat','degrees_north',lat)
    td <- ncdim_def('time','days since 1981-01-01 00:00:00',
                    as.numeric(targets-as.Date('1981-01-01')))
    vv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),
                    missval=1e20,prec='float',compression=2)
    output <- nc_create(partial,list(vv),force_v4=TRUE)
    output_open <- TRUE
    on.exit({if(output_open)try(nc_close(output),silent=TRUE)},add=TRUE)
    ncatt_put(output,0,'source_url',task$url)
    ncatt_put(output,0,'source_units',units)
    ncatt_put(output,0,'forecast_origin',task$forecast_origin)
    ncatt_put(output,0,'initialisation_date',task$initialisation_date)
    ncatt_put(output,0,'ensemble_member',task$member_filename)
    ncatt_put(output,0,'native_grid','432 x 324 global raw ACCESS-S2; no regridding')
    ncatt_put(output,0,'conversion',paste0('Multiply by ',factor,
                                           ' to mm/day, then by calendar days in forecast-valid month'))
    missing <- 0L
    tiles <- 0L
    for(j0 in seq.int(1L,324L,by=64L)) {
      nj <- min(64L,324L-j0+1L)
      for(i0 in seq.int(1L,432L,by=64L)) {
        ni <- min(64L,432L-i0+1L)
        cube <- array(NA_real_,c(ni,nj,3L))
        for(k in 1:3) {
          z <- ncvar_get(src,'pr',start=c(i0,j0,ti[k]),
                         count=c(ni,nj,1L),collapse_degen=FALSE)
          z <- array(z,c(ni,nj))
          good <- is.finite(z)&z>=0&z<1e19
          missing <- missing+sum(!good)
          z[!good] <- NA_real_
          cube[,,k] <- z*factor*as.integer(add_months(targets[k],1L)-targets[k])
        }
        ncvar_put(output,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
        tiles <- tiles+1L
      }
    }
    nc_sync(output)
    nc_close(output);output_open <- FALSE
    if(!file.rename(partial,task$output_file)) stop('Cannot promote completed NetCDF')
    list(status='acquired',detail='',tiles=tiles,missing_values=missing,
         bytes=as.numeric(file.info(task$output_file)$size),
         sha256=digest(file=task$output_file,algo='sha256',serialize=FALSE))
  },error=function(e) list(status='failed',detail=conditionMessage(e),
                           tiles=NA_integer_,missing_values=NA_real_,
                           bytes=NA_real_,sha256=NA_character_))
  result$elapsed_seconds <- as.numeric(difftime(Sys.time(),started,units='secs'))
  saveRDS(result,result_tmp)
  if(!file.rename(result_tmp,result_path)) stop('Cannot write worker result')
  invisible(NULL)
}

# callr launches the same file in a separate R session with an environment
# flag. No other script should write the same destination files concurrently.
if(identical(Sys.getenv('ACCESS_S2_WORKER'), '1')) {
  worker_main(Sys.getenv('ACCESS_S2_TASK_FILE'))
} else {
  controller_main <- function() {
    suppressPackageStartupMessages({library(data.table);library(ncdf4);library(digest);library(callr)})
    if(max_workers<1L || max_workers>4L) stop('Use 1-4 workers')
    if(wall_timeout_seconds<60L) stop('Timeout is too short')
    if(!file.exists(manifest_file)) stop('Run script 23 first')
    dir.create(state_dir,recursive=TRUE,showWarnings=FALSE)
    lock_dir <- file.path(state_dir,'controller_running.lock')
    if(!dir.create(lock_dir,showWarnings=FALSE))
      stop('Controller lock exists. Ensure no controller is running, then remove lock manually.')
    on.exit(unlink(lock_dir,recursive=TRUE),add=TRUE)
    
    manifest <- fread(manifest_file)
    needed <- c('origin_year','origin_month','forecast_origin',
                'initialisation_date','member_filename','dataset_path','listed')
    if(length(setdiff(needed,names(manifest)))) stop('Unexpected manifest columns')
    manifest[,`:=`(forecast_origin=as.Date(forecast_origin),
                   initialisation_date=as.Date(initialisation_date))]
    if(pilot_year_only) manifest <- manifest[origin_year==2000L]
    if(any(!manifest$listed) || anyNA(manifest$dataset_path)) stop('Missing source listings')
    manifest[,member_key:=sprintf('%04d%02d_%s_%s',origin_year,origin_month,
                                  format(initialisation_date,'%Y%m%d'),member_filename)]
    if(anyDuplicated(manifest,by='member_key')) stop('Duplicate keys')
    setorder(manifest,origin_year,origin_month,initialisation_date,member_filename)
    manifest[,output_file:=file.path(out_dir,paste0('raw_pr_native_',member_key,'_three_months.nc'))]
    manifest[,url:=paste0('https://thredds.nci.org.au/thredds/dodsC/',dataset_path)]
    
    # Check completed files independently of old audit status. Existing files
    # are never overwritten; only incomplete/missing files enter the queue.
    valid_file <- function(path) {
      if(!file.exists(path)) return(FALSE)
      nc <- tryCatch(nc_open(path),error=function(e)NULL)
      if(is.null(nc)) return(FALSE)
      on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
      'rainfall_mm' %in% names(nc$var) &&
        identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L))
    }
    message('Checking existing completed files...')
    complete <- vapply(manifest$output_file,valid_file,logical(1))
    if(any(file.exists(manifest$output_file) & !complete))
      stop('Some existing final NetCDF files failed structural checks; inspect them first')
    queue <- manifest[!complete]
    if(is.finite(max_new_members)) queue <- head(queue,as.integer(max_new_members))
    message('Existing valid: ',sum(complete),'; queued now: ',nrow(queue))
    if(!nrow(queue)) {
      cat('Nothing to acquire.\n')
    } else {
      audit_path <- file.path(state_dir,'parallel_acquisition_audit.csv')
      tasks <- lapply(seq_len(nrow(queue)),function(i) {
        row <- queue[i]
        key <- row$member_key
        task <- list(member_key=key,origin_year=row$origin_year,
                     origin_month=row$origin_month,forecast_origin=as.character(row$forecast_origin),
                     initialisation_date=as.character(row$initialisation_date),
                     member_filename=row$member_filename,url=row$url,
                     output_file=row$output_file,
                     result_file=file.path(state_dir,paste0(key,'.result.rds')))
        task$file <- file.path(state_dir,paste0(key,'.task.rds'))
        saveRDS(task,task$file)
        task
      })
      active <- list();next_i <- 1L;finished <- 0L
      records <- if(file.exists(audit_path)) fread(audit_path) else data.table()
      append_record <- function(task,status,attempt,elapsed,detail='',bytes=NA_real_,
                                sha256=NA_character_,missing=NA_real_) {
        rec <- data.table(member_key=task$member_key,origin_year=task$origin_year,
                          origin_month=task$origin_month,status=status,attempt=attempt,
                          elapsed_seconds=elapsed,bytes=bytes,sha256=sha256,
                          missing_values=missing,error_detail=detail,
                          recorded_at=as.character(Sys.time()))
        records <<- rbindlist(list(records,rec),fill=TRUE)
        fwrite(records,audit_path)
      }
      launch <- function(task,attempt) {
        if(file.exists(task$result_file)) unlink(task$result_file)
        env <- c(ACCESS_S2_WORKER='1',ACCESS_S2_TASK_FILE=normalizePath(task$file))
        p <- callr::r_bg(function(script,environment) {
          do.call(Sys.setenv,as.list(environment))
          source(script,local=new.env(parent=globalenv()))
        },args=list(script=controller_script,environment=env),
        supervise=TRUE,stdout='|',stderr='|')
        list(process=p,task=task,attempt=attempt,start=Sys.time())
      }
      while(next_i<=length(tasks) || length(active)) {
        while(length(active)<max_workers && next_i<=length(tasks)) {
          task <- tasks[[next_i]]
          if(file.exists(paste0(task$output_file,'.part.nc')))
            stop('Active partial exists; quarantine manually before starting: ',task$output_file)
          active[[task$member_key]] <- launch(task,1L)
          message('Started ',task$member_key)
          next_i <- next_i+1L
        }
        Sys.sleep(poll_seconds)
        for(key in names(active)) {
          job <- active[[key]]
          elapsed <- as.numeric(difftime(Sys.time(),job$start,units='secs'))
          timed_out <- elapsed>wall_timeout_seconds
          if(timed_out && job$process$is_alive()) job$process$kill()
          if(!timed_out && job$process$is_alive()) next
          job$process$wait(timeout=2000)
          outcome <- if(!timed_out && file.exists(job$task$result_file))
            tryCatch(readRDS(job$task$result_file),error=function(e)NULL) else NULL
          status <- if(timed_out) 'timeout' else if(is.null(outcome)) 'process_failed' else outcome$status
          detail <- if(is.null(outcome)) if(timed_out) 'Hard wall-clock timeout' else 'Worker exited without result' else outcome$detail
          # A killed process may leave a partial NetCDF. Quarantine it.
          part <- paste0(job$task$output_file,'.part.nc')
          if(file.exists(part)) {
            quarantine <- paste0(part,'.quarantine_',format(Sys.time(),'%Y%m%d%H%M%S'))
            if(!file.rename(part,quarantine)) stop('Cannot quarantine: ',part)
          }
          success <- (identical(status,'acquired') ||
                        (identical(status,'process_failed') && valid_file(job$task$output_file))) &&
            valid_file(job$task$output_file)
          if(success) {
            append_record(job$task,'acquired',job$attempt,elapsed,
                          bytes=if(is.null(outcome)) as.numeric(file.info(job$task$output_file)$size) else outcome$bytes,
                          sha256=if(is.null(outcome)) digest(file=job$task$output_file,algo='sha256',serialize=FALSE) else outcome$sha256,
                          missing=if(is.null(outcome)) NA_real_ else outcome$missing_values)
            finished <- finished+1L
            active[[key]] <- NULL
            message('Completed ',key,' (',finished,'/',length(tasks),')')
          } else if(job$attempt<max_attempts_per_member) {
            append_record(job$task,status,job$attempt,elapsed,detail)
            Sys.sleep(retry_delay_seconds)
            active[[key]] <- launch(job$task,job$attempt+1L)
            message('Retry ',key,' attempt ',job$attempt+1L)
          } else {
            append_record(job$task,status,job$attempt,elapsed,detail)
            finished <- finished+1L
            active[[key]] <- NULL
            message('Recorded failure ',key,' (',finished,'/',length(tasks),')')
          }
        }
      }
      cat('\nPARALLEL ACQUISITION BATCH COMPLETE\n')
      print(records[,.(last_status=tail(status,1)),by=member_key][, .N,by=last_status])
      cat('Audit: ',audit_path,'\n',sep='')
    }
  } # end controller_main
  controller_main()
}
