# ============================================================
# 26C_windows_native_multiseason_acquisition.R
# WINDOWS Rscript.exe + PowerShell Start-Process, no callr/processx.
# One Rscript process per member, two concurrent workers, hard timeouts.
# Read from australian-climate-extremes repository root.
# Requires data.table, ncdf4, digest in Rscript's library.
# STOP old script 26 and all other acquisition controllers first.
# ============================================================

# SETTINGS: four-member smoke test first. Change to Inf only after success.
max_workers <- 2L
max_new_members <- 4L
wall_timeout_seconds <- 180L
max_attempts <- 2L
poll_seconds <- 2
retry_delay_seconds <- 5

# The worker branch is selected by --worker <task.rds> arguments.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)>=2L && identical(args[1],'--worker')) {
  suppressPackageStartupMessages({library(ncdf4);library(digest)})
  task <- readRDS(args[2])
  partial <- paste0(task$output,'.part.nc')
  result <- tryCatch(local({
    if(file.exists(task$output)) stop('Final output already exists')
    if(file.exists(partial)) stop('Active partial already exists')
    src <- nc_open(task$url)
    on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
    if(!'pr' %in% names(src$var)) stop('Missing pr variable')
    v <- src$var$pr
    if(!identical(vapply(v$dim,function(x)x$name,character(1)),c('lon','lat','time')))
      stop('Unexpected pr dimension order')
    units <- as.character(v$units)
    factor <- if(identical(units,'kg m-2 s-1')) 86400 else
      if(units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',units)
    lon <- as.numeric(src$dim$lon$vals);lat <- as.numeric(src$dim$lat$vals)
    if(length(lon)!=432L || length(lat)!=324L ||
       any(!is.finite(lon)) || any(!is.finite(lat)) ||
       any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Unexpected native grid')
    add_months <- function(date,n) {
      y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
      k <- y*12L+m-1L+n
      as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
    }
    origin <- as.Date(task$forecast_origin)
    targets <- add_months(origin,1:3)
    tu <- src$dim$time$units
    date_origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
    if(!grepl('^days since ',tu) || is.na(as.Date(date_origin)))
      stop('Unsupported forecast time units: ',tu)
    cal <- ncatt_get(src,'time','calendar')
    if(isTRUE(cal$hasatt) && !cal$value %in%
       c('standard','gregorian','proleptic_gregorian')) stop('Unsupported calendar')
    dates <- as.Date(date_origin)+floor(as.numeric(src$dim$time$vals))
    valid_months <- as.Date(format(dates,'%Y-%m-01'))
    if(anyDuplicated(valid_months)) stop('Duplicate forecast months')
    indices <- match(targets,valid_months)
    if(anyNA(indices)) stop('Required valid months missing')
    xd <- ncdim_def('lon','degrees_east',lon)
    yd <- ncdim_def('lat','degrees_north',lat)
    td <- ncdim_def('time','days since 1981-01-01 00:00:00',
                    as.numeric(targets-as.Date('1981-01-01')))
    rv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),
                    missval=1e20,prec='float',compression=2)
    out <- nc_create(partial,list(rv),force_v4=TRUE)
    output_open <- TRUE
    on.exit({if(output_open)try(nc_close(out),silent=TRUE)},add=TRUE)
    ncatt_put(out,0,'source_url',task$url)
    ncatt_put(out,0,'source_units',units)
    ncatt_put(out,0,'forecast_origin',task$forecast_origin)
    ncatt_put(out,0,'initialisation_date',task$initialisation_date)
    ncatt_put(out,0,'ensemble_member',task$member)
    ncatt_put(out,0,'native_grid','432 x 324 global raw ACCESS-S2; no regridding')
    ncatt_put(out,0,'conversion','Flux to mm/day, multiplied by actual month days')
    missing <- 0L;tiles <- 0L
    for(j0 in seq.int(1L,324L,by=64L)) {
      nj <- min(64L,324L-j0+1L)
      for(i0 in seq.int(1L,432L,by=64L)) {
        ni <- min(64L,432L-i0+1L)
        cube <- array(NA_real_,c(ni,nj,3L))
        for(k in 1:3) {
          z <- ncvar_get(src,'pr',start=c(i0,j0,indices[k]),
                         count=c(ni,nj,1L),collapse_degen=FALSE)
          z <- array(z,c(ni,nj))
          good <- is.finite(z)&z>=0&z<1e19
          missing <- missing+sum(!good)
          z[!good] <- NA_real_
          cube[,,k] <- z*factor*as.integer(add_months(targets[k],1L)-targets[k])
        }
        ncvar_put(out,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
        tiles <- tiles+1L
      }
    }
    nc_sync(out)
    nc_close(out);output_open <- FALSE
    if(!file.rename(partial,task$output)) stop('Could not finalise output')
    list(status='acquired',detail='',tiles=tiles,missing_values=missing,
         bytes=as.numeric(file.info(task$output)$size),
         sha256=digest(file=task$output,algo='sha256',serialize=FALSE))
  }),error=function(e)list(status='failed',detail=conditionMessage(e),
                           tiles=NA_integer_,missing_values=NA_integer_,
                           bytes=NA_real_,sha256=NA_character_))
  saveRDS(result,paste0(task$result,'.part'))
  if(!file.rename(paste0(task$result,'.part'),task$result))
    stop('Unable to finalise worker result')
  quit(save='no',status=if(identical(result$status,'acquired'))0L else 1L)
}

# ------------------------- Controller -------------------------
controller_main <- function() {
  suppressPackageStartupMessages({library(data.table);library(ncdf4);library(digest)})
  if(.Platform$OS.type!='windows') stop('This controller requires Windows')
  if(max_workers<1L || max_workers>4L) stop('Choose 1 to 4 workers')
  if(wall_timeout_seconds<60L) stop('Timeout must be >= 60 seconds')
  if(!is.finite(max_new_members) && !is.infinite(max_new_members)) stop('Invalid batch limit')
  
  project <- 'bom_seasonal_forecast_verification'
  tab_dir <- file.path('tables',project)
  out_dir <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
  state_dir <- file.path(tab_dir,'multiseason_windows_controller')
  dir.create(state_dir,recursive=TRUE,showWarnings=FALSE)
  script_path <- normalizePath('R/bom_seasonal_forecast_verification/26C_windows_native_multiseason_acquisition.R',
                               winslash='/',mustWork=TRUE)
  rscript <- normalizePath(file.path(R.home('bin'),'Rscript.exe'),winslash='/',mustWork=TRUE)
  manifest_file <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
  if(!file.exists(manifest_file)) stop('Missing script 23 manifest')
  
  # Lock avoids two controllers writing to the same outputs.
  lock_dir <- file.path(state_dir,'controller.lock')
  if(!dir.create(lock_dir,showWarnings=FALSE))
    stop('Controller lock exists. Confirm no controller is running before removing it: ',lock_dir)
  on.exit(unlink(lock_dir,recursive=TRUE),add=TRUE)
  
  # PowerShell is used ONLY to launch, inspect and terminate Windows processes.
  # Rscript workers perform all NetCDF work. Paths are escaped for PowerShell.
  ps_literal <- function(x) paste0("'",gsub("'","''",x,fixed=TRUE),"'")
  ps_run <- function(code) {
    ps_file <- tempfile(pattern='as2_ps_',tmpdir=state_dir,fileext='.ps1')
    writeLines(code,ps_file,useBytes=TRUE)
    on.exit(unlink(ps_file),add=TRUE)
    suppressWarnings(system2('powershell.exe',
                             args=c('-NoProfile','-NonInteractive','-ExecutionPolicy','Bypass',
                                    '-File',shQuote(normalizePath(ps_file,winslash='/'))),
                             stdout=TRUE,stderr=TRUE))
  }
  launch <- function(task,attempt) {
    if(file.exists(task$result)) unlink(task$result)
    logfile <- file.path(state_dir,paste0(task$key,'_attempt',attempt,'.stdout.log'))
    errfile <- file.path(state_dir,paste0(task$key,'_attempt',attempt,'.stderr.log'))
    # Start-Process needs explicit quoted arguments for paths containing spaces.
    arguments <- paste('--vanilla',shQuote(script_path,type='cmd'),
                       '--worker',shQuote(task$task_file,type='cmd'))
    code <- paste0('$p=Start-Process -FilePath ',ps_literal(rscript),
                   ' -ArgumentList ',ps_literal(arguments),
                   ' -RedirectStandardOutput ',ps_literal(normalizePath(logfile,winslash='/',mustWork=FALSE)),
                   ' -RedirectStandardError ',ps_literal(normalizePath(errfile,winslash='/',mustWork=FALSE)),
                   ' -WorkingDirectory ',ps_literal(normalizePath(getwd(),winslash='/',mustWork=TRUE)),
                   ' -PassThru; Write-Output $p.Id')
    output <- ps_run(code)
    pid <- suppressWarnings(as.integer(tail(trimws(output),1L)))
    if(length(pid)!=1L || is.na(pid) || pid<=0)
      stop('Unable to start Rscript worker: ',paste(output,collapse=' | '))
    list(task=task,pid=pid,attempt=attempt,start=Sys.time(),stdout=logfile,stderr=errfile)
  }
  is_alive <- function(pid) {
    z <- ps_run(paste0('$p=Get-Process -Id ',pid,
                       ' -ErrorAction SilentlyContinue; if($null -eq $p){"NO"}else{"YES"}'))
    any(trimws(z)=='YES')
  }
  kill_worker <- function(pid) {
    suppressWarnings(system2('taskkill.exe',args=c('/PID',as.character(pid),'/T','/F'),
                             stdout=TRUE,stderr=TRUE))
  }
  valid_file <- function(path) {
    if(!file.exists(path)) return(FALSE)
    nc <- tryCatch(nc_open(path),error=function(e)NULL)
    if(is.null(nc)) return(FALSE)
    on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
    'rainfall_mm' %in% names(nc$var) &&
      identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L))
  }
  
  manifest <- fread(manifest_file)
  needed <- c('origin_year','origin_month','forecast_origin','initialisation_date',
              'member_filename','dataset_path','listed')
  if(length(setdiff(needed,names(manifest)))) stop('Unexpected manifest schema')
  if(any(!manifest$listed) || anyNA(manifest$dataset_path)) stop('Missing archive listings')
  manifest[,`:=`(forecast_origin=as.Date(forecast_origin),
                 initialisation_date=as.Date(initialisation_date))]
  manifest[,key:=sprintf('%04d%02d_%s_%s',origin_year,origin_month,
                         format(initialisation_date,'%Y%m%d'),member_filename)]
  if(anyDuplicated(manifest,by='key')) stop('Duplicate member keys')
  setorder(manifest,origin_year,origin_month,initialisation_date,member_filename)
  manifest[,output:=file.path(out_dir,paste0('raw_pr_native_',key,'_three_months.nc'))]
  message('Checking existing completed files...')
  complete <- vapply(manifest$output,valid_file,logical(1))
  if(any(file.exists(manifest$output)&!complete))
    stop('Some final files failed structural validation. Inspect before continuing.')
  queue <- manifest[!complete]
  if(is.finite(max_new_members)) queue <- head(queue,as.integer(max_new_members))
  message('Existing valid: ',sum(complete),'; queued now: ',nrow(queue))
  if(!nrow(queue)) {
    cat('Nothing to acquire.\n')
  } else {
    tasks <- lapply(seq_len(nrow(queue)),function(i) {
      row <- queue[i]
      task <- list(key=row$key,output=row$output,
                   url=paste0('https://thredds.nci.org.au/thredds/dodsC/',row$dataset_path),
                   forecast_origin=as.character(row$forecast_origin),
                   initialisation_date=as.character(row$initialisation_date),
                   member=row$member_filename,
                   result=file.path(state_dir,paste0(row$key,'.result.rds')),
                   task_file=file.path(state_dir,paste0(row$key,'.task.rds')),
                   origin_year=row$origin_year,origin_month=row$origin_month)
      saveRDS(task,task$task_file)
      task
    })
    # Before starting ANY workers, quarantine only orphaned active partials.
    # Old script 26 and other controllers must be stopped first.
    for(task in tasks) {
      part <- paste0(task$output,'.part.nc')
      if(file.exists(part)) {
        quarantine <- paste0(part,'.interrupted_',format(Sys.time(),'%Y%m%d%H%M%S'))
        if(!file.rename(part,quarantine)) stop('Cannot quarantine: ',part)
        message('Preserved interrupted partial: ',quarantine)
      }
    }
    audit_file <- file.path(state_dir,'windows_parallel_acquisition_audit.csv')
    records <- if(file.exists(audit_file)) fread(audit_file) else data.table()
    record <- function(job,status,detail='',outcome=NULL) {
      rec <- data.table(member_key=job$task$key,origin_year=job$task$origin_year,
                        origin_month=job$task$origin_month,status=status,attempt=job$attempt,
                        elapsed_seconds=as.numeric(difftime(Sys.time(),job$start,units='secs')),
                        bytes=if(is.null(outcome))NA_real_ else outcome$bytes,
                        sha256=if(is.null(outcome))NA_character_ else outcome$sha256,
                        missing_values=if(is.null(outcome))NA_real_ else outcome$missing_values,
                        error_detail=detail,recorded_at=as.character(Sys.time()))
      records <<- rbindlist(list(records,rec),fill=TRUE)
      fwrite(records,audit_file)
    }
    active <- list();next_i <- 1L;finished <- 0L
    while(next_i<=length(tasks) || length(active)) {
      while(length(active)<max_workers && next_i<=length(tasks)) {
        task <- tasks[[next_i]]
        active[[task$key]] <- launch(task,1L)
        message('Started ',task$key)
        next_i <- next_i+1L
      }
      Sys.sleep(poll_seconds)
      for(key in names(active)) {
        job <- active[[key]]
        elapsed <- as.numeric(difftime(Sys.time(),job$start,units='secs'))
        alive <- is_alive(job$pid)
        timed_out <- alive && elapsed>wall_timeout_seconds
        if(timed_out) {
          kill_worker(job$pid)
          Sys.sleep(1)
        }
        if(alive && !timed_out) next
        outcome <- if(file.exists(job$task$result))
          tryCatch(readRDS(job$task$result),error=function(e)NULL) else NULL
        success <- !timed_out && !is.null(outcome) &&
          identical(outcome$status,'acquired') && valid_file(job$task$output)
        if(success) {
          record(job,'acquired',outcome=outcome)
          finished <- finished+1L
          active[[key]] <- NULL
          message('Completed ',key,' [',finished,'/',length(tasks),']')
        } else {
          status <- if(timed_out)'timeout' else if(is.null(outcome))'process_failed' else outcome$status
          detail <- if(timed_out)'Hard timeout' else if(is.null(outcome))
            paste('Worker exited without result. See:',job$stderr) else outcome$detail
          record(job,status,detail,outcome)
          part <- paste0(job$task$output,'.part.nc')
          if(file.exists(part)) {
            quarantine <- paste0(part,'.failed_',format(Sys.time(),'%Y%m%d%H%M%S'))
            if(!file.rename(part,quarantine)) stop('Cannot quarantine: ',part)
          }
          if(job$attempt<max_attempts) {
            Sys.sleep(retry_delay_seconds)
            active[[key]] <- launch(job$task,job$attempt+1L)
            message('Retry ',key,' attempt ',job$attempt+1L)
          } else {
            finished <- finished+1L
            active[[key]] <- NULL
            message('Recorded failure ',key,' [',finished,'/',length(tasks),']')
          }
        }
      }
    }
    cat('\nWINDOWS-NATIVE PARALLEL BATCH COMPLETE\n')
    last <- records[order(recorded_at),.SD[.N],by=member_key]
    print(last[, .N,by=status])
    cat('Audit: ',audit_file,'\n',sep='')
    cat('Worker stderr logs: ',state_dir,'\n',sep='')
  }
  
}
controller_main()
