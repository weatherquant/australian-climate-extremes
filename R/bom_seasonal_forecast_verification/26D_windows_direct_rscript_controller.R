# ============================================================
# 26D_windows_direct_rscript_controller.R
# Windows-native Rscript workers, no callr, processx or PowerShell.
# First run: four missing members, two workers. STOP script 26/26C first.
# Launch via system2(Rscript.exe, wait=FALSE); worker writes its PID.
# Timeouts enforced via Windows taskkill /PID /T /F.
# Run from australian-climate-extremes repository root.
# ============================================================

# SETTINGS
max_workers <- 2L
max_new_members <- 50L       # Change to Inf only after four-member success
wall_timeout_seconds <- 180L
max_attempts <- 2L
poll_seconds <- 2

worker <- function(task_path) {
  suppressPackageStartupMessages({library(ncdf4);library(digest)})
  task <- readRDS(task_path)
  writeLines(as.character(Sys.getpid()),task$pid_file)
  part <- paste0(task$output,'.part.nc')
  result <- tryCatch(local({
    if(file.exists(task$output) || file.exists(part)) stop('Output or partial already exists')
    src <- nc_open(task$url)
    on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
    v <- src$var$pr
    if(is.null(v) || !identical(vapply(v$dim,function(d)d$name,character(1)),
                                c('lon','lat','time'))) stop('Unexpected pr schema')
    units <- as.character(v$units)
    factor <- if(identical(units,'kg m-2 s-1')) 86400 else
      if(units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',units)
    lon <- as.numeric(src$dim$lon$vals);lat <- as.numeric(src$dim$lat$vals)
    if(length(lon)!=432L || length(lat)!=324L ||
       any(!is.finite(lon)) || any(!is.finite(lat)) ||
       any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Invalid native grid')
    add_months <- function(date,n) {
      y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
      k <- y*12L+m-1L+n
      as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
    }
    targets <- add_months(as.Date(task$origin),1:3)
    tu <- src$dim$time$units
    base <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
    if(!grepl('^days since ',tu) || is.na(as.Date(base))) stop('Bad time units')
    cal <- ncatt_get(src,'time','calendar')
    if(isTRUE(cal$hasatt) && !cal$value %in%
       c('standard','gregorian','proleptic_gregorian')) stop('Unsupported calendar')
    dates <- as.Date(base)+floor(as.numeric(src$dim$time$vals))
    months <- as.Date(format(dates,'%Y-%m-01'))
    if(anyDuplicated(months)) stop('Duplicate valid months')
    idx <- match(targets,months)
    if(anyNA(idx)) stop('Missing valid months')
    xd <- ncdim_def('lon','degrees_east',lon)
    yd <- ncdim_def('lat','degrees_north',lat)
    td <- ncdim_def('time','days since 1981-01-01',
                    as.numeric(targets-as.Date('1981-01-01')))
    rv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),
                    missval=1e20,prec='float',compression=2)
    out <- nc_create(part,list(rv),force_v4=TRUE)
    output_open <- TRUE
    on.exit({if(output_open)try(nc_close(out),silent=TRUE)},add=TRUE)
    ncatt_put(out,0,'source_url',task$url)
    ncatt_put(out,0,'source_units',units)
    ncatt_put(out,0,'forecast_origin',task$origin)
    ncatt_put(out,0,'initialisation_date',task$initialisation)
    ncatt_put(out,0,'ensemble_member',task$member)
    ncatt_put(out,0,'native_grid','432 x 324 global raw ACCESS-S2; no regridding')
    missing <- 0L;tiles <- 0L
    for(j0 in seq.int(1L,324L,by=64L)) {
      nj <- min(64L,324L-j0+1L)
      for(i0 in seq.int(1L,432L,by=64L)) {
        ni <- min(64L,432L-i0+1L)
        cube <- array(NA_real_,c(ni,nj,3L))
        for(k in 1:3) {
          z <- ncvar_get(src,'pr',start=c(i0,j0,idx[k]),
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
    nc_sync(out);nc_close(out);output_open <- FALSE
    if(!file.rename(part,task$output)) stop('Cannot promote completed output')
    list(status='acquired',detail='',tiles=tiles,missing_values=missing,
         bytes=as.numeric(file.info(task$output)$size),
         sha256=digest(file=task$output,algo='sha256',serialize=FALSE))
  }),error=function(e) list(status='failed',detail=conditionMessage(e),
                            tiles=NA_integer_,missing_values=NA_integer_,
                            bytes=NA_real_,sha256=NA_character_))
  saveRDS(result,paste0(task$result_file,'.writing'))
  if(!file.rename(paste0(task$result_file,'.writing'),task$result_file))
    stop('Cannot publish result')
}

args <- commandArgs(trailingOnly=TRUE)
if(length(args)==2L && identical(args[1],'--worker')) {
  worker(args[2])
} else {
  controller <- function() {
    suppressPackageStartupMessages({library(data.table);library(ncdf4);library(digest)})
    if(.Platform$OS.type!='windows') stop('Windows required')
    if(max_workers<1L || max_workers>4L) stop('Use 1-4 workers')
    root <- 'bom_seasonal_forecast_verification'
    tab <- file.path('tables',root)
    out <- file.path('data-raw',root,'access_s2_multiseason_1981_2018')
    state <- file.path(tab,'multiseason_direct_rscript')
    dir.create(state,recursive=TRUE,showWarnings=FALSE)
    script <- normalizePath('R/bom_seasonal_forecast_verification/26D_windows_direct_rscript_controller.R',
                            winslash='/',mustWork=TRUE)
    rscript <- normalizePath(file.path(R.home('bin'),'Rscript.exe'),
                             winslash='/',mustWork=TRUE)
    manifest_path <- file.path(tab,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
    if(!file.exists(manifest_path)) stop('Run script 23 first')
    lock <- file.path(state,'controller.lock')
    if(!dir.create(lock,showWarnings=FALSE))
      stop('Controller lock exists. Ensure old controller stopped before removing: ',lock)
    on.exit(unlink(lock,recursive=TRUE),add=TRUE)
    m <- fread(manifest_path)
    if(any(!m$listed) || anyNA(m$dataset_path)) stop('Incomplete manifest')
    m[,`:=`(forecast_origin=as.Date(forecast_origin),
            initialisation_date=as.Date(initialisation_date))]
    m[,key:=sprintf('%04d%02d_%s_%s',origin_year,origin_month,
                    format(initialisation_date,'%Y%m%d'),member_filename)]
    if(anyDuplicated(m,by='key')) stop('Duplicate keys')
    setorder(m,origin_year,origin_month,initialisation_date,member_filename)
    m[,output:=file.path(out,paste0('raw_pr_native_',key,'_three_months.nc'))]
    valid <- function(f) {
      if(!file.exists(f)) return(FALSE)
      nc <- tryCatch(nc_open(f),error=function(e)NULL)
      if(is.null(nc)) return(FALSE)
      on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
      'rainfall_mm' %in% names(nc$var) &&
        identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L))
    }
    message('Checking existing completed files...')
    done <- vapply(m$output,valid,logical(1))
    if(any(file.exists(m$output)&!done)) stop('Invalid existing final files; inspect first')
    queue <- m[!done]
    if(is.finite(max_new_members)) queue <- head(queue,as.integer(max_new_members))
    message('Existing valid: ',sum(done),'; queued now: ',nrow(queue))
    if(!nrow(queue)) return(invisible(NULL))
    tasks <- lapply(seq_len(nrow(queue)),function(i) {
      z <- queue[i]
      t <- list(key=z$key,output=z$output,
                url=paste0('https://thredds.nci.org.au/thredds/dodsC/',z$dataset_path),
                origin=as.character(z$forecast_origin),
                initialisation=as.character(z$initialisation_date),member=z$member_filename,
                origin_year=z$origin_year,origin_month=z$origin_month,
                result_file=file.path(state,paste0(z$key,'.result.rds')),
                pid_file=file.path(state,paste0(z$key,'.pid')),
                task_file=file.path(state,paste0(z$key,'.task.rds')))
      saveRDS(t,t$task_file);t
    })
    # Preserve interrupted partials only when old controllers have stopped.
    for(t in tasks) {
      p <- paste0(t$output,'.part.nc')
      if(file.exists(p)) {
        q <- paste0(p,'.interrupted_',format(Sys.time(),'%Y%m%d%H%M%S'))
        if(!file.rename(p,q)) stop('Cannot quarantine ',p)
        message('Preserved orphaned partial: ',q)
      }
    }
    # Launch directly through system2: no PowerShell and no callr.
    launch <- function(t,attempt) {
      if(file.exists(t$pid_file)) unlink(t$pid_file)
      if(file.exists(t$result_file)) unlink(t$result_file)
      logfile <- file.path(state,paste0(t$key,'_attempt',attempt,'.stdout.log'))
      errlog <- file.path(state,paste0(t$key,'_attempt',attempt,'.stderr.log'))
      system2(rscript,
              args=c('--vanilla',shQuote(script), '--worker',shQuote(normalizePath(t$task_file,winslash='/'))),
              wait=FALSE,stdout=logfile,stderr=errlog)
      list(task=t,attempt=attempt,start=Sys.time(),log=logfile,errlog=errlog)
    }
    pid_alive <- function(pid) {
      txt <- suppressWarnings(system2('tasklist.exe',
                                      args=c('/FI',shQuote(paste('PID eq',pid)),'/FO','CSV','/NH'),
                                      stdout=TRUE,stderr=TRUE))
      any(grepl(paste0('"',pid,'"'),txt,fixed=TRUE))
    }
    stop_pid <- function(pid) {
      suppressWarnings(system2('taskkill.exe',args=c('/PID',as.character(pid),'/T','/F'),
                               stdout=TRUE,stderr=TRUE))
    }
    audit_path <- file.path(state,'acquisition_audit.csv')
    audit <- if(file.exists(audit_path)) fread(audit_path) else data.table()
    record <- function(job,status,detail='',outcome=NULL) {
      r <- data.table(member_key=job$task$key,status=status,attempt=job$attempt,
                      elapsed_seconds=as.numeric(difftime(Sys.time(),job$start,units='secs')),
                      error_detail=detail,log_file=job$log,
                      bytes=if(is.null(outcome))NA_real_ else outcome$bytes,
                      sha256=if(is.null(outcome))NA_character_ else outcome$sha256,
                      missing_values=if(is.null(outcome))NA_real_ else outcome$missing_values)
      audit <<- rbindlist(list(audit,r),fill=TRUE)
      fwrite(audit,audit_path)
    }
    active <- list();next_i <- 1L;finished <- 0L
    while(next_i<=length(tasks) || length(active)) {
      while(length(active)<max_workers && next_i<=length(tasks)) {
        t <- tasks[[next_i]]
        active[[t$key]] <- launch(t,1L)
        message('Started ',t$key)
        next_i <- next_i+1L
      }
      Sys.sleep(poll_seconds)
      for(key in names(active)) {
        job <- active[[key]]
        elapsed <- as.numeric(difftime(Sys.time(),job$start,units='secs'))
        pid <- if(file.exists(job$task$pid_file))
          suppressWarnings(as.integer(readLines(job$task$pid_file,warn=FALSE)[1])) else NA_integer_
        if(is.na(pid)) {
          if(elapsed<20) next
          status <- 'startup_failed';detail <- paste('No PID file; see',job$errlog)
          outcome <- NULL
        } else {
          alive <- pid_alive(pid)
          if(alive && elapsed<=wall_timeout_seconds) next
          timed_out <- alive && elapsed>wall_timeout_seconds
          if(timed_out) {stop_pid(pid);Sys.sleep(1)}
          outcome <- if(file.exists(job$task$result_file))
            tryCatch(readRDS(job$task$result_file),error=function(e)NULL) else NULL
          status <- if(timed_out)'timeout' else if(is.null(outcome))'process_failed' else outcome$status
          detail <- if(timed_out)'Hard timeout' else if(is.null(outcome))
            paste('No result; see',job$errlog) else outcome$detail
        }
        success <- identical(status,'acquired') && valid(job$task$output)
        if(success) {
          record(job,'acquired',outcome=outcome)
          finished <- finished+1L;active[[key]] <- NULL
          message('Completed ',key,' [',finished,'/',length(tasks),']')
        } else {
          record(job,status,detail,outcome)
          p <- paste0(job$task$output,'.part.nc')
          if(file.exists(p)) {
            q <- paste0(p,'.failed_',format(Sys.time(),'%Y%m%d%H%M%S'))
            if(!file.rename(p,q)) stop('Cannot quarantine ',p)
          }
          if(job$attempt<max_attempts && status!='startup_failed') {
            active[[key]] <- launch(job$task,job$attempt+1L)
            message('Retry ',key)
          } else {
            finished <- finished+1L;active[[key]] <- NULL
            message('Recorded failure ',key,' [',finished,'/',length(tasks),']')
          }
        }
      }
    }
    cat('\nDIRECT RSCRIPT PARALLEL TEST COMPLETE\n')
    print(audit[, .SD[.N],by=member_key][, .N,by=status])
    cat('Audit: ',audit_path,'\n',sep='')
  }
  controller()
}
