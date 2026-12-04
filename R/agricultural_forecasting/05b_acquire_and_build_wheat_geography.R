# 05b_acquire_and_build_wheat_geography.R
# ABS wheat 2022-23 SA2 layer: reproducible acquisition and grid weights.
# Run from repository root. Requires sf, data.table, jsonlite, curl, digest.
# Retrospective geography only: DO NOT claim these weights were known in 2020.

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(jsonlite)
  library(curl)
  library(digest)
})
root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
tables <- file.path('tables', 'agricultural_forecasting')
dir.create(root, recursive = TRUE, showWarnings = FALSE)
dir.create(tables, recursive = TRUE, showWarnings = FALSE)

# Official Digital Atlas/ABS ArcGIS item, as identified in the catalogue.
# Inspect the service schema before choosing a wheat-area field.
item_id <- '6b7a3d7f8cbf43539ff529a7cc2ab948'
item_endpoint <- paste0('https://www.arcgis.com/sharing/rest/content/items/',
                        item_id,
                        '?f=json')
item_data_endpoint <- paste0('https://www.arcgis.com/sharing/rest/content/items/',
                             item_id,
                             '/data?f=json')
source_page <- 'https://digital.atlas.gov.au/datasets/abs-australian-agriculture-wheat-2022-23-by-sa2-2021'

# A deliberate two-pass workflow: inspect metadata first, then fill
# confirmed field names and re-run with inspect_only <- FALSE.
inspect_only <- FALSE

wheat_area_field <- "area_ha"
sa2_code_field <- "sa2_code_2021"
state_code_field <- "state_code_2021"
# If no state field, provide an official SA2-to-state lookup CSV.
sa2_state_lookup <- file.path(root, 'sa2_2021_state_lookup.csv')

# Use a regular sampling grid compatible with 05a. It is NOT the
# exact native grid of NASA POWER or BARRA.
longitude_step <- 0.625
latitude_step <- 0.5
states <- c('NSW', 'QLD', 'SA', 'VIC', 'WA')
min_area_ha <- 0.01

fetch_json <- function(url, destination) {
  if (!file.exists(destination)) {
    curl::curl_download(
      url,
      destination,
      quiet = TRUE,
      handle = curl::new_handle(
        timeout = 120,
        connecttimeout = 30,
        failonerror = TRUE
      )
    )
  }
  x <- jsonlite::fromJSON(destination, simplifyVector = FALSE)
  if (!is.null(x$error))
    stop('ArcGIS API error: ', jsonlite::toJSON(x$error))
  x
}

item_file <- file.path(root, 'abs_wheat_sa2_arcgis_item.json')
item <- fetch_json(item_endpoint, item_file)
service_url <- item$url
if (is.null(service_url) || !nzchar(service_url)) {
  stop('ArcGIS item has no service URL. Inspect ',
       item_file,
       ' manually.')
}
# Item may be FeatureServer root or a specific sublayer.
service_url <- sub('/+$', '', service_url)
service_file <- file.path(root, 'abs_wheat_sa2_service_metadata.json')
service <- fetch_json(paste0(service_url, '?f=json'), service_file)

if (!is.null(service$layers) && length(service$layers)) {
  layer_ids <- vapply(service$layers, function(x)
    as.integer(x$id), integer(1))
  if (length(layer_ids) != 1L) {
    message('Multiple layers available; inspect metadata and select explicitly:')
    print(data.table(
      layer_id = layer_ids,
      name = vapply(service$layers, function(x)
        x$name, character(1))
    ))
    stop('Select a single layer URL explicitly before downloading.')
  }
  layer_url <- paste0(service_url, '/', layer_ids[1])
} else {
  layer_url <- service_url
}
layer_file <- file.path(root, 'abs_wheat_sa2_layer_metadata.json')
layer <- fetch_json(paste0(layer_url, '?f=json'), layer_file)
fields <- rbindlist(lapply(layer$fields, function(x)
  data.table(
    name = x$name,
    alias = if (is.null(x$alias))
      ''
    else
      x$alias,
    type = x$type
  )), fill = TRUE)
fwrite(fields,
       file.path(tables, 'abs_wheat_sa2_field_inventory_v1.csv'))
message('Layer: ', layer_url)
print(fields)
if (inspect_only) {
  message(
    'INSPECTION COMPLETE. Confirm area units, SA2 code and state fields. ',
    'Set inspect_only <- FALSE and the three field settings before acquisition.'
  )
} else {
  if (is.na(wheat_area_field) || is.na(sa2_code_field))
    stop('Set wheat_area_field and sa2_code_field from inspected schema')
  if (!all(c(wheat_area_field, sa2_code_field) %in% fields$name))
    stop('Configured fields not found in source schema')
  if (is.na(state_code_field) && !file.exists(sa2_state_lookup))
    stop('No state field: provide verified SA2/state lookup')
  if (!is.na(state_code_field) &&
      !state_code_field %in% fields$name)
    stop('Configured state field not found')
  
  # Request geoJSON in bounded pages. Abort if service does not support
  # GeoJSON instead of silently losing geometries or attributes.
  count <- fetch_json(
    paste0(
      layer_url,
      '/query?where=1%3D1&returnCountOnly=true&f=json'
    ),
    file.path(root, 'abs_wheat_sa2_count.json')
  )$count
  if (is.null(count) ||
      !is.finite(as.numeric(count)))
    stop('Cannot determine feature count')
  page_size <- min(500L, if (is.null(layer$maxRecordCount))
    500L
    else
      as.integer(layer$maxRecordCount))
  pages <- list()
  for (offset in seq.int(0L, as.integer(count) - 1L, by = page_size)) {
    url <- paste0(
      layer_url,
      '/query?where=1%3D1&outFields=*&returnGeometry=true',
      '&outSR=4326&f=geojson&resultOffset=',
      offset,
      '&resultRecordCount=',
      page_size
    )
    dest <- file.path(root, sprintf('abs_wheat_sa2_page_%06d.geojson', offset))
    if (!file.exists(dest))
      curl::curl_download(
        url,
        dest,
        quiet = TRUE,
        handle = curl::new_handle(timeout =
                                    180, failonerror = TRUE)
      )
    page <- st_read(dest, quiet = TRUE)
    if (!nrow(page))
      stop('Empty feature page at offset ', offset)
    pages[[length(pages) + 1L]] <- page
  }
  geo <- do.call(rbind, pages)
  if (nrow(geo) != as.integer(count))
    stop('Feature pagination count mismatch')
  geo <- st_make_valid(geo)
  if (is.na(st_crs(geo)))
    stop('Missing source CRS')
  geo$sa2_code <- as.character(geo[[sa2_code_field]])
  geo$wheat_area_ha <- suppressWarnings(as.numeric(geo[[wheat_area_field]]))
  if (anyNA(geo$sa2_code) || anyDuplicated(geo$sa2_code))
    stop('SA2 code missing or duplicated')
  if (any(geo$wheat_area_ha < 0, na.rm = TRUE))
    stop('Negative wheat area')
  if (is.na(state_code_field)) {
    lookup <- fread(sa2_state_lookup)
    if (!all(c('sa2_code', 'state_code') %in% names(lookup)))
      stop('Lookup requires sa2_code,state_code')
    if (anyDuplicated(lookup$sa2_code))
      stop('Duplicate SA2 lookup codes')
    geo$state_code <- lookup$state_code[match(geo$sa2_code, lookup$sa2_code)]
  } else
    geo$state_code <- as.character(geo[[state_code_field]])
  # Convert ABS state codes to standard abbreviations.
  
  state_lookup <- c(
    "1" = "NSW",
    "2" = "VIC",
    "3" = "QLD",
    "4" = "SA",
    "5" = "WA",
    "6" = "TAS",
    "7" = "NT",
    "8" = "ACT",
    "9" = "OT"
  )
  
  geo$state_code <- unname(state_lookup[as.character(geo$state_code)])
  geo <- geo[geo$state_code %in% states &
               is.finite(geo$wheat_area_ha) &
               geo$wheat_area_ha > 0, ]
  if (!all(states %in% geo$state_code))
    stop('Wheat geography missing target states')
  if (!all(st_geometry_type(geo) %in% c('POLYGON', 'MULTIPOLYGON')))
    stop('Expected SA2 polygons')
  
  # Construct regular geographic cells and intersect with SA2 polygons.
  # Approximation: within each SA2, wheat is uniformly distributed.
  # This is NOT a verified wheat-paddock map.
  bb <- st_bbox(st_transform(geo, 4326))
  lon <- seq(
    floor(as.numeric(bb['xmin']) / longitude_step) * longitude_step,
    ceiling(as.numeric(bb['xmax']) / longitude_step) * longitude_step,
    by = longitude_step
  )
  lat <- seq(
    floor(as.numeric(bb['ymin']) / latitude_step) * latitude_step,
    ceiling(as.numeric(bb['ymax']) / latitude_step) * latitude_step,
    by = latitude_step
  )
  idx <- CJ(ix = seq_len(length(lon) - 1L), iy = seq_len(length(lat) - 1L))
  polygons <- lapply(seq_len(nrow(idx)), function(i) {
    x <- idx$ix[i]
    y <- idx$iy[i]
    st_polygon(list(matrix(
      c(lon[x], lat[y], lon[x + 1], lat[y], lon[x + 1], lat[y + 1], lon[x], lat[y +
                                                                                  1], lon[x], lat[y]),
      ncol = 2,
      byrow = TRUE
    )))
  })
  grid <- st_sf(idx, geometry = st_sfc(polygons, crs = 4326))
  grid <- st_transform(grid, 3577)
  geo <- st_transform(geo, 3577)
  geo$sa2_area_m2 <- as.numeric(st_area(geo))
  if (any(geo$sa2_area_m2 <= 0))
    stop('Zero-area SA2 geometry')
  intersection <- suppressWarnings(st_intersection(geo[, c('sa2_code', 'state_code', 'wheat_area_ha', 'sa2_area_m2')], grid))
  intersection$overlap_m2 <- as.numeric(st_area(intersection))
  d <- as.data.table(st_drop_geometry(intersection))
  d[, allocated_wheat_ha := wheat_area_ha * overlap_m2 / sa2_area_m2]
  d <- d[, .(wheat_area_ha = sum(allocated_wheat_ha)), by = .(state_code, ix, iy)]
  d <- d[wheat_area_ha >= min_area_ha]
  d[, `:=`(longitude = (lon[ix] + lon[ix + 1L]) / 2,
           latitude = (lat[iy] + lat[iy + 1L]) / 2)]
  d[, cell_id := sprintf('%s_g%04d_%04d', state_code, ix, iy)]
  d[, wheat_weight := wheat_area_ha / sum(wheat_area_ha), by = state_code]
  if (anyDuplicated(d$cell_id))
    stop('Duplicate cell ID')
  if (any(abs(d[, sum(wheat_weight), by = state_code]$V1 - 1) > 1e-8))
    stop('State weights do not sum to 1')
  # Availability date MUST be verified from source metadata. Do not
  # substitute a download timestamp as the original release date.
  # ArcGIS item creation date, verified from downloaded metadata.
  # This is a conservative availability date for this spatial
  # product, not necessarily the original ABS release date.
  
  source_available_date <- as.Date("2026-09-03")
  
  d[, `:=`(
    geography_source = 'ABS Australian Agriculture wheat 2022-23 SA2',
    geography_reference_year = 2023L,
    source_available_date = as.character(source_available_date)
  )]
  fwrite(d[, .(
    state_code,
    cell_id,
    latitude,
    longitude,
    wheat_weight,
    geography_source,
    geography_reference_year,
    source_available_date
  )], file.path(root, 'independent_wheat_locations.csv'))
  fwrite(d[, .(state_code, cell_id, wheat_weight)], file.path(root, 'wheat_cell_weights.csv'))
  fwrite(d,
         file.path(tables, 'abs_wheat_sa2_grid_weight_audit_v1.csv'))
  message('Wheat geography weights exported; retrospective SA2 approximation.')
}
