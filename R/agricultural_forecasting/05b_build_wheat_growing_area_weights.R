# ============================================================
# 05b_build_wheat_growing_area_weights.R
# Independent wheat geography -> NASA POWER location/weight input
#
# Run from the repository root. No crop geography is invented.
# Provide a REAL wheat-specific polygon layer (GPKG or Shapefile)
# with a state_code field and documented source provenance.
# A generic cropland or paddock layer is NOT wheat-specific.
# ============================================================

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(data.table)
  library(digest)
})

root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
dir.create(root, recursive = TRUE, showWarnings = FALSE)
audit_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

# User-supplied, independently documented wheat-specific polygons.
# Preferred: an independent remote-sensing wheat classification or
# wheat-specific survey footprint, not ABARES outcome-derived weights.
source_file <- file.path(root, 'independent_wheat_polygons.gpkg')
source_layer <- NULL # NULL uses the first GPKG layer
source_name <- NA_character_ # REQUIRED: dataset title and producer
source_reference_year <- NA_integer_ # REQUIRED: year represented by map
source_available_date <- as.Date(NA) # REQUIRED: public availability date
source_url <- NA_character_ # REQUIRED: source landing page or DOI

# An approximate regular point sampling grid for NASA POWER requests.
# These are NOT claimed to coincide exactly with NASA native grid cells.
# In later BARRA work, aggregate the polygons on the actual BARRA grid.
longitude_step_deg <- 0.625
latitude_step_deg <- 0.5
longitude_origin <- 112
latitude_origin <- -44
min_weighted_area_km2 <- 0.01
required_states <- c('NSW','QLD','SA','VIC','WA')

output_locations <- file.path(root, 'independent_wheat_locations.csv')
output_weights <- file.path(root, 'wheat_cell_weights.csv')
output_audit <- file.path(audit_dir, 'independent_wheat_geography_grid_audit_v1.csv')
output_provenance <- file.path(audit_dir, 'independent_wheat_geography_provenance_v1.csv')

if (!file.exists(source_file)) {
  stop(paste0('Missing independently sourced wheat-specific polygon layer:\n  ',
              source_file, '\nDownload and inspect a genuine wheat-specific spatial layer, ',
              'then set source_name, source_reference_year, source_available_date, ',
              'and source_url in this script. No substitute coordinates are generated.'),
       call. = FALSE)
}
if (anyNA(c(source_name, as.character(source_reference_year),
            as.character(source_available_date), source_url)) ||
    !nzchar(source_name) || !nzchar(source_url)) {
  stop('Set all four source provenance fields before processing.', call. = FALSE)
}
if (source_available_date > Sys.Date()) stop('Source availability date is in the future')

wheat <- if (is.null(source_layer)) st_read(source_file, quiet=TRUE) else
  st_read(source_file, layer=source_layer, quiet=TRUE)
if (!'state_code' %in% names(wheat))
  stop('Wheat polygon layer must contain state_code. Spatial overlay with ',
       'a verified state boundary layer is required otherwise.')
if (is.na(st_crs(wheat))) stop('Wheat polygon CRS missing')
if (!all(st_geometry_type(wheat) %in% c('POLYGON','MULTIPOLYGON')))
  stop('Input must contain wheat polygons, not points or generic tabular records')
wheat$state_code <- toupper(trimws(as.character(wheat$state_code)))
if (anyNA(wheat$state_code) ||
    any(!wheat$state_code %in% required_states))
  stop('Invalid state_code in wheat polygon layer')
wheat <- st_make_valid(wheat)
wheat <- st_transform(wheat, 3577) # Australian Albers equal area
wheat <- wheat[!st_is_empty(wheat), ]
if (!nrow(wheat)) stop('No nonempty wheat polygons')

# Union polygons by state to prevent overlapping source polygons
# double-counting wheat exposure.
state_geoms <- lapply(required_states, function(state) {
  x <- wheat[wheat$state_code == state, ]
  if (!nrow(x)) stop('No wheat polygons for ', state)
  st_union(st_geometry(x))
})
names(state_geoms) <- required_states

# Build a regular lon/lat sampling grid covering the wheat footprint.
# Assign each cell to a state by intersected wheat area, not by
# centroid or by arbitrary state-boundary heuristics.
all_wheat <- st_as_sf(data.frame(state_code=required_states),
                      geometry=st_sfc(lapply(state_geoms, function(x) x[[1]]), crs=3577))
ll <- st_transform(all_wheat, 4326)
bbox <- st_bbox(ll)
lon_edges <- seq(longitude_origin + floor((bbox['xmin'] - longitude_origin) /
                                            longitude_step_deg) * longitude_step_deg,
                 longitude_origin + ceiling((bbox['xmax'] - longitude_origin) /
                                              longitude_step_deg) * longitude_step_deg,
                 by=longitude_step_deg)
lat_edges <- seq(latitude_origin + floor((bbox['ymin'] - latitude_origin) /
                                           latitude_step_deg) * latitude_step_deg,
                 latitude_origin + ceiling((bbox['ymax'] - latitude_origin) /
                                             latitude_step_deg) * latitude_step_deg,
                 by=latitude_step_deg)
if (length(lon_edges) < 2L || length(lat_edges) < 2L)
  stop('Invalid grid extent')

# Polygon grid in WGS84; intersect in Australian equal-area CRS.
# Explicitly align cells to configured origin, avoiding bbox shifts.
cell_index <- CJ(ix=seq_len(length(lon_edges)-1L),
                 iy=seq_len(length(lat_edges)-1L))
polys <- lapply(seq_len(nrow(cell_index)), function(i) {
  ix <- cell_index$ix[i]; iy <- cell_index$iy[i]
  x0 <- lon_edges[ix]; x1 <- lon_edges[ix+1L]
  y0 <- lat_edges[iy]; y1 <- lat_edges[iy+1L]
  st_polygon(list(matrix(c(x0,y0,x1,y0,x1,y1,x0,y1,x0,y0),
                         ncol=2, byrow=TRUE)))
})
grid <- st_sf(cell_index, geometry=st_sfc(polys, crs=4326))
grid <- st_transform(grid, 3577)

rows <- list()
for (state in required_states) {
  region <- all_wheat[all_wheat$state_code == state, ]
  candidates <- st_filter(grid, region)
  if (!nrow(candidates)) stop('No intersecting cells for ', state)
  clipped <- suppressWarnings(st_intersection(candidates, region))
  clipped$area_km2 <- as.numeric(st_area(clipped)) / 1e6
  area <- as.data.table(st_drop_geometry(clipped))
  area <- area[, .(wheat_area_km2=sum(area_km2)), by=.(ix,iy)]
  area <- area[wheat_area_km2 >= min_weighted_area_km2]
  if (!nrow(area)) stop('No positive wheat-weight cells for ', state)
  area[, `:=`(state_code=state,
              longitude=(lon_edges[ix] + lon_edges[ix+1L])/2,
              latitude=(lat_edges[iy] + lat_edges[iy+1L])/2)]
  # State-prefixed IDs allow separate state contributions even where a
  # coarse cell overlaps two states; requests can be de-duplicated later.
  area[, cell_id := sprintf('%s_g%04d_%04d', state, ix, iy)]
  area[, wheat_weight := wheat_area_km2 / sum(wheat_area_km2)]
  rows[[state]] <- area
}
locations <- rbindlist(rows, use.names=TRUE)
setorder(locations, state_code, ix, iy)
if (anyDuplicated(locations$cell_id)) stop('Duplicate grid cell IDs')
if (any(locations$wheat_weight <= 0) ||
    any(abs(locations[, sum(wheat_weight), by=state_code]$V1 - 1) > 1e-10))
  stop('Invalid state-normalised weights')

locations[, `:=`(
  geography_source=source_name,
  geography_reference_year=as.integer(source_reference_year),
  source_available_date=as.character(source_available_date))]

# IMPORTANT: source_available_date > forecast date means this mask is
# retrospective, not a legitimate as-issued forecasting predictor.
locations[, geography_available_for_2020_forecast :=
            source_available_date <= '2020-02-01']

fwrite(locations[, .(state_code,cell_id,latitude,longitude,wheat_weight,
                     geography_source,geography_reference_year,
                     source_available_date)], output_locations)
fwrite(locations[, .(state_code,cell_id,wheat_weight)], output_weights)

audit <- locations[, .(cells=.N,
                       total_wheat_area_km2=sum(wheat_area_km2),
                       min_weight=min(wheat_weight), max_weight=max(wheat_weight)),
                   by=state_code]
fwrite(audit, output_audit)
provenance <- data.table(source_file=source_file,
                         source_sha256=digest(file=source_file, algo='sha256', serialize=FALSE),
                         source_name=source_name, source_url=source_url,
                         source_reference_year=source_reference_year,
                         source_available_date=as.character(source_available_date),
                         geographic_interpretation='mapped wheat footprint, retrospective unless available at issue date',
                         weather_sampling_grid='regular 0.625 longitude x 0.5 latitude degrees; not NASA native grid',
                         epsg_area=3577,
                         longitude_step_deg=longitude_step_deg,
                         latitude_step_deg=latitude_step_deg)
fwrite(provenance, output_provenance)

cat('\nWHEAT GEOGRAPHY WEIGHTS COMPLETE\n')
print(audit)
cat('Locations:', output_locations, '\n')
cat('Weights:', output_weights, '\n')
cat('Historical availability must be checked before real-time hindcast claims.\n')
