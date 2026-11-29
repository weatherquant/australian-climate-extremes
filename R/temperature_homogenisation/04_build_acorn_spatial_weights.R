# ============================================================
# 04_build_acorn_spatial_weights.R
#
# Build fixed Australia-clipped Voronoi area weights for the 112
# ACORN-SAT v2.3 locations.
#
# Outputs:
#   data-derived/temperature_homogenisation/
#     acorn_spatial_weights_v2.3.parquet
#     acorn_voronoi_cells_v2.3.gpkg
#
#   tables/temperature_homogenisation/
#     acorn_spatial_weight_validation_v2.3.csv
#     acorn_spatial_weight_concentration_v2.3.csv
#     acorn_spatial_weights_v2.3.csv
#     acorn_spatial_low_neighbour_cells_v2.3.csv
#
# Scientific role:
#   Each fixed ACORN location represents the part of the Australian
#   land domain closer to that location than to any other ACORN
#   location. The resulting weight is a sampling-representation weight,
#   not a claim that one station directly observes every point in its
#   cell.
# ============================================================

# ============================================================
# Configuration
# ============================================================

station_metadata_file <- file.path("data-derived", "station_metadata", "adam_stations.parquet")

paired_annual_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_raw_homogenised_paired_annual_v2.3.parquet"
)

analysis_domain_file <- file.path(
  "data-derived",
  "rainfall",
  "spatial_extremes",
  "rainfall_spatial_analysis_domain.gpkg"
)

output_dir <- file.path("data-derived", "temperature_homogenisation")

table_output_dir <- file.path("tables", "temperature_homogenisation")

weights_output_file <- file.path(output_dir, "acorn_spatial_weights_v2.3.parquet")

cells_output_file <- file.path(output_dir, "acorn_voronoi_cells_v2.3.gpkg")

analysis_crs <- 3577L
geographic_crs <- 4326L

# Controlled simplification used only for computational geometry.
# EPSG:3577 units are metres.
domain_simplification_tolerance_m <- 1000

# Maximum acceptable relative change in domain area introduced by
# simplification. 0.001 = 0.1%.
maximum_domain_area_change_fraction <- 0.001

# A buffered envelope ensures every Voronoi polygon extends beyond the
# Australian land boundary before clipping.
voronoi_envelope_buffer_km <- 1000

# Numerical tolerances used only for validation.
weight_sum_tolerance <- 1e-10
relative_area_tolerance <- 1e-8
station_cell_distance_tolerance_m <- 1

# Maximum displacement allowed when validating station locations
# against the computationally simplified land boundary.
#
# The authoritative unsimplified domain remains unchanged.
simplified_domain_station_tolerance_m <- 250

# ============================================================
# Packages
# ============================================================

required_packages <- c("data.table", "arrow", "sf")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script.",
    call. = FALSE
  )
}

library(data.table)
library(arrow)
library(sf)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)

if (!file.exists(station_metadata_file)) {
  stop("Station metadata file not found: ",
       station_metadata_file,
       call. = FALSE)
}

if (!file.exists(paired_annual_file)) {
  stop("Paired annual ACORN file not found: ",
       paired_annual_file,
       call. = FALSE)
}

if (!file.exists(analysis_domain_file)) {
  stop(
    "Validated rainfall spatial-analysis domain not found: ",
    analysis_domain_file,
    call. = FALSE
  )
}

# ============================================================
# Helpers
# ============================================================

resolve_column <- function(candidates, available, label) {
  found <- candidates[candidates %in% available]
  
  if (length(found) == 0L) {
    stop(
      "Could not identify ",
      label,
      ". Available columns: ",
      paste(available, collapse = ", "),
      call. = FALSE
    )
  }
  
  found[[1L]]
}

safe_make_valid <- function(x) {
  x <- sf::st_make_valid(x)
  x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
  x
}

# ============================================================
# Identify the 112 ACORN locations and coordinates
# ============================================================

annual <- as.data.table(read_parquet(paired_annual_file))
metadata <- as.data.table(read_parquet(station_metadata_file))

required_annual_columns <- c("acorn_station_number", "station_name")

missing_annual_columns <- setdiff(required_annual_columns, names(annual))

if (length(missing_annual_columns) > 0L) {
  stop(
    "Paired annual product is missing: ",
    paste(missing_annual_columns, collapse = ", "),
    call. = FALSE
  )
}

station_id_column <- resolve_column(
  c("station_number", "station_id", "site_number"),
  names(metadata),
  "station identifier"
)

latitude_column <- resolve_column(c("latitude", "lat", "station_latitude"),
                                  names(metadata),
                                  "latitude")

longitude_column <- resolve_column(c("longitude", "lon", "long", "station_longitude"),
                                   names(metadata),
                                   "longitude")

state_column <- resolve_column(c("state", "state_code", "state_abbreviation"),
                               names(metadata),
                               "state")

station_names <- unique(annual[!is.na(acorn_station_number), .(
  acorn_station_number = as.character(acorn_station_number),
  station_name = as.character(station_name)
)])

# Defensive canonicalisation in case station_name varies on a small
# number of annual rows.
station_names <- station_names[!is.na(station_name) &
                                 nzchar(station_name), .N, by = .(acorn_station_number, station_name)][order(acorn_station_number, -N, station_name)][, .SD[1L], by = acorn_station_number][, .(acorn_station_number, station_name)]

if (nrow(station_names) != 112L) {
  stop("Expected 112 canonical ACORN locations but found ",
       nrow(station_names),
       ".",
       call. = FALSE)
}

metadata_core <- metadata[, .(
  acorn_station_number = as.character(get(station_id_column)),
  latitude = as.numeric(get(latitude_column)),
  longitude = as.numeric(get(longitude_column)),
  state = as.character(get(state_column))
)]

metadata_core <- metadata_core[acorn_station_number %in% station_names$acorn_station_number]

metadata_duplicate_ids <- metadata_core[, .N, by = acorn_station_number][N > 1L]

if (nrow(metadata_duplicate_ids) > 0L) {
  stop("Station metadata contains duplicated rows for ACORN identifiers.",
       call. = FALSE)
}

stations <- metadata_core[station_names, on = "acorn_station_number"]

missing_coordinates <- stations[!is.finite(latitude) |
                                  !is.finite(longitude)]

if (nrow(missing_coordinates) > 0L) {
  fwrite(
    missing_coordinates,
    file.path(
      table_output_dir,
      "acorn_spatial_weights_missing_coordinates.csv"
    )
  )
  
  stop(nrow(missing_coordinates),
       " ACORN locations lack valid coordinates.",
       call. = FALSE)
}

if (anyDuplicated(stations[, .(longitude, latitude)]) > 0L) {
  duplicate_coordinates <- stations[, .N, by = .(longitude, latitude)][N > 1L]
  
  fwrite(
    duplicate_coordinates,
    file.path(
      table_output_dir,
      "acorn_spatial_weights_duplicate_coordinates.csv"
    )
  )
  
  stop("Two or more ACORN locations have identical coordinates.",
       call. = FALSE)
}

stations_sf <- st_as_sf(
  stations,
  coords = c("longitude", "latitude"),
  crs = geographic_crs,
  remove = FALSE
)

stations_equal_area <- st_transform(stations_sf, analysis_crs)

# ============================================================
# Load the validated Australian spatial-analysis domain
#
# Reuse the same domain previously validated for the rainfall
# spatial-extremes analysis. This avoids inconsistencies caused by
# generalized external coastlines and ensures both projects use the
# same Australian land-area convention.
# ============================================================

domain_layers <- sf::st_layers(analysis_domain_file)$name


if (length(domain_layers) == 0L) {
  stop("No spatial layers found in ", analysis_domain_file, ".", call. = FALSE)
}


message("Available analysis-domain layers: ",
        paste(domain_layers, collapse = ", "))


# The validated rainfall domain is expected to contain one analysis
# layer. If additional layers are later added, prefer a layer whose
# name explicitly identifies the analysis domain.

preferred_domain_layer <- domain_layers[grepl("analysis.*domain|domain", domain_layers, ignore.case = TRUE)]


if (length(preferred_domain_layer) == 0L) {
  selected_domain_layer <-
    domain_layers[1L]
  
} else {
  selected_domain_layer <-
    preferred_domain_layer[1L]
}


message("Reading analysis-domain layer: ", selected_domain_layer)


australia_domain <- sf::st_read(analysis_domain_file, layer = selected_domain_layer, quiet = TRUE)


if (nrow(australia_domain) == 0L) {
  stop("The validated rainfall analysis-domain layer contains no features.",
       call. = FALSE)
}


if (is.na(sf::st_crs(australia_domain))) {
  stop("The validated rainfall analysis domain has no coordinate reference system.",
       call. = FALSE)
}


# ============================================================
# Prepare the validated Australian analysis domain
# ============================================================

australia_domain <- sf::st_transform(australia_domain, analysis_crs)


if (nrow(australia_domain) != 1L) {
  stop(
    "Expected the validated rainfall analysis-domain layer to contain ",
    "exactly one dissolved feature, but found ",
    nrow(australia_domain),
    ".",
    call. = FALSE
  )
}


domain_geometry <- sf::st_geometry(australia_domain)


if (any(sf::st_is_empty(domain_geometry))) {
  stop("The validated rainfall analysis domain has empty geometry.",
       call. = FALSE)
}


domain_validity <- sf::st_is_valid(domain_geometry, reason = TRUE)


if (!all(domain_validity == "Valid Geometry")) {
  stop(
    "The previously validated rainfall domain is not geometrically valid: ",
    paste(unique(domain_validity), collapse = "; "),
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Original validated-domain area
# ------------------------------------------------------------

domain_area_original_km2 <- as.numeric(sf::st_area(australia_domain)) /
  1e6


if (!is.finite(domain_area_original_km2) ||
    domain_area_original_km2 <= 0) {
  stop("Original validated Australian analysis-domain area is invalid.",
       call. = FALSE)
}


# ============================================================
# Controlled simplification for computational geometry
#
# The original rainfall domain remains authoritative.
#
# The simplified copy is used only for:
#
#   - station containment checks;
#   - Voronoi clipping;
#   - cell-area calculation.
#
# A 1-km tolerance is small relative to the spatial scale represented
# by a 112-location national network, but greatly reduces detailed
# coastline complexity.
# ============================================================

message(
  "Simplifying analysis domain with tolerance ",
  domain_simplification_tolerance_m,
  " m..."
)


domain_clip <- sf::st_simplify(australia_domain,
                               dTolerance =
                                 domain_simplification_tolerance_m,
                               preserveTopology =
                                 TRUE)


if (any(sf::st_is_empty(domain_clip))) {
  stop("Controlled simplification produced empty domain geometry.",
       call. = FALSE)
}


simplified_validity <- sf::st_is_valid(domain_clip, reason = TRUE)


if (!all(simplified_validity == "Valid Geometry")) {
  stop(
    "Controlled domain simplification produced invalid geometry: ",
    paste(unique(simplified_validity), collapse = "; "),
    call. = FALSE
  )
}


domain_area_simplified_km2 <- as.numeric(sf::st_area(domain_clip)) /
  1e6


domain_area_change_km2 <-
  domain_area_simplified_km2 -
  domain_area_original_km2


domain_area_change_fraction <-
  domain_area_change_km2 /
  domain_area_original_km2


message(
  sprintf(
    paste0(
      "Original domain area:   %.2f km2\n",
      "Simplified domain area: %.2f km2\n",
      "Area difference:        %.2f km2\n",
      "Relative difference:    %.6f%%"
    ),
    domain_area_original_km2,
    domain_area_simplified_km2,
    domain_area_change_km2,
    100 *
      domain_area_change_fraction
  )
)


if (abs(domain_area_change_fraction) >
    maximum_domain_area_change_fraction) {
  stop(sprintf(
    paste0(
      "Domain simplification changed Australian land area by %.4f%%, ",
      "exceeding the allowed %.4f%% tolerance."
    ),
    100 *
      abs(domain_area_change_fraction),
    100 *
      maximum_domain_area_change_fraction
  ),
  call. = FALSE)
}


# From this point, domain_clip is the computational clipping domain.
# domain_area_original_km2 remains the authoritative reference area.

domain_area_km2 <-
  domain_area_simplified_km2


# ============================================================
# Validate ACORN locations against the established project domain
# ============================================================

# First validate against the authoritative, unsimplified domain.
# Every ACORN station must genuinely lie within that domain.

station_distance_to_original_domain_m <- as.numeric(sf::st_distance(stations_equal_area, australia_domain, by_element = FALSE)[, 1L])


stations_equal_area$distance_to_original_domain_m <-
  station_distance_to_original_domain_m


stations_outside_original_domain <- stations_equal_area[station_distance_to_original_domain_m >
                                                          station_cell_distance_tolerance_m, ]


if (nrow(stations_outside_original_domain) > 0L) {
  outside_original_table <- data.table::as.data.table(sf::st_drop_geometry(stations_outside_original_domain))
  
  
  data.table::fwrite(
    outside_original_table,
    file.path(
      table_output_dir,
      "acorn_spatial_weights_stations_outside_original_domain.csv"
    )
  )
  
  
  stop(
    nrow(stations_outside_original_domain),
    " ACORN locations fall outside the authoritative unsimplified domain.",
    call. = FALSE
  )
}


# Now check the computationally simplified domain.
#
# The 1-km coastline simplification displaced three legitimate
# coastal/island ACORN locations by only 13-162 m. Allow up to
# 250 m displacement here, while retaining the unsimplified-domain
# check above as the authoritative geographical validation.

simplified_domain_station_tolerance_m <- 250


station_distance_to_domain_m <- as.numeric(sf::st_distance(stations_equal_area, domain_clip, by_element = FALSE)[, 1L])


stations_equal_area$distance_to_domain_m <-
  station_distance_to_domain_m


stations_outside_domain <- stations_equal_area[station_distance_to_domain_m >
                                                 simplified_domain_station_tolerance_m, ]


if (nrow(stations_outside_domain) > 0L) {
  outside_table <- data.table::as.data.table(sf::st_drop_geometry(stations_outside_domain))
  
  
  data.table::fwrite(
    outside_table,
    file.path(
      table_output_dir,
      "acorn_spatial_weights_stations_outside_validated_domain.csv"
    )
  )
  
  
  stop(
    nrow(stations_outside_domain),
    " ACORN locations exceed the allowed 250-m displacement from ",
    "the simplified analysis domain. Inspect ",
    "acorn_spatial_weights_stations_outside_validated_domain.csv.",
    call. = FALSE
  )
}

# ============================================================
# Construct Voronoi cells and clip to Australian land
# ============================================================

station_union <- sf::st_union(sf::st_geometry(stations_equal_area))


# Construct the Voronoi envelope directly from the simplified-domain
# bounding box. This avoids buffering the detailed Australian coastline.

domain_bbox <- sf::st_bbox(domain_clip)


envelope_buffer_m <-
  voronoi_envelope_buffer_km *
  1000


expanded_bbox <- sf::st_bbox(
  c(
    xmin =
      unname(domain_bbox["xmin"]) -
      envelope_buffer_m,
    
    ymin =
      unname(domain_bbox["ymin"]) -
      envelope_buffer_m,
    
    xmax =
      unname(domain_bbox["xmax"]) +
      envelope_buffer_m,
    
    ymax =
      unname(domain_bbox["ymax"]) +
      envelope_buffer_m
  ),
  
  crs =
    sf::st_crs(domain_clip)
)


expanded_envelope <- sf::st_as_sfc(expanded_bbox)

voronoi_geometry <- st_voronoi(station_union, envelope = expanded_envelope)

voronoi_polygons <- st_collection_extract(voronoi_geometry, "POLYGON")

voronoi_cells <- st_sf(temporary_cell_id = seq_along(voronoi_polygons),
                       geometry = voronoi_polygons)

# Assign each un-clipped Voronoi polygon to the point contained within
# it. Nearest-feature fallback handles numerical boundary coincidences.
cell_station_index <- st_nearest_feature(voronoi_cells, stations_equal_area)

voronoi_cells$acorn_station_number <-
  stations_equal_area$acorn_station_number[cell_station_index]

if (nrow(voronoi_cells) != 112L ||
    uniqueN(voronoi_cells$acorn_station_number) != 112L) {
  stop(
    "Voronoi construction did not produce one unique polygon for every ACORN location.",
    call. = FALSE
  )
}

# Clip polygons to the Australian land domain. st_intersection may
# return multipart polygons for locations whose Voronoi regions include
# offshore islands. Dissolve those parts back to one cell per location.
clipped_parts <- suppressWarnings(st_intersection(voronoi_cells[, "acorn_station_number"], domain_clip))

clipped_parts <- st_make_valid(clipped_parts)
clipped_parts <- suppressWarnings(st_collection_extract(clipped_parts, "POLYGON"))

# Dissolve multipart clipped polygons back to one geometry
# for each ACORN location.

clipped_cells_list <- split(clipped_parts, clipped_parts$acorn_station_number)


clipped_cells <- lapply(clipped_cells_list, function(x) {
  sf::st_sf(
    acorn_station_number =
      as.character(x$acorn_station_number[1L]),
    
    geometry =
      sf::st_union(sf::st_geometry(x)),
    
    crs =
      sf::st_crs(x)
  )
})


clipped_cells <- do.call(rbind, clipped_cells)


row.names(clipped_cells) <- NULL


clipped_cells <- sf::st_make_valid(clipped_cells)

# Join station attributes to the final cells.
cell_attributes <- st_drop_geometry(stations_equal_area)[, .(acorn_station_number, station_name, state, latitude, longitude)]

clipped_cells <- merge(
  clipped_cells,
  cell_attributes,
  by =
    "acorn_station_number",
  all.x =
    TRUE,
  sort =
    FALSE
)


clipped_cells <- sf::st_as_sf(clipped_cells)

if (nrow(clipped_cells) != 112L ||
    uniqueN(clipped_cells$acorn_station_number) != 112L) {
  stop("Clipping did not retain exactly one cell for each of the 112 ACORN locations.",
       call. = FALSE)
}

# ============================================================
# Derive areas, weights and topology diagnostics
# ============================================================

clipped_cells$voronoi_area_km2 <-
  as.numeric(st_area(clipped_cells)) / 1e6

if (any(!is.finite(clipped_cells$voronoi_area_km2)) ||
    any(clipped_cells$voronoi_area_km2 <= 0)) {
  stop("One or more clipped ACORN Voronoi cells have invalid area.",
       call. = FALSE)
}

clipped_cells$continental_area_weight <-
  clipped_cells$voronoi_area_km2 /
  sum(clipped_cells$voronoi_area_km2)

# Queen-type polygon adjacency, including cells touching at a boundary
# point. Coastal and island cells may legitimately have few neighbours.
neighbour_list <- st_touches(clipped_cells)
clipped_cells$voronoi_neighbours <- lengths(neighbour_list)

# Station-in-own-cell validation. Use distance as the robust check so
# that stations exactly on a clipped shoreline boundary pass.
station_ordered <- stations_equal_area[match(clipped_cells$acorn_station_number,
                                             stations_equal_area$acorn_station_number), ]

own_cell_distance_m <- as.numeric(sf::st_distance(station_ordered, clipped_cells, by_element = TRUE))


clipped_cells$station_to_own_cell_distance_m <-
  own_cell_distance_m


# The final cells are clipped to the deliberately simplified coastline.
# Therefore legitimate coastal stations may lie slightly outside their
# clipped polygon by the same small displacement introduced by the
# 1-km domain simplification.
#
# All stations have already been independently verified against the
# authoritative unsimplified Australian domain.

clipped_cells$station_intersects_own_cell <-
  own_cell_distance_m <=
  simplified_domain_station_tolerance_m

own_cell_distance_audit <- data.table::as.data.table(sf::st_drop_geometry(clipped_cells))[station_to_own_cell_distance_m > 1, .(acorn_station_number,
                                                                                                                                station_name,
                                                                                                                                state,
                                                                                                                                station_to_own_cell_distance_m)][order(-station_to_own_cell_distance_m)]

# Reconstruct the domain from all cells and compare areas.
reconstructed_domain <- st_union(clipped_cells)
reconstructed_area_km2 <- as.numeric(st_area(reconstructed_domain)) / 1e6
cell_area_sum_km2 <- sum(clipped_cells$voronoi_area_km2)
relative_area_error <-
  abs(cell_area_sum_km2 - domain_area_km2) /
  domain_area_km2

# Difference between the final clipped cells and the original,
# unsimplified validated rainfall domain. This is expected to reflect
# only the controlled coastline simplification.

relative_area_error_vs_original <-
  abs(cell_area_sum_km2 -
        domain_area_original_km2) /
  domain_area_original_km2

weight_sum <- sum(clipped_cells$continental_area_weight)

# Overlap audit: after a valid tessellation, summed cell area and union
# area should agree to numerical tolerance.
overlap_relative_error <-
  abs(cell_area_sum_km2 - reconstructed_area_km2) /
  reconstructed_area_km2

# ============================================================
# Validation gate
# ============================================================

weight_validation <- data.table::data.table(
  metric = c(
    "ACORN locations",
    "Voronoi cells",
    "Positive-area cells",
    "Stations intersecting own cell",
    
    "Original Australian domain area km2",
    "Simplified Australian domain area km2",
    "Simplification tolerance m",
    "Simplification area change km2",
    "Simplification area change percent",
    
    "Summed cell area km2",
    "Reconstructed union area km2",
    "Relative cell-area error vs simplified domain",
    "Relative cell-area error vs original domain",
    "Relative overlap error",
    
    "Weight sum",
    "Minimum cell area km2",
    "Maximum cell area km2",
    
    "Minimum station-own-cell distance m",
    "Maximum station-own-cell distance m",
    
    "Zero-neighbour cells",
    "Analysis CRS EPSG",
    "Boundary source"
  ),
  
  value = c(
    as.character(nrow(stations_equal_area)),
    
    as.character(nrow(clipped_cells)),
    
    as.character(sum(clipped_cells$voronoi_area_km2 >
                       0)),
    
    as.character(sum(
      clipped_cells$station_intersects_own_cell
    )),
    
    format(domain_area_original_km2, digits = 15),
    
    format(domain_area_simplified_km2, digits = 15),
    
    format(domain_simplification_tolerance_m, digits = 15),
    
    format(domain_area_change_km2, digits = 15),
    
    format(
      100 *
        domain_area_change_fraction,
      scientific = TRUE,
      digits = 8
    ),
    
    format(cell_area_sum_km2, digits = 15),
    
    format(reconstructed_area_km2, digits = 15),
    
    format(
      relative_area_error,
      scientific = TRUE,
      digits = 8
    ),
    
    format(
      relative_area_error_vs_original,
      scientific = TRUE,
      digits = 8
    ),
    
    format(
      overlap_relative_error,
      scientific = TRUE,
      digits = 8
    ),
    
    format(weight_sum, digits = 15),
    
    format(min(clipped_cells$voronoi_area_km2), digits = 15),
    
    format(max(clipped_cells$voronoi_area_km2), digits = 15),
    
    format(min(own_cell_distance_m), digits = 15),
    
    format(max(own_cell_distance_m), digits = 15),
    
    as.character(sum(clipped_cells$voronoi_neighbours ==
                       0L)),
    
    as.character(analysis_crs),
    
    paste0(
      "Validated rainfall domain: ",
      analysis_domain_file,
      " [layer: ",
      selected_domain_layer,
      "]"
    )
  )
)

validation_failures <- character()

if (nrow(stations_equal_area) != 112L) {
  validation_failures <- c(validation_failures, "station count is not 112")
}

if (nrow(clipped_cells) != 112L) {
  validation_failures <- c(validation_failures, "cell count is not 112")
}

if (any(clipped_cells$voronoi_area_km2 <= 0)) {
  validation_failures <- c(validation_failures, "non-positive cell area")
}

if (!all(clipped_cells$station_intersects_own_cell)) {
  validation_failures <- c(validation_failures,
                           "one or more stations do not intersect their own cells")
}

if (relative_area_error > relative_area_tolerance) {
  validation_failures <- c(validation_failures,
                           "cell areas do not reconstruct the Australian domain")
}

if (abs(domain_area_change_fraction) >
    maximum_domain_area_change_fraction) {
  validation_failures <- c(
    validation_failures,
    "controlled simplification changed domain area beyond tolerance"
  )
}

if (overlap_relative_error > relative_area_tolerance) {
  validation_failures <- c(validation_failures,
                           "cell polygons overlap or leave an inconsistent union area")
}

if (abs(weight_sum - 1) > weight_sum_tolerance) {
  validation_failures <- c(validation_failures, "weights do not sum to one")
}

if (length(validation_failures) > 0L) {
  fwrite(
    weight_validation,
    file.path(
      table_output_dir,
      "acorn_spatial_weight_validation_failed_v2.3.csv"
    )
  )
  
  stop(
    "ACORN spatial-weight validation failed: ",
    paste(validation_failures, collapse = "; "),
    call. = FALSE
  )
}

# ============================================================
# Concentration and low-neighbour diagnostics
# ============================================================

weights_table <- as.data.table(st_drop_geometry(clipped_cells))[, .(
  acorn_station_number,
  station_name,
  state,
  latitude,
  longitude,
  voronoi_area_km2,
  continental_area_weight,
  voronoi_neighbours,
  station_to_own_cell_distance_m,
  station_intersects_own_cell
)]

setorder(weights_table, acorn_station_number)

ordered_weights <- sort(weights_table$continental_area_weight, decreasing = TRUE)

weight_concentration <- data.table(
  largest_weight = max(ordered_weights),
  top_5_weight = sum(head(ordered_weights, 5L)),
  top_10_weight = sum(head(ordered_weights, 10L)),
  top_20_weight = sum(head(ordered_weights, 20L)),
  effective_station_count = 1 / sum(ordered_weights^2)
)

low_neighbour_cells <- weights_table[voronoi_neighbours <= 2L][order(voronoi_neighbours, -voronoi_area_km2)]

largest_cells <- weights_table[order(-continental_area_weight)][1:min(20L, .N)]

# ============================================================
# Save validated products
# ============================================================

arrow::write_parquet(weights_table, weights_output_file, compression = "zstd")

# Save polygons in geographic coordinates for portability and mapping.
clipped_cells_geographic <- st_transform(clipped_cells, geographic_crs)

if (file.exists(cells_output_file)) {
  file.remove(cells_output_file)
}

st_write(clipped_cells_geographic,
         cells_output_file,
         layer = "acorn_voronoi_cells_v2_3",
         quiet = TRUE)

fwrite(weights_table,
       file.path(table_output_dir, "acorn_spatial_weights_v2.3.csv"))

fwrite(
  weight_validation,
  file.path(
    table_output_dir,
    "acorn_spatial_weight_validation_v2.3.csv"
  )
)

fwrite(
  weight_concentration,
  file.path(
    table_output_dir,
    "acorn_spatial_weight_concentration_v2.3.csv"
  )
)

fwrite(
  low_neighbour_cells,
  file.path(
    table_output_dir,
    "acorn_spatial_low_neighbour_cells_v2.3.csv"
  )
)

fwrite(
  largest_cells,
  file.path(table_output_dir, "acorn_spatial_largest_cells_v2.3.csv")
)

data.table::fwrite(
  own_cell_distance_audit,
  file.path(
    table_output_dir,
    "acorn_spatial_own_cell_coastline_tolerance_audit_v2.3.csv"
  )
)

# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("ACORN SPATIAL WEIGHTS COMPLETE")
message("========================================\n")

message("Validation summary:")
print(weight_validation)

message("\nWeight concentration:")
print(weight_concentration)

message("\nLargest 20 ACORN spatial weights:")
print(largest_cells)

message("\nCells with two or fewer Voronoi neighbours:")
print(low_neighbour_cells)
