# ============================================================
# 09_make_temperature_homogenisation_figures.R
#
# Create publication-ready figures for the integrated temperature
# homogenisation report.
#
# Figures:
#   1. Conceptual explanation of random noise versus a persistent splice
#   2. Raw versus homogenised station trends, 1910-2021
#   3. Real source-transition examples
#   4. Reconstructed splice artefact versus official ACORN adjustment
#   5. Effect of homogenisation on Australian network trends
#   6. Measurement-era variability versus transition discontinuities
#   7. ACORN station network and Voronoi representation
# ============================================================


# ============================================================
# Configuration
# ============================================================

input_dir <- file.path("data-derived", "temperature_homogenisation")

table_dir <- file.path("tables", "temperature_homogenisation")

figure_dir <- file.path("figures", "temperature_homogenisation")

station_trends_file <- file.path(input_dir, "temperature_paired_station_trends.parquet")

paired_annual_file <- file.path(input_dir,
                                "temperature_raw_homogenised_paired_annual_v2.3.parquet")

transition_effects_file <- file.path(input_dir,
                                     "temperature_source_transition_effects_v2.3.parquet")

exact_links_file <- file.path(input_dir,
                              "temperature_transition_exact_implemented_links_v2.3.parquet")

transition_linkage_file <- file.path(input_dir,
                                     "temperature_transition_adjustment_linkage_v2.3.parquet")

network_trends_file <- file.path(input_dir, "temperature_paired_network_trends_v2.3.parquet")

network_bootstrap_file <- file.path(table_dir,
                                    "temperature_paired_network_trend_bootstrap_v2.3.csv")

era_variability_file <- file.path(table_dir,
                                  "temperature_measurement_era_variability_summary_v2.3.csv")

transition_distribution_file <- file.path(table_dir,
                                          "temperature_source_transition_distribution_summary_v2.3.csv")

voronoi_cells_file <- file.path(input_dir, "acorn_voronoi_cells_v2.3.gpkg")

spatial_weights_file <- file.path(input_dir, "acorn_spatial_weights_v2.3.parquet")

analysis_crs <- 3577L
plot_width <- 11
plot_height <- 7
plot_dpi <- 320

colour_raw <- "#6B7280"
colour_hom <- "#C43C39"
colour_positive <- "#B33A3A"
colour_negative <- "#2878A5"
colour_neutral <- "#8B8B8B"
colour_tmax <- "#D55E00"
colour_tmean <- "#7B3294"
colour_tmin <- "#0072B2"


# ============================================================
# Packages and inputs
# ============================================================

required_packages <- c("data.table",
                       "arrow",
                       "ggplot2",
                       "scales",
                       "patchwork",
                       "ggrepel",
                       "sf")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(arrow)
library(ggplot2)
library(patchwork)
library(sf)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  station_trends_file,
  paired_annual_file,
  transition_effects_file,
  exact_links_file,
  transition_linkage_file,
  network_trends_file,
  network_bootstrap_file,
  era_variability_file,
  transition_distribution_file,
  voronoi_cells_file,
  spatial_weights_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop("Missing required figure inputs:\n",
       paste(missing_files, collapse = "\n"),
       call. = FALSE)
}


# ============================================================
# Theme and helpers
# ============================================================

publication_theme <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", size = rel(1.25)),
      plot.subtitle = element_text(colour = "#444444", margin = margin(b = 10)),
      plot.caption = element_text(
        colour = "#666666",
        hjust = 0,
        size = rel(0.78)
      ),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E6E6E6", linewidth = 0.35),
      strip.text = element_text(face = "bold"),
      strip.background = element_rect(fill = "#F2F2F2", colour = NA),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      axis.title = element_text(face = "bold")
    )
}

save_figure <- function(plot,
                        filename,
                        width = plot_width,
                        height = plot_height) {
  png_file <- file.path(figure_dir, paste0(filename, ".png"))
  pdf_file <- file.path(figure_dir, paste0(filename, ".pdf"))
  
  ggsave(
    png_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = plot_dpi,
    bg = "white"
  )
  
  ggsave(
    pdf_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )
  
  invisible(c(png_file, pdf_file))
}

element_labels <- c(tmax = "Maximum temperature", tmean = "Mean temperature", tmin = "Minimum temperature")

method_labels <- c(
  voronoi_area = "Voronoi area",
  latitude_band = "Latitude band",
  equal_station = "Equal station"
)

period_labels <- c(
  `1910_2021` = "1910-2021",
  `1950_2021` = "1950-2021",
  `1970_2021` = "1970-2021",
  `1990_2021` = "1990-2021"
)


# ============================================================
# Figure 1: why homogenisation is needed
# ============================================================

set.seed(20261130)

schematic_year <- 1:100
climate_signal <- 0.015 * schematic_year + sin(schematic_year / 8) * 0.10
random_noise <- rnorm(100, 0, 0.12)
transition_index <- 55L
site_step <- ifelse(schematic_year >= transition_index, -0.75, 0)

schematic <- data.table(
  year = schematic_year,
  climate_consistent = climate_signal + random_noise,
  naive_stitch = climate_signal + random_noise + site_step
)

schematic_long <- melt(
  schematic,
  id.vars = "year",
  variable.name = "series",
  value.name = "temperature"
)

figure_1a <- ggplot(schematic_long,
                    aes(
                      x = year,
                      y = temperature,
                      colour = series,
                      linewidth = series
                    )) +
  geom_line() +
  geom_vline(xintercept = transition_index,
             linetype = "dashed",
             colour = "#333333") +
  annotate(
    "label",
    x = transition_index,
    y = min(schematic_long$temperature) + 0.08,
    label = "Station relocates",
    size = 3.5,
    linewidth = 0.2
  ) +
  scale_colour_manual(
    values = c(naive_stitch = colour_raw, climate_consistent = colour_hom),
    labels = c(naive_stitch = "Naively stitched record", climate_consistent = "Climate-consistent record")
  ) +
  scale_linewidth_manual(values = c(naive_stitch = 0.9, climate_consistent = 1.0),
                         guide = "none") +
  labs(
    title = "A station move can create a persistent non-climatic step",
    subtitle = "More observations reduce random noise, but they do not remove a level shift between observing environments",
    x = "Time",
    y = "Temperature anomaly",
    colour = NULL
  ) +
  publication_theme() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

concept_table <- data.table(
  error_type = c("Random measurement error", "Systematic station discontinuity"),
  
  explanation = c(
    paste0(
      "Varies around zero. Averaging many observations ",
      "reduces its influence.\n",
      "Handled mainly through aggregation and uncertainty estimation."
    ),
    
    paste0(
      "Persists before or after a site change. Averaging cannot remove the step.\n",
      "Requires homogenisation using station history, overlaps and reference stations."
    )
  ),
  
  y = c(2, 1)
)


figure_1b <- ggplot(concept_table) +
  
  geom_label(
    aes(
      x = 0,
      y = y,
      label = error_type,
      fill = error_type
    ),
    hjust = 0,
    size = 3.8,
    linewidth = 0.2,
    colour = "white",
    label.padding = unit(0.20, "lines")
  ) +
  
  geom_text(
    aes(x = 0.57, y = y, label = explanation),
    hjust = 0,
    vjust = 0.5,
    lineheight = 1.25,
    size = 3.45,
    colour = "#444444"
  ) +
  
  scale_fill_manual(
    values = c(
      "Random measurement error" =
        colour_neutral,
      
      "Systematic station discontinuity" =
        colour_positive
    ),
    guide = "none"
  ) +
  
  coord_cartesian(xlim = c(0, 2.25),
                  ylim = c(0.55, 2.45),
                  clip = "off") +
  
  theme_void()

figure_1 <- figure_1a / figure_1b +
  plot_layout(heights = c(2.4, 0.85)) +
  plot_annotation(caption = "Conceptual illustration. The series are synthetic and are used only to explain the distinction between random error and a persistent observing-system discontinuity.")

save_figure(figure_1, "figure_01_why_homogenisation_is_needed", 11, 8)


# ============================================================
# Figure 2: station-level bidirectional trend effects
# ============================================================

station_trends <- as.data.table(read_parquet(station_trends_file))

figure_2_data <- station_trends[period_id == "1910_2021" &
                                  eligible == TRUE]

figure_2_data[, effect_direction := fcase(
  trend_difference_c_per_decade > 0.01,
  "Raw understates warming",
  trend_difference_c_per_decade < -0.01,
  "Raw overstates warming",
  default = "Small effect"
)]

label_stations <- figure_2_data[order(element, -abs(trend_difference_c_per_decade))][, head(.SD, 4L), by = element]

limits_2 <- range(
  c(
    figure_2_data$raw_trend_c_per_decade,
    figure_2_data$hom_trend_c_per_decade
  ),
  finite = TRUE
)

figure_2 <- ggplot(
  figure_2_data,
  aes(x = raw_trend_c_per_decade, y = hom_trend_c_per_decade, colour = effect_direction)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    colour = "#555555",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_point(size = 2.4, alpha = 0.84) +
  ggrepel::geom_text_repel(
    data = label_stations,
    aes(label = station_name),
    size = 2.8,
    max.overlaps = Inf,
    min.segment.length = 0,
    box.padding = 0.3,
    show.legend = FALSE
  ) +
  facet_wrap( ~ element,
              labeller = as_labeller(element_labels),
              nrow = 1) +
  scale_colour_manual(
    values = c(
      "Raw understates warming" = colour_positive,
      "Raw overstates warming" = colour_negative,
      "Small effect" = colour_neutral
    )
  ) +
  coord_equal(xlim = limits_2, ylim = limits_2) +
  labs(
    title = "Homogenisation changes station trends in both directions",
    subtitle = "Stations above the dashed line have greater homogenised warming; stations below it have lower homogenised warming",
    x = "Raw trend (degrees C per decade)",
    y = "Homogenised trend (degrees C per decade)",
    colour = NULL,
    caption = "Eligible ACORN locations with paired annual coverage spanning 1910-2021. Raw and homogenised trends use identical years."
  ) +
  publication_theme(11)

save_figure(figure_2,
            "figure_02_station_trends_raw_vs_homogenised",
            13,
            6)


# ============================================================
# Figure 3: real source-transition examples
# ============================================================

annual <- as.data.table(read_parquet(paired_annual_file))
transition_effects <- as.data.table(read_parquet(transition_effects_file))

example_cooling <- transition_effects[eligible_transition == TRUE &
                                        element == "tmin"][order(raw_splice_artifact_c)][1]

example_warming <- transition_effects[eligible_transition == TRUE &
                                        element == "tmin"][order(-raw_splice_artifact_c)][1]

example_small <- transition_effects[eligible_transition == TRUE &
                                      element == "tmin"][order(abs(raw_splice_artifact_c))][1]

examples <- rbindlist(list(
  copy(example_cooling)[, example_type := "Artificial cooling splice"],
  copy(example_warming)[, example_type := "Artificial warming splice"],
  copy(example_small)[, example_type := "Small splice effect"]
),
use.names = TRUE,
fill = TRUE)

example_series_list <- vector("list", nrow(examples))

for (i in seq_len(nrow(examples))) {
  ex <- examples[i]
  
  value_columns <- if (ex$element == "tmax") {
    c("tmax_annual_raw", "tmax_annual_hom")
  } else {
    c("tmin_annual_raw", "tmin_annual_hom")
  }
  
  dat <- annual[acorn_station_number == ex$acorn_station_number &
                  year >= ex$transition_year - 8L &
                  year <= ex$transition_year + 8L, .(year,
                                                     raw = get(value_columns[1]),
                                                     homogenised = get(value_columns[2]))]
  
  dat <- melt(
    dat,
    id.vars = "year",
    variable.name = "series",
    value.name = "temperature"
  )
  
  dat[, `:=`(
    example_type = ex$example_type,
    station_name = ex$station_name,
    transition_year = ex$transition_year,
    raw_splice_artifact_c = ex$raw_splice_artifact_c
  )]
  
  example_series_list[[i]] <- dat
}

example_series <- rbindlist(example_series_list)

example_panels <- lapply(unique(example_series$example_type), function(selected_type) {
  dat <- example_series[example_type == selected_type]
  station_label <- unique(dat$station_name)
  transition_year <- unique(dat$transition_year)
  artefact <- unique(dat$raw_splice_artifact_c)
  
  ggplot(dat, aes(x = year, y = temperature, colour = series)) +
    geom_line(linewidth = 0.8, na.rm = TRUE) +
    geom_point(size = 1.7, na.rm = TRUE) +
    geom_vline(
      xintercept = transition_year,
      linetype = "dashed",
      colour = "#333333"
    ) +
    scale_colour_manual(
      values = c(raw =
                   colour_raw, homogenised =
                   colour_hom),
      
      labels = c(raw =
                   "Raw stitched composite", homogenised =
                   "Homogenised record")
    ) +
    labs(
      title = selected_type,
      subtitle = paste0(
        station_label,
        " | transition ",
        transition_year,
        " | splice artefact ",
        sprintf("%+.2f degrees C", artefact)
      ),
      x = "Year",
      y = "Annual minimum temperature (degrees C)",
      colour = NULL
    ) +
    publication_theme(10) +
    
    theme(
      legend.position =
        "bottom",
      
      legend.direction =
        "horizontal",
      
      legend.title =
        element_blank(),
      
      legend.text =
        element_text(size = 9)
    )
})

figure_3 <- wrap_plots(example_panels, ncol = 1, guides = "collect") +
  
  plot_annotation(
    title =
      paste0(
        "Simply stitching replacement stations together ",
        "can create artificial cooling or warming"
      ),
    
    subtitle =
      paste0(
        "Grey-blue = quality-controlled raw stitched composite; ",
        "red = homogenised record. ",
        "Three real ACORN source transitions are shown."
      ),
    
    caption =
      paste0(
        "The dashed vertical line is the documented source-station transition year. ",
        "The transition year is excluded from the five-year splice calculation."
      )
  ) &
  
  theme(plot.title =
          element_text(face = "bold"),
        
        legend.position =
          "bottom")

save_figure(figure_3, "figure_03_real_source_transition_examples", 11, 12)


# ============================================================
# Figure 4: splice artefact versus official adjustment
# ============================================================

exact_links <- as.data.table(read_parquet(exact_links_file))
transition_linkage <- as.data.table(read_parquet(transition_linkage_file))

implemented_plot <- exact_links[is.finite(raw_splice_artifact_c) &
                                  is.finite(adjustment_size_c)][, .(
                                    raw_splice_artifact_c,
                                    official_size_c = adjustment_size_c,
                                    element,
                                    cause_group = fcase(
                                      cause_category == "move_or_relocation",
                                      "Move / relocation",
                                      cause_category == "merge_or_composite_change",
                                      "Merge / composite",
                                      default = "Other implemented"
                                    ),
                                    status_group = "Implemented"
                                  )]

non_sig_plot <- transition_linkage[eligible_transition == TRUE &
                                     exact_implemented_records == 0L &
                                     exact_non_significant_records > 0L &
                                     is.finite(raw_splice_artifact_c) &
                                     is.finite(selected_adjustment_size_c), .(
                                       raw_splice_artifact_c,
                                       official_size_c = selected_adjustment_size_c,
                                       element,
                                       cause_group = "Non-significant candidate",
                                       status_group = "Non-significant"
                                     )]

figure_4_data <- rbindlist(list(implemented_plot, non_sig_plot),
                           use.names = TRUE,
                           fill = TRUE)

limits_4 <- range(c(
  figure_4_data$raw_splice_artifact_c,
  figure_4_data$official_size_c
),
finite = TRUE)

figure_4 <- ggplot(
  figure_4_data,
  aes(
    x = raw_splice_artifact_c,
    y = official_size_c,
    colour = cause_group,
    shape = status_group
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#444444"
  ) +
  geom_hline(yintercept = 0,
             colour = "#BBBBBB",
             linewidth = 0.35) +
  geom_vline(xintercept = 0,
             colour = "#BBBBBB",
             linewidth = 0.35) +
  geom_point(size = 2.6, alpha = 0.82) +
  facet_wrap( ~ element,
              labeller = as_labeller(element_labels),
              nrow = 1) +
  scale_colour_manual(
    values = c(
      "Move / relocation" = colour_positive,
      "Merge / composite" = colour_negative,
      "Other implemented" = "#6A51A3",
      "Non-significant candidate" = "#AAAAAA"
    )
  ) +
  scale_shape_manual(values = c(Implemented = 16, `Non-significant` = 1)) +
  coord_equal(xlim = limits_4, ylim = limits_4) +
  labs(
    title = "Source-transition artefacts align closely with official ACORN adjustments",
    subtitle = "Exact-date implemented sustained adjustments track both the direction and scale of the reconstructed splice discontinuity",
    x = "Reconstructed raw splice artefact (degrees C)",
    y = "Official adjustment size (degrees C)",
    colour = "Official cause",
    shape = "Breakpoint status",
    caption = "The dashed 1:1 line indicates equal reconstructed and official sizes. Non-significant candidates are retained as an internal control."
  ) +
  publication_theme(11)

save_figure(figure_4,
            "figure_04_splice_artefact_vs_official_adjustment",
            12,
            6.5)


# ============================================================
# Figure 5: national trend consequences
# ============================================================

network_trends <- as.data.table(read_parquet(network_trends_file))
network_bootstrap <- fread(network_bootstrap_file)

figure_5_data <- network_bootstrap[, .(
  period_id,
  element,
  weighting_method,
  estimate = point_estimate_c_per_decade,
  conf_low = bootstrap_conf_low_c_per_decade,
  conf_high = bootstrap_conf_high_c_per_decade
)]

figure_5_data[, `:=`(
  period = factor(period_labels[period_id], levels = unname(period_labels)),
  method = factor(
    method_labels[weighting_method],
    levels = c("Voronoi area", "Latitude band", "Equal station")
  )
)]

figure_5 <- ggplot(figure_5_data,
                   aes(
                     x = estimate,
                     y = period,
                     colour = method,
                     shape = method
                   )) +
  geom_vline(xintercept = 0,
             colour = "#555555",
             linetype = "dashed") +
  geom_errorbar(
    aes(xmin = conf_low, xmax = conf_high),
    orientation = "y",
    position = position_dodge(width = 0.55),
    width = 0,
    linewidth = 0.7
  ) +
  geom_point(position = position_dodge(width = 0.55), size = 2.8) +
  facet_wrap(
    ~ element,
    labeller = as_labeller(element_labels),
    nrow = 1,
    scales = "free_x"
  ) +
  scale_colour_manual(
    values = c(
      "Voronoi area" = "#111111",
      "Latitude band" = "#D55E00",
      "Equal station" = "#0072B2"
    )
  ) +
  scale_shape_manual(values = c(
    "Voronoi area" = 16,
    "Latitude band" = 17,
    "Equal station" = 15
  )) +
  labs(
    title = "Unhomogenised records generally understate Australian Tmean and Tmin warming",
    subtitle = "Homogenised-minus-raw paired-network trend effects with station-bootstrap 95% intervals",
    x = "Trend correction (degrees C per decade)",
    y = NULL,
    colour = "Spatial weighting",
    shape = "Spatial weighting",
    caption = "Positive values mean the raw network understates warming. Voronoi weighting is primary; latitude-band and equal-station estimates are sensitivity analyses."
  ) +
  publication_theme(11)

save_figure(figure_5, "figure_05_national_trend_effects", 13, 6.5)


# ============================================================
# Figure 6: random variability versus systematic discontinuity
# ============================================================

era_variability <- fread(era_variability_file)
transition_distribution <- fread(transition_distribution_file)

era_variability[, era_label_short := factor(
  era_id,
  levels = c(
    "1910_1949",
    "1950_1969",
    "1970_1989",
    "1990_1999",
    "2000_2021"
  ),
  labels = c("1910-49", "1950-69", "1970-89", "1990-99", "2000-21")
)]

figure_6a <- ggplot(
  era_variability,
  aes(
    x = era_label_short,
    y = median_raw_residual_sd_c,
    colour = element,
    group = element
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.7) +
  scale_colour_manual(
    values = c(tmax = colour_tmax, tmean = colour_tmean, tmin = colour_tmin),
    labels = element_labels
  ) +
  labs(
    title = "Annual residual variability changes only modestly",
    x = "Observation era",
    y = "Median raw residual SD (degrees C)",
    colour = NULL
  ) +
  publication_theme(10)

figure_6b_data <- transition_distribution[, .(element, magnitude = median_absolute_raw_splice_artifact_c)]

figure_6b <- ggplot(figure_6b_data, aes(x = element, y = magnitude, fill = element)) +
  geom_col(width = 0.62) +
  geom_text(
    aes(label = sprintf("%.2f", magnitude)),
    vjust = -0.35,
    fontface = "bold",
    size = 4
  ) +
  scale_x_discrete(labels = element_labels) +
  scale_fill_manual(
    values = c(tmax = colour_tmax, tmean = colour_tmean, tmin = colour_tmin),
    guide = "none"
  ) +
  coord_cartesian(ylim = c(0, max(figure_6b_data$magnitude) * 1.18)) +
  labs(title = "Station transitions create persistent level shifts", x = NULL, y = "Median absolute splice artefact (degrees C)") +
  publication_theme(10) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))

figure_6 <- figure_6a + figure_6b +
  plot_layout(widths = c(1.3, 1)) +
  plot_annotation(title = "Noise averages down; a station discontinuity does not",
                  subtitle = "Historical annual variability is not dramatically larger, while source-station changes produce persistent offsets large enough to alter trends",
                  caption = "Era labels are broad calendar groupings, not exact station-level instrument classifications.")

save_figure(figure_6,
            "figure_06_random_noise_vs_systematic_discontinuity",
            13,
            6)


# ============================================================
# Figure 7: ACORN network and Voronoi representation
# ============================================================

voronoi_cells <- st_read(voronoi_cells_file, layer = "acorn_voronoi_cells_v2_3", quiet = TRUE)

voronoi_cells <- st_transform(voronoi_cells, analysis_crs)
spatial_weights <- as.data.table(read_parquet(spatial_weights_file))

voronoi_cells <- merge(
  voronoi_cells,
  spatial_weights[, .(acorn_station_number, continental_area_weight)],
  by = "acorn_station_number",
  all.x = TRUE,
  suffixes = c("", "_weight")
)

if ("continental_area_weight_weight" %in% names(voronoi_cells)) {
  voronoi_cells$continental_area_weight <-
    voronoi_cells$continental_area_weight_weight
}

station_points <- st_as_sf(
  st_drop_geometry(voronoi_cells),
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)

station_points <- st_transform(station_points, analysis_crs)

largest_labels <- spatial_weights[order(-continental_area_weight)][1:8]

label_points <- station_points[station_points$acorn_station_number %in%
                                 largest_labels$acorn_station_number, ]

figure_7 <- ggplot() +
  geom_sf(
    data = voronoi_cells,
    aes(fill = continental_area_weight),
    colour = "white",
    linewidth = 0.15
  ) +
  geom_sf(
    data = station_points,
    size = 0.8,
    colour = "#111111",
    alpha = 0.75
  ) +
  ggrepel::geom_text_repel(
    data = cbind(
      st_drop_geometry(label_points),
      st_coordinates(label_points)
    ),
    aes(x = X, y = Y, label = station_name),
    size = 2.8,
    min.segment.length = 0,
    max.overlaps = Inf,
    box.padding = 0.3
  ) +
  scale_fill_viridis_c(
    option = "C",
    trans = "sqrt",
    labels = scales::label_percent(accuracy = 0.1)
  ) +
  coord_sf(datum = NA) +
  labs(
    title = "The ACORN network is geographically uneven",
    subtitle = "Voronoi weights represent the land area nearest to each of the 112 ACORN locations",
    fill = "National area weight",
    caption = "Voronoi weights describe sampling representation, not a literal physical temperature footprint. Sparse inland stations receive larger weights than densely clustered coastal stations."
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(colour = "#444444"),
    plot.caption = element_text(
      colour = "#666666",
      hjust = 0,
      size = 8.5
    ),
    legend.position = "right"
  )

save_figure(figure_7, "figure_07_acorn_voronoi_network", 11, 8)


# ============================================================
# Figure inventory
# ============================================================

figure_inventory <- data.table(
  figure = 1:7,
  file_stem = c(
    "figure_01_why_homogenisation_is_needed",
    "figure_02_station_trends_raw_vs_homogenised",
    "figure_03_real_source_transition_examples",
    "figure_04_splice_artefact_vs_official_adjustment",
    "figure_05_national_trend_effects",
    "figure_06_random_noise_vs_systematic_discontinuity",
    "figure_07_acorn_voronoi_network"
  ),
  report_section = c(
    "Why homogenisation is necessary",
    "Effects at individual stations",
    "The naive-stitching counterfactual",
    "Linking station transitions to official adjustments",
    "Effect on long-term Australian trends",
    "Could historical instruments or observation precision explain the result?",
    "Data and paired design"
  )
)

fwrite(
  figure_inventory,
  file.path(
    table_dir,
    "temperature_homogenisation_figure_inventory.csv"
  )
)

message("\n========================================")
message("TEMPERATURE HOMOGENISATION FIGURES COMPLETE")
message("========================================\n")
print(figure_inventory)
message("\nFigures written to: ",
        normalizePath(figure_dir, winslash = "/"))
