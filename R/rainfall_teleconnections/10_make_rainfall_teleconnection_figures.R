# ============================================================
# 10_make_rainfall_teleconnection_figures.R
#
# Create publication-facing figures for the rainfall
# teleconnection analysis using the validated outputs from
# scripts 05-09.
#
# Figures:
#   1. National frequency effects: ENSO, IOD and SAM
#   2. Frequency versus conditional severity
#   3. Seasonal ENSO and IOD occurrence effects
#   4. Non-exclusive state/territory occurrence effects
#   5. Continuous MJO phase-space onset-rate surface
#   6. MJO phase-specific onset effects
#   7. ENSO and IOD lag-decay sensitivity
#   8. Model validation and residual diagnostics
#
# All figures are written as PNG and PDF.
# ============================================================

# ============================================================
# Configuration
# ============================================================

input_dir <- file.path("data-derived", "rainfall_teleconnections")
table_dir <- file.path("tables", "rainfall_teleconnections")
figure_dir <- file.path("figures", "rainfall_teleconnections")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("data.table", "arrow", "ggplot2", "scales", "patchwork")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(ggplot2)
library(patchwork)

# ============================================================
# Helpers
# ============================================================

read_csv_required <- function(filename) {
  path <- file.path(table_dir, filename)
  if (!file.exists(path)) {
    stop("Required table not found: ", path, call. = FALSE)
  }
  data.table::fread(path)
}

read_first_existing <- function(candidates) {
  paths <- file.path(table_dir, candidates)
  found <- paths[file.exists(paths)]
  if (length(found) == 0L) {
    stop(
      "None of the required candidate tables was found:\n",
      paste(paths, collapse = "\n"),
      call. = FALSE
    )
  }
  data.table::fread(found[[1L]])
}

save_figure <- function(plot, stem, width, height, dpi = 320) {
  png_file <- file.path(figure_dir, paste0(stem, ".png"))
  pdf_file <- file.path(figure_dir, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(
    filename = png_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
  
  ggplot2::ggsave(
    filename = pdf_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )
  
  invisible(list(png = png_file, pdf = pdf_file))
}

publication_theme <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(colour = "#E3E6E8", linewidth = 0.35),
      panel.grid.major.x = element_line(colour = "#F0F1F2", linewidth = 0.25),
      plot.title = element_text(
        face = "bold",
        colour = "#1F2933",
        size = rel(1.25)
      ),
      plot.subtitle = element_text(colour = "#52616B", margin = margin(b = 8)),
      plot.caption = element_text(
        colour = "#68737D",
        hjust = 0,
        size = rel(0.82)
      ),
      strip.text = element_text(face = "bold", colour = "#263238"),
      axis.title = element_text(face = "bold", colour = "#37474F"),
      axis.text = element_text(colour = "#455A64"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.margin = margin(12, 14, 12, 12)
    )
}

first_existing_column <- function(data, candidates, required = TRUE) {
  found <- candidates[candidates %in% names(data)]
  if (length(found) == 0L) {
    if (!required)
      return(NA_character_)
    stop(
      "Could not identify required column. Candidates: ",
      paste(candidates, collapse = ", "),
      ". Available: ",
      paste(names(data), collapse = ", "),
      call. = FALSE
    )
  }
  found[[1L]]
}

normalise_effect_table <- function(x) {
  x <- data.table::as.data.table(x)
  
  
  # ----------------------------------------------------------
  # Standardise effect estimate names
  # ----------------------------------------------------------
  
  if (!"multiplicative_effect" %in%
      names(x)) {
    if ("incidence_rate_ratio" %in%
        names(x)) {
      x[, multiplicative_effect :=
          incidence_rate_ratio]
      
    } else if ("odds_ratio" %in%
               names(x)) {
      x[, multiplicative_effect :=
          odds_ratio]
    }
  }
  
  
  if (!"multiplicative_conf_low" %in%
      names(x)) {
    if ("irr_conf_low" %in%
        names(x)) {
      x[, multiplicative_conf_low :=
          irr_conf_low]
      
    } else if ("conf_low" %in%
               names(x) &&
               "estimate" %in%
               names(x)) {
      x[, multiplicative_conf_low :=
          exp(conf_low)]
    }
  }
  
  
  if (!"multiplicative_conf_high" %in%
      names(x)) {
    if ("irr_conf_high" %in%
        names(x)) {
      x[, multiplicative_conf_high :=
          irr_conf_high]
      
    } else if ("conf_high" %in%
               names(x) &&
               "estimate" %in%
               names(x)) {
      x[, multiplicative_conf_high :=
          exp(conf_high)]
    }
  }
  
  
  # ----------------------------------------------------------
  # Derive index identifier consistently from model term
  # ----------------------------------------------------------
  
  if (!"index_id" %in%
      names(x)) {
    if (!"term" %in%
        names(x)) {
      x[, index_id :=
          NA_character_]
      
    } else {
      x[, index_id :=
          data.table::fcase(
            grepl("nino34", term, ignore.case =
                    TRUE),
            "nino34",
            
            grepl("sam_aao|sam", term, ignore.case =
                    TRUE),
            "sam_aao",
            
            grepl("dmi", term, ignore.case =
                    TRUE),
            "dmi",
            
            grepl("soi", term, ignore.case =
                    TRUE),
            "soi",
            
            grepl("rmm1", term, ignore.case =
                    TRUE),
            "rmm1",
            
            grepl("rmm2", term, ignore.case =
                    TRUE),
            "rmm2",
            
            default =
              NA_character_
          )]
    }
  }
  
  
  # ----------------------------------------------------------
  # Provide readable labels
  # ----------------------------------------------------------
  
  x[, index_label :=
      data.table::fcase(
        index_id ==
          "nino34",
        "Niño 3.4",
        
        index_id ==
          "dmi",
        "DMI",
        
        index_id ==
          "soi",
        "SOI",
        
        index_id ==
          "sam_aao",
        "SAM",
        
        index_id ==
          "rmm1",
        "RMM1",
        
        index_id ==
          "rmm2",
        "RMM2",
        
        default =
          index_id
      )]
  
  
  # ----------------------------------------------------------
  # Derive percentage change where absent
  # ----------------------------------------------------------
  
  if (!"percent_change" %in%
      names(x)) {
    if ("percent_change_per_sd" %in%
        names(x)) {
      x[, percent_change :=
          percent_change_per_sd]
      
    } else if ("percent_change_per_unit" %in%
               names(x)) {
      x[, percent_change :=
          percent_change_per_unit]
      
    } else if ("multiplicative_effect" %in%
               names(x)) {
      x[, percent_change :=
          100 * (multiplicative_effect -
                   1)]
    }
  }
  
  
  if ("multiplicative_conf_low" %in%
      names(x)) {
    x[, percent_change_low :=
        100 * (multiplicative_conf_low -
                 1)]
  }
  
  
  if ("multiplicative_conf_high" %in%
      names(x)) {
    x[, percent_change_high :=
        100 * (multiplicative_conf_high -
                 1)]
  }
  
  
  x[]
}

label_index <- function(x) {
  data.table::fcase(
    x == "nino34",
    "Niño 3.4",
    x == "dmi",
    "DMI",
    x == "sam_aao",
    "SAM",
    x == "soi",
    "SOI",
    default = x
  )
}

response_labels <- c(
  duration_days = "Duration",
  unique_stations = "Unique stations",
  maximum_simultaneous_stations = "Simultaneous stations",
  maximum_area_km2 = "Maximum area",
  maximum_rainfall_mm = "Maximum rainfall",
  maximum_threshold_ratio = "Threshold ratio"
)

index_colours <- c(
  "Niño 3.4" = "#2166AC",
  "DMI" = "#B2182B",
  "SAM" = "#4D9221",
  "SOI" = "#762A83"
)

# ============================================================
# Read validated outputs
# ============================================================

occurrence_effects <- normalise_effect_table(read_csv_required("rainfall_episode_occurrence_primary_effects_v1.csv"))

occurrence_lags <- normalise_effect_table(read_csv_required("rainfall_episode_occurrence_lag_sensitivity_v1.csv"))

severity_effects <- normalise_effect_table(read_csv_required("rainfall_episode_severity_primary_effects_v1.csv"))

seasonal_effects <- normalise_effect_table(read_first_existing(
  c(
    "rainfall_teleconnection_seasonal_interaction_effects_v1.csv",
    "rainfall_teleconnection_seasonal_occurrence_effects_v1.csv"
  )
))

state_effects <- normalise_effect_table(read_first_existing(
  c(
    "rainfall_teleconnection_state_occurrence_effects_v1.csv",
    "rainfall_teleconnection_state_effects_v1.csv"
  )
))

sam_effects <- normalise_effect_table(read_first_existing(
  c(
    "rainfall_teleconnection_sam_sensitivity_effects_v1.csv",
    "rainfall_teleconnection_sam_effects_v1.csv"
  )
))

mjo_onset_effects <- normalise_effect_table(read_csv_required("rainfall_mjo_primary_onset_effects_v1.csv"))

mjo_phase_effects <- normalise_effect_table(read_first_existing(
  c(
    "rainfall_mjo_phase_onset_effects_v1.csv",
    "rainfall_mjo_episode_phase_effects_v1.csv"
  )
))

mjo_severity_effects <- normalise_effect_table(read_first_existing(
  c(
    "rainfall_mjo_severity_effects_v1.csv",
    "rainfall_mjo_episode_severity_effects_v1.csv"
  )
))

occurrence_validation <- read_first_existing(
  c(
    "rainfall_episode_occurrence_blocked_validation_summary_v1.csv",
    "rainfall_episode_occurrence_analysis_validation_v1.csv"
  )
)

mjo_validation <- read_first_existing(
  c(
    "rainfall_mjo_onset_blocked_validation_summary_v1.csv",
    "rainfall_mjo_blocked_validation_summary_v1.csv"
  )
)

occurrence_acf <- read_first_existing(
  c(
    "rainfall_episode_occurrence_residual_acf_v1.csv",
    "rainfall_episode_occurrence_model_residual_acf_v1.csv"
  )
)

mjo_acf <- read_first_existing(c(
  "rainfall_mjo_onset_residual_acf_v1.csv",
  "rainfall_mjo_residual_acf_v1.csv"
))

# ============================================================
# Figure 1: National frequency effects
# ============================================================

frequency_national <- occurrence_effects[index_id %in% c("nino34", "dmi")]

sam_row <- sam_effects[grepl("sam", term, ignore.case = TRUE) |
                         index_id %in% c("sam", "sam_aao")]

if (nrow(sam_row) > 0L) {
  sam_row <- sam_row[1L]
  sam_row[, index_id := "sam_aao"]
  frequency_national <- rbindlist(list(frequency_national, sam_row),
                                  use.names = TRUE,
                                  fill = TRUE)
}

frequency_national[, index_label := label_index(index_id)]
frequency_national[, percent_change := 100 * (multiplicative_effect - 1)]
frequency_national[, `:=`(percent_low =
                            percent_change_low, percent_high =
                            percent_change_high)]
frequency_national[, index_label := factor(index_label, levels = c("Niño 3.4", "DMI", "SAM"))]

figure_1 <- ggplot(frequency_national,
                   aes(x = percent_change, y = index_label, colour = index_label)) +
  geom_vline(xintercept = 0,
             colour = "#455A64",
             linewidth = 0.55) +
  geom_errorbar(
    aes(xmin = percent_low, xmax = percent_high),
    orientation = "y",
    width = 0,
    linewidth = 0.9
  ) +
  geom_point(size = 3.4) +
  scale_colour_manual(values = index_colours, guide = "none") +
  scale_x_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "Large-scale climate modes alter Australian extreme-rainfall episode frequency",
    subtitle = "Multiplicative change in expected episode count per +1 standard deviation in each index",
    x = "Change in expected episode frequency",
    y = NULL,
    caption = paste0(
      "Niño 3.4 and DMI use the 1950–2022 national monthly model. ",
      "SAM uses the matched 1979–2022 model controlling for Niño 3.4 and DMI. ",
      "Negative Niño 3.4 effects imply more episodes toward La Niña-like conditions."
    )
  ) +
  publication_theme(11)

save_figure(figure_1, "figure_01_national_frequency_effects", 9.2, 4.8)

# ============================================================
# Figure 2: Frequency versus conditional severity
# ============================================================

frequency_component <- occurrence_effects[index_id %in% c("nino34", "dmi")]
frequency_component[, `:=`(response_label = "Episode frequency", component = "Occurrence")]

severity_component <- severity_effects[index_id %in% c("nino34", "dmi")]
severity_component[, response_label := unname(response_labels[response_id])]
severity_component[, component := "Conditional severity"]

frequency_severity <- rbindlist(
  list(frequency_component, severity_component),
  use.names = TRUE,
  fill = TRUE
)
frequency_severity[, index_label := label_index(index_id)]
frequency_severity[, percent_change := 100 * (multiplicative_effect - 1)]
frequency_severity[, `:=`(percent_low =
                            percent_change_low, percent_high =
                            percent_change_high)]
frequency_severity[, response_label := factor(response_label, levels = rev(
  c(
    "Episode frequency",
    "Duration",
    "Unique stations",
    "Simultaneous stations",
    "Maximum area",
    "Maximum rainfall",
    "Threshold ratio"
  )
))]

figure_2 <- ggplot(frequency_severity,
                   aes(x = percent_change, y = response_label, colour = index_label)) +
  geom_vline(xintercept = 0,
             colour = "#455A64",
             linewidth = 0.5) +
  geom_errorbar(
    aes(xmin = percent_low, xmax = percent_high),
    orientation = "y",
    position = position_dodge(width = 0.55),
    width = 0,
    linewidth = 0.75
  ) +
  geom_point(position = position_dodge(width = 0.55), size = 2.7) +
  facet_grid(component ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = index_colours, name = NULL) +
  scale_x_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "Teleconnections influence both how often episodes occur and how large they become",
    subtitle = "Effects per +1 SD in Niño 3.4 or DMI; conditional-severity estimates use episodes only",
    x = "Multiplicative change",
    y = NULL,
    caption = "Values below zero indicate fewer or smaller episodes at more positive index values."
  ) +
  publication_theme(10.5)

save_figure(figure_2,
            "figure_02_frequency_vs_conditional_severity",
            9.8,
            7.3)

# ============================================================
# Figure 3: Seasonal occurrence effects
# ============================================================

season_col <- first_existing_column(seasonal_effects, c("season", "stratum_id"))
seasonal_plot <- seasonal_effects[index_id %in% c("nino34", "dmi")]
seasonal_plot[, season := as.character(get(season_col))]
seasonal_plot[, index_label := label_index(index_id)]
seasonal_plot[, percent_change := 100 * (multiplicative_effect - 1)]
seasonal_plot[, `:=`(percent_low =
                       percent_change_low, percent_high =
                       percent_change_high)]
seasonal_plot[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]

figure_3 <- ggplot(seasonal_plot,
                   aes(x = percent_change, y = season, colour = index_label)) +
  geom_vline(xintercept = 0,
             colour = "#455A64",
             linewidth = 0.5) +
  geom_errorbar(
    aes(xmin = percent_low, xmax = percent_high),
    orientation = "y",
    position = position_dodge(width = 0.52),
    width = 0,
    linewidth = 0.8
  ) +
  geom_point(position = position_dodge(width = 0.52), size = 3) +
  scale_colour_manual(values = index_colours, name = NULL) +
  scale_x_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "ENSO and IOD associations vary across the seasonal cycle",
    subtitle = "Season-specific effects from the full 876-month interaction model",
    x = "Change in expected monthly episode frequency per +1 SD",
    y = "Episode-start season",
    caption = paste0(
      "Formal heterogeneity tests: Niño 3.4 p = 0.222; DMI p = 0.019. ",
      "DMI therefore shows clearer evidence of genuinely different seasonal slopes."
    )
  ) +
  publication_theme(11)

save_figure(figure_3, "figure_03_seasonal_occurrence_effects", 9.2, 5.5)

# ============================================================
# Figure 4: State/territory occurrence effects
# ============================================================

state_col <- first_existing_column(state_effects, c("state_id", "stratum_id"))
state_plot <- state_effects[index_id %in% c("nino34", "dmi")]
state_plot[, state_id := as.character(get(state_col))]
state_plot[, index_label := label_index(index_id)]
state_plot[, percent_change := 100 * (multiplicative_effect - 1)]
state_plot[, `:=`(percent_low =
                    percent_change_low, percent_high =
                    percent_change_high)]
state_order <- state_plot[, .(mean_effect = mean(percent_change)), by = state_id][order(mean_effect)]$state_id
state_plot[, state_id := factor(state_id, levels = state_order)]

figure_4 <- ggplot(state_plot,
                   aes(x = percent_change, y = state_id, colour = index_label)) +
  geom_vline(xintercept = 0,
             colour = "#455A64",
             linewidth = 0.5) +
  geom_errorbar(
    aes(xmin = percent_low, xmax = percent_high),
    orientation = "y",
    position = position_dodge(width = 0.58),
    width = 0,
    linewidth = 0.75
  ) +
  geom_point(position = position_dodge(width = 0.58), size = 2.8) +
  scale_colour_manual(values = index_colours, name = NULL) +
  scale_x_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "Teleconnection associations have distinct geographic signatures",
    subtitle = "Monthly counts of episodes affecting each state; memberships are non-exclusive",
    x = "Change in expected episode frequency per +1 SD",
    y = NULL,
    caption = paste0(
      "An episode affecting multiple states contributes to every affected state. ",
      "State estimates therefore describe episode incidence, not mutually exclusive regional totals."
    )
  ) +
  publication_theme(11)

save_figure(figure_4, "figure_04_state_occurrence_effects", 9.4, 6.1)

# ============================================================
# Figure 5: Continuous MJO phase-space onset surface
# ============================================================

rmm1_row <- mjo_onset_effects[term == "rmm1"]
rmm2_row <- mjo_onset_effects[term == "rmm2"]

if (nrow(rmm1_row) != 1L || nrow(rmm2_row) != 1L) {
  stop("Could not identify unique rmm1 and rmm2 onset coefficients.",
       call. = FALSE)
}

beta_rmm1 <- log(rmm1_row$multiplicative_effect)

beta_rmm2 <- log(rmm2_row$multiplicative_effect)

mjo_surface <- data.table::CJ(rmm1 = seq(-3, 3, length.out = 181),
                              rmm2 = seq(-3, 3, length.out = 181))
mjo_surface[, relative_rate := exp(beta_rmm1 * rmm1 + beta_rmm2 * rmm2)]

phase_angles <- 2 * pi * (0:7) / 8
phase_labels <- data.table(
  phase = 1:8,
  x = 2.65 * cos(phase_angles),
  y = 2.65 * sin(phase_angles)
)

figure_5 <- ggplot(mjo_surface, aes(x = rmm1, y = rmm2, fill = relative_rate)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(
    aes(z = relative_rate),
    colour = "white",
    alpha = 0.65,
    linewidth = 0.35,
    bins = 8
  ) +
  geom_hline(yintercept = 0,
             colour = "#455A64",
             linewidth = 0.35) +
  geom_vline(xintercept = 0,
             colour = "#455A64",
             linewidth = 0.35) +
  geom_text(
    data = phase_labels,
    aes(x = x, y = y, label = phase),
    inherit.aes = FALSE,
    colour = "#263238",
    fontface = "bold",
    size = 3.7
  ) +
  coord_equal(xlim = c(-3, 3),
              ylim = c(-3, 3),
              expand = FALSE) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 1,
    name = "Relative\nonset rate"
  ) +
  labs(
    title = "MJO phase-space position alters daily extreme-rainfall episode onset",
    subtitle = "Relative onset rate from the continuous RMM1/RMM2 model, holding background climate state constant",
    x = "RMM1",
    y = "RMM2",
    caption = paste0(
      "The surface is relative to RMM1 = 0 and RMM2 = 0. ",
      "Numbers mark approximate sectors only; authoritative Wheeler–Hendon phase labels should be added during final editorial production."
    )
  ) +
  publication_theme(10.5)

save_figure(figure_5, "figure_05_mjo_phase_space_onset_surface", 7.8, 7.2)

# ============================================================
# Figure 6: MJO phase-specific onset effects
# ============================================================

phase_col <- first_existing_column(mjo_phase_effects, c("phase", "mjo_phase"))
phase_plot <- copy(mjo_phase_effects)
phase_plot[, phase := as.integer(get(phase_col))]
phase_plot[, percent_change := 100 * (multiplicative_effect - 1)]
phase_plot[, `:=`(percent_low =
                    percent_change_low, percent_high =
                    percent_change_high)]
phase_plot[, phase := factor(phase, levels = 1:8)]

figure_6 <- ggplot(phase_plot,
                   aes(x = phase, y = percent_change, fill = percent_change > 0)) +
  geom_hline(yintercept = 0,
             colour = "#455A64",
             linewidth = 0.5) +
  geom_col(width = 0.7, alpha = 0.88) +
  geom_errorbar(
    aes(ymin = percent_low, ymax = percent_high),
    width = 0.18,
    linewidth = 0.7,
    colour = "#263238"
  ) +
  scale_fill_manual(values = c(`FALSE` = "#2166AC", `TRUE` = "#B2182B"),
                    guide = "none") +
  scale_y_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "Pooling active MJO phases obscures opposing onset associations",
    subtitle = "Active phases relative to inactive MJO, controlling for ENSO, IOD, SAM, seasonality and time",
    x = "Active MJO phase",
    y = "Change in expected daily episode starts",
    caption = "Phases 1, 2 and 8 show clearly lower onset rates; phases 4–6 have positive but less precisely resolved estimates."
  ) +
  publication_theme(11)

save_figure(figure_6,
            "figure_06_mjo_phase_specific_onset_effects",
            9.2,
            5.7)

# ============================================================
# Figure 7: ENSO and IOD lag decay
# ============================================================

lag_plot <- occurrence_lags[index_id %in% c("nino34", "dmi")]
lag_plot[, index_label := label_index(index_id)]
lag_plot[, percent_change := 100 * (multiplicative_effect - 1)]
lag_plot[, `:=`(percent_low =
                  percent_change_low, percent_high =
                  percent_change_high)]

figure_7 <- ggplot(
  lag_plot,
  aes(
    x = lag_months,
    y = percent_change,
    colour = index_label,
    group = index_label
  )
) +
  geom_hline(yintercept = 0,
             colour = "#455A64",
             linewidth = 0.5) +
  geom_ribbon(
    aes(ymin = percent_low, ymax = percent_high, fill = index_label),
    colour = NA,
    alpha = 0.13
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.7) +
  scale_colour_manual(values = index_colours, name = NULL) +
  scale_fill_manual(values = index_colours, name = NULL) +
  scale_x_continuous(breaks = 0:3) +
  scale_y_continuous(
    labels = function(x)
      paste0(x, "%")
  ) +
  labs(
    title = "Teleconnection associations weaken with antecedent lag",
    subtitle = "Separate models at lags 0–3; correlated lags are not fitted simultaneously",
    x = "Index lag before episode month (months)",
    y = "Change in expected monthly episode frequency per +1 SD",
    caption = "Niño 3.4 remains associated through three months; DMI weakens substantially by lag 3."
  ) +
  publication_theme(11)

save_figure(figure_7, "figure_07_enso_iod_lag_decay", 9.2, 5.6)

# ============================================================
# Figure 8: Model validation and residual diagnostics
# ============================================================

occurrence_acf_plot <- copy(occurrence_acf)
occurrence_lag_col <- first_existing_column(occurrence_acf_plot,
                                            c("residual_lag_months", "lag_months", "lag"))
occurrence_acf_col <- first_existing_column(occurrence_acf_plot, c("residual_autocorrelation", "acf"))

if ("model_id" %in% names(occurrence_acf_plot)) {
  occurrence_acf_plot <- occurrence_acf_plot[model_id == "M3_nino34_dmi_lag0"]
}
occurrence_acf_plot[, lag := as.integer(get(occurrence_lag_col))]
occurrence_acf_plot <-
  occurrence_acf_plot[lag >
                        0L]
occurrence_acf_plot[, acf := as.numeric(get(occurrence_acf_col))]

mjo_acf_plot <- copy(mjo_acf)
mjo_lag_col <- first_existing_column(mjo_acf_plot, c("lag_days", "lag"))
mjo_acf_col <- first_existing_column(mjo_acf_plot, c("residual_autocorrelation", "acf"))
if ("model_id" %in% names(mjo_acf_plot)) {
  mjo_acf_plot <- mjo_acf_plot[model_id == "D1_rmm_coordinates"]
}
mjo_acf_plot[, lag := as.integer(get(mjo_lag_col))]
mjo_acf_plot <-
  mjo_acf_plot[lag >
                 0L]
mjo_acf_plot[, acf := as.numeric(get(mjo_acf_col))]

panel_a <- ggplot(occurrence_acf_plot[lag <= 24], aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0,
             colour = "#455A64",
             linewidth = 0.4) +
  geom_col(fill = "#2166AC", width = 0.72) +
  labs(title = "Monthly occurrence model", x = "Lag (months)", y = "Residual autocorrelation") +
  publication_theme(9.8)

panel_b <- ggplot(mjo_acf_plot[lag <= 30], aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0,
             colour = "#455A64",
             linewidth = 0.4) +
  geom_col(fill = "#B2182B", width = 0.72) +
  labs(title = "Daily MJO onset model", x = "Lag (days)", y = "Residual autocorrelation") +
  publication_theme(9.8)

figure_8 <- panel_a + panel_b +
  plot_annotation(
    title = "Residual dependence is modest after climate-state and seasonal adjustment",
    subtitle = "The daily MJO model retains a small lag-1 correlation that decays rapidly",
    caption = paste0(
      "Contiguous blocked validation reproduced observed totals closely: ",
      "5,630 monthly-model episodes and 3,269 modern daily episode starts."
    )
  )

save_figure(figure_8, "figure_08_model_residual_diagnostics", 10.2, 5.4)

# ============================================================
# Figure inventory
# ============================================================

figure_inventory <- data.table::data.table(
  figure = 1:8,
  file_stem = c(
    "figure_01_national_frequency_effects",
    "figure_02_frequency_vs_conditional_severity",
    "figure_03_seasonal_occurrence_effects",
    "figure_04_state_occurrence_effects",
    "figure_05_mjo_phase_space_onset_surface",
    "figure_06_mjo_phase_specific_onset_effects",
    "figure_07_enso_iod_lag_decay",
    "figure_08_model_residual_diagnostics"
  ),
  manuscript_role = c(
    "Primary national teleconnection frequency result",
    "Occurrence versus conditional severity",
    "Seasonal heterogeneity",
    "Non-exclusive geographic pattern",
    "Continuous intraseasonal MJO phase-space result",
    "Categorical MJO phase interpretation",
    "Lag sensitivity",
    "Model diagnostics and supplementary validation"
  )
)

data.table::fwrite(
  figure_inventory,
  file.path(
    table_dir,
    "rainfall_teleconnection_figure_inventory_v1.csv"
  )
)

saveRDS(
  list(
    figure_inventory = figure_inventory,
    source_tables = list.files(
      table_dir,
      pattern = "rainfall.*(occurrence|severity|seasonal|state|mjo|residual).*\\.csv$",
      full.names = TRUE,
      ignore.case = TRUE
    )
  ),
  file.path(
    input_dir,
    "rainfall_teleconnection_figure_provenance_v1.rds"
  ),
  compress = "xz"
)

message("\n========================================")
message("RAINFALL TELECONNECTION FIGURES COMPLETE")
message("========================================\n")
print(figure_inventory)
message("\nFigures written to: ",
        normalizePath(figure_dir, winslash = "/"))
