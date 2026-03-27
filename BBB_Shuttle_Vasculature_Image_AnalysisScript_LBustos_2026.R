# ================================================================================== #
# Figure 6 Vasculature mean Cy5-signal Subcellular Compartment Analysis 
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# This code is usable for segmented vasculature using the IN Carta image analysis
# software. This code is using subcellular object data from segmented Vasculature and  
# the mean Cy5 signal in those objects (subcellular compartments).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# LBustos - Updated 2026 :)
# ================================================================================= #

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(stringr)
  library(rlang)
  library(ggplot2)
  library(scales)
  library(grid)
})

# ============================================================================= #
# ------------------------------------ Setup ---------------------------------- #
# ============================================================================= #

cell_type <- "Vasc"   # Enter what is the cell type is the segmented name of your IN Carta File "Vasc", "Endo", whatever.

project_dir <- NULL

if (is.null(project_dir)) {
  project_dir <- getwd()
}

# Main input data for each compartment - please direct to FOLDER where the EEA1, RAB11, LAMP1 Imaging data is located
compartment_dirs <- list(
  EEA1  = file.path(project_dir, "Data", "EEA1"),
  RAB11 = file.path(project_dir, "Data", "RAB11"),
  LAMP1 = file.path(project_dir, "Data", "LAMP1")
)

# Output Data
out_dir   <- file.path(project_dir, "Output", "Compartment_Data")
plots_dir <- file.path(project_dir, "Output", paste0(cell_type, "_plots"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)


well_label_filter <- NULL   # Well Label should look like this: "A - 1" based off the In Carta data output

# Group used for normalization
reference_group <- "A" #For this dataset it was the Naive group and they were group A

# Map plate group letters to display labels
group_map <- c(
  A = "Naive",
  G = "1hr Post Dose 1",
  H = "3hrs Post Dose 1",
  I = "24hrs Post Dose 1",
  J = "1wk Post Dose 1",
  K = "1wk Post Dose 2"
)

group_levels <- unname(group_map)

# Metadata columns to keep from object-level data
meta_cols <- c("Plate ID", "WELL LABEL", "Row", "Column", "FOV", "Z", "T", "Object ID")

# ==================================================================================== #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Compartment Labels ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ # 
# ==================================================================================== #

compartment_specs <- tibble::tribble(
  ~compartment_key, ~compartment_label,      ~file_pattern,                      ~target_col,                                                                  ~fuzzy_pattern,                                                        ~value_col,
  "EEA1",           "EEA1+ Compartment",     "Early Endosome_ObjectData.*\\.csv$", "Early Endosome Mean Intensity - Local Background 3 : None (2) - Cy5",        "Early\\s*Endosome\\s*Mean\\s*Intensity.*Local\\s*Background.*3.*Cy5", "EE_mean_intensity3_bg_sub",
  "RAB11",          "RAB11+ Compartment",    "RecycEndo_ObjectData.*\\.csv$",      "RecycEndo Mean Intensity - Local Background 3 : None (2) - Cy5",             "RecycEndo.*Mean\\s*Intensity.*Local\\s*Background.*3.*Cy5",           "RE_mean_intensity3_bg_sub",
  "LAMP1",          "LAMP1+ Compartment",    "Lysosome_ObjectData.*\\.csv$",       "Lysosome Mean Intensity - Local Background 3 : None (2) - Cy5",              "Lysosome.*Mean\\s*Intensity.*Local\\s*Background.*3.*Cy5",            "LY_mean_intensity3_bg_sub"
)

compartment_palette <- c(
  "EEA1+ Compartment"  = "#94A323",
  "RAB11+ Compartment" = "#F3A546",
  "LAMP1+ Compartment" = "#CF3E53"
)

# =================================================================================== #
# --------------------------------- Helper Functions -------------------------------- #
# =================================================================================== #

expand_path <- function(p) {
  normalizePath(path.expand(p), winslash = "/", mustWork = FALSE)
}

fix_well_label_col <- function(df) {
  if (!("WELL LABEL" %in% names(df))) {
    well_hit <- names(df)[stringr::str_detect(
      names(df),
      stringr::regex("^WELL\\s*LAB", ignore_case = TRUE)
    )]
    if (length(well_hit)) {
      df <- dplyr::rename(df, `WELL LABEL` = !!rlang::sym(well_hit[1]))
    }
  }
  df
}

find_signal_col <- function(df, target_col, fuzzy_pattern, file_basename) {
  if (target_col %in% names(df)) {
    return(target_col)
  }
  
  cand <- names(df)[stringr::str_detect(
    names(df),
    stringr::regex(fuzzy_pattern, ignore_case = TRUE)
  )]
  
  if (!length(cand)) {
    warning("Missing expected signal column in file: ", file_basename)
    return(NULL)
  }
  
  cand[1]
}

read_one_object_file <- function(fp, spec_row, meta_cols) {
  grp <- basename(dirname(fp))
  
  df <- tryCatch(
    readr::read_csv(fp, show_col_types = FALSE),
    error = function(e) {
      warning("Failed to read ", basename(fp), ": ", e$message)
      return(NULL)
    }
  )
  if (is.null(df)) return(NULL)
  
  df <- fix_well_label_col(df)
  
  signal_col <- find_signal_col(
    df = df,
    target_col = spec_row$target_col,
    fuzzy_pattern = spec_row$fuzzy_pattern,
    file_basename = basename(fp)
  )
  if (is.null(signal_col)) return(NULL)
  
  out <- df %>%
    dplyr::select(dplyr::any_of(c(meta_cols, signal_col))) %>%
    dplyr::rename(!!spec_row$value_col := !!rlang::sym(signal_col)) %>%
    dplyr::mutate(
      !!spec_row$value_col := suppressWarnings(as.numeric(.data[[spec_row$value_col]])),
      .group = grp,
      .source_file = basename(fp),
      Compartment = spec_row$compartment_label,
      CellType = cell_type
    )
  
  out
}

discover_files <- function(main_dir, file_pattern) {
  files_1 <- list.files(
    path = main_dir,
    pattern = file_pattern,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  files_2 <- Sys.glob(file.path(main_dir, "*", "*.csv"))
  files_3 <- Sys.glob(file.path(main_dir, "*", "*.CSV"))
  
  all_files <- unique(c(files_1, files_2, files_3))
  all_files[str_detect(basename(all_files), regex(file_pattern, ignore_case = TRUE))]
}

summarise_by_well <- function(raw_df, value_col, reference_group) {
  by_well <- raw_df %>%
    dplyr::group_by(CellType, Compartment, .group, `Plate ID`, `WELL LABEL`) %>%
    dplyr::summarise(
      mean_mean_intensity3_bg_sub = mean(.data[[value_col]], na.rm = TRUE),
      sd_mean_intensity3_bg_sub   = sd(.data[[value_col]], na.rm = TRUE),
      n_cells                     = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::arrange(.group, `Plate ID`, `WELL LABEL`)
  
  ref_mean <- by_well %>%
    dplyr::filter(.group == reference_group) %>%
    dplyr::summarise(
      ref_mean = mean(mean_mean_intensity3_bg_sub, na.rm = TRUE)
    ) %>%
    dplyr::pull(ref_mean)
  
  if (length(ref_mean) == 0 || is.na(ref_mean)) {
    stop("Reference group '", reference_group, "' was not found or had only NA values.")
  }
  
  by_well %>%
    dplyr::mutate(
      reference_group = reference_group,
      reference_mean_mean_intensity3_bg_sub = ref_mean,
      mean_mean_intensity3_bg_sub_norm = mean_mean_intensity3_bg_sub / ref_mean,
      mean_mean_intensity3_bg_sub_norm_A0 = dplyr::if_else(.group == reference_group, 0, mean_mean_intensity3_bg_sub_norm)
    )
}

make_summary_filename <- function(cell_type, compartment_key, reference_group) {
  file.path(
    out_dir,
    paste0(cell_type, "_", compartment_key, "_MeanCy5_byWell_normTo", reference_group, ".csv")
  )
}

infer_compartment_from_summary_file <- function(fp) {
  base <- basename(fp)
  
  dplyr::case_when(
    str_detect(base, regex("_EEA1_",  ignore_case = TRUE)) ~ "EEA1+ Compartment",
    str_detect(base, regex("_RAB11_", ignore_case = TRUE)) ~ "RAB11+ Compartment",
    str_detect(base, regex("_LAMP1_", ignore_case = TRUE)) ~ "LAMP1+ Compartment",
    TRUE ~ "Other"
  )
}

read_summary_file <- function(fp) {
  df <- tryCatch(
    read_csv(fp, show_col_types = FALSE),
    error = function(e) {
      warning("Failed to read summary file ", basename(fp), ": ", e$message)
      return(NULL)
    }
  )
  if (is.null(df)) return(NULL)
  
  df %>%
    dplyr::mutate(
      Compartment = infer_compartment_from_summary_file(fp)
    )
}

pretty_group_label <- function(x) {
  x |>
    stringr::str_replace("1hr Post Dose 1",   "1hr Post\nDose 1") |>
    stringr::str_replace("3hrs Post Dose 1",  "3hrs Post\nDose 1") |>
    stringr::str_replace("24hrs Post Dose 1", "24hrs Post\nDose 1") |>
    stringr::str_replace("1wk Post Dose 1",   "1wk Post\nDose 1") |>
    stringr::str_replace("1wk Post Dose 2",   "1wk Post\nDose 2")
}

safe_loess_predict <- function(df) {
  x  <- df$x_num
  xs <- seq(min(x), max(x), length.out = 200)
  
  # If too few points for a reasonable LOESS fit, fall back to linear interpolation
  if (nrow(df) < 4 || dplyr::n_distinct(df$x_num) < 4) {
    return(tibble::tibble(
      x_num  = xs,
      mean_s = approx(x = df$x_num, y = df$mean,      xout = xs, rule = 2)$y,
      lo_s   = approx(x = df$x_num, y = df$mean - df$sd, xout = xs, rule = 2)$y,
      hi_s   = approx(x = df$x_num, y = df$mean + df$sd, xout = xs, rule = 2)$y
    ))
  }
  
  lo_mean <- loess(mean ~ x, data = df, span = 0.8)
  lo_lo   <- loess(I(mean - sd) ~ x, data = df, span = 0.8)
  lo_hi   <- loess(I(mean + sd) ~ x, data = df, span = 0.8)
  
  tibble::tibble(
    x_num  = xs,
    mean_s = predict(lo_mean, xs),
    lo_s   = predict(lo_lo, xs),
    hi_s   = predict(lo_hi, xs)
  )
}

# ================================================================================= #
# ----- Lets get that Mean Cy5 Signal (background Sub) for Each Compartment ------- #
# ================================================================================= #

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

all_bywell_files <- c()

for (i in seq_len(nrow(compartment_specs))) {
  spec <- compartment_specs[i, ]
  comp_key <- spec$compartment_key
  main_dir <- compartment_dirs[[comp_key]]
  
  if (is.null(main_dir) || !dir.exists(main_dir)) {
    warning("Skipping ", comp_key, ": directory not found -> ", main_dir)
    next
  }
  
  message("\n=======beep===beep======boop==============")
  message("Processing compartment: ", comp_key)
  message("Input dir: ", main_dir)
  
  files <- discover_files(main_dir, spec$file_pattern)
  
  if (length(files) == 0) {
    warning("OOPS! No matching files found for ", comp_key, " under: ", main_dir)
    next
  }
  
  message("Found ", length(files), " file(s).")
  
  raw <- purrr::map_dfr(
    files,
    ~ read_one_object_file(.x, spec_row = spec, meta_cols = meta_cols)
  )
  
  if (nrow(raw) == 0) {
    warning("No rows loaded for compartment ", comp_key)
    next
  }
  
  if (!is.null(well_label_filter)) {
    raw <- raw %>% dplyr::filter(`WELL LABEL` == well_label_filter)
  }
  
  raw <- raw %>%
    tidyr::drop_na(!!rlang::sym(spec$value_col))
  
  if (nrow(raw) == 0) {
    warning("All rows dropped after NA filtering for ", comp_key)
    next
  }
  
  by_well <- summarise_by_well(
    raw_df = raw,
    value_col = spec$value_col,
    reference_group = reference_group
  )
  
  out_file <- make_summary_filename(cell_type, comp_key, reference_group)
  readr::write_csv(by_well, out_file)
  
  all_bywell_files <- c(all_bywell_files, out_file)
  
  message("Yay! Saved summary: ", out_file)
}

if (length(all_bywell_files) == 0) {
  stop("Oops! No compartment summaries were generated.")
}

# =============================================================================== #
# ----------------- Combine ALL Compartment Data into a Nice Summary :) --------- #
# =============================================================================== #

wide_all <- purrr::map_dfr(all_bywell_files, read_summary_file)

if (!nrow(wide_all)) {
  stop("No rows loaded from generated by-well summary CSVs.")
}

if (!"mean_mean_intensity3_bg_sub_norm" %in% names(wide_all)) {
  stop("Expected column 'mean_mean_intensity3_bg_sub_norm' not found.")
}

long_dat <- wide_all %>%
  dplyr::mutate(
    GroupLabel = dplyr::recode(as.character(.group), !!!group_map, .default = as.character(.group)),
    GroupLabel = factor(GroupLabel, levels = group_levels),
    Compartment = factor(
      Compartment,
      levels = c("EEA1+ Compartment", "RAB11+ Compartment", "LAMP1+ Compartment")
    ),
    Value = mean_mean_intensity3_bg_sub_norm
  ) %>%
  dplyr::filter(!is.na(Value))

summary_df <- long_dat %>%
  dplyr::group_by(CellType, GroupLabel, Compartment) %>%
  dplyr::summarise(
    mean = mean(Value, na.rm = TRUE),
    sd   = sd(Value, na.rm = TRUE),
    n    = dplyr::n(),
    .groups = "drop"
  )

plots_dir <- file.path(out_dir, paste0(cell_type, "_plots"))
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

# Global y axis shared across all compartment plots
global_y_min <- min(summary_df$mean - summary_df$sd, na.rm = TRUE)
global_y_max <- max(summary_df$mean + summary_df$sd, na.rm = TRUE)

y_margin <- 0.05 * (global_y_max - global_y_min)
global_y_limits <- c(global_y_min - y_margin, global_y_max + y_margin)

pos <- position_jitter(width = 0.05, height = 0, seed = 42)

# ============================================================================= #
# ~~~~~~~~~~~~~~ Nice Individual Plots of Each Compartment ~~~~~~~~~~~~~~~~~~~~ #
# ============================================================================= #

# These are not included in the manuscript, but are nice to have for presentations

compartments_to_plot <- levels(summary_df$Compartment)
compartments_to_plot <- compartments_to_plot[compartments_to_plot %in% unique(as.character(summary_df$Compartment))]

for (compartment_name in compartments_to_plot) {
  
  sum_df_comp <- summary_df %>%
    dplyr::filter(Compartment == compartment_name) %>%
    dplyr::mutate(x_num = as.numeric(GroupLabel))
  
  long_dat_comp <- long_dat %>%
    dplyr::filter(Compartment == compartment_name) %>%
    dplyr::mutate(x_num = as.numeric(GroupLabel))
  
  this_col <- compartment_palette[[as.character(compartment_name)]]
  
  smooth_df <- safe_loess_predict(sum_df_comp)
  
  p_comp <- ggplot() +
    geom_ribbon(
      data = smooth_df,
      aes(x = x_num, ymin = lo_s, ymax = hi_s),
      fill = scales::alpha(this_col, 0.20),
      color = NA
    ) +
    geom_line(
      data = smooth_df,
      aes(x = x_num, y = mean_s),
      color = this_col,
      linewidth = 0.7
    ) +
    geom_point(
      data = sum_df_comp,
      aes(x = x_num, y = mean),
      color = this_col,
      size = 1.5,
      shape = 15
    ) +
    geom_point(
      data = long_dat_comp,
      aes(x = x_num, y = Value),
      position = pos,
      size = 1.3,
      alpha = 0.55,
      color = this_col
    ) +
    geom_point(
      data = long_dat_comp,
      aes(x = x_num, y = Value),
      position = pos,
      shape = 21,
      fill = NA,
      colour = "black",
      stroke = 0.3,
      size = 1.75
    ) +
    scale_x_continuous(
      breaks = seq_along(group_levels),
      labels = pretty_group_label(group_levels),
      expand = expansion(mult = c(0.03, 0.08))
    ) +
    scale_y_continuous(
      limits = global_y_limits,
      labels = scales::label_number(big.mark = ","),
      breaks = scales::breaks_pretty(9)
    ) +
    labs(x = NULL, y = NULL, title = NULL) +
    theme_classic(base_size = 12) +
    theme(
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position    = "none",
      axis.text.x        = element_text(size = 9, face = "bold", color = "black"),
      axis.text.y        = element_text(size = 8, face = "bold", color = "black"),
      axis.title.y       = element_blank(),
      axis.title.x       = element_blank(),
      plot.title         = element_blank(),
      plot.margin        = margin(5, 5, 5, 5),
      axis.line.x.bottom = element_line(linewidth = 0.25),
      axis.line.y.left   = element_line(linewidth = 0.25),
      axis.ticks         = element_line(linewidth = 0.5)
    )
  
  print(p_comp)
  
  short_name <- gsub("\\+?\\s*Compartment", "", compartment_name)
  short_name <- gsub("\\s+", "", short_name)
  
  ggsave(
    filename = file.path(plots_dir, paste0(cell_type, "_meanBGsub_norm_", short_name, ".tif")),
    plot = p_comp,
    width = 7,
    height = 2.5,
    dpi = 1200
  )
  
  ggsave(
    filename = file.path(plots_dir, paste0(cell_type, "_meanBGsub_norm_", short_name, "_big.tif")),
    plot = p_comp,
    width = 7,
    height = 4,
    dpi = 1200
  )
}

# ============================================================================= #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ FIGURE 6D ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~ Combined Plot of With ALL Compartments ~~~~~~~~~~~~~~~~ #
# ============================================================================= #


make_smoothed_overlay <- function(comp_subset, file_stub) {
  
  sum_sub <- summary_df %>%
    dplyr::filter(Compartment %in% comp_subset) %>%
    dplyr::mutate(x_num = as.numeric(GroupLabel))
  
  long_sub <- long_dat %>%
    dplyr::filter(Compartment %in% comp_subset) %>%
    dplyr::mutate(x_num = as.numeric(GroupLabel))
  
  pal_sub <- compartment_palette[comp_subset]
  
  smooth_df_all <- sum_sub %>%
    dplyr::group_by(Compartment) %>%
    dplyr::group_split() %>%
    purrr::map_dfr(function(df) {
      sm <- safe_loess_predict(df)
      sm$Compartment <- df$Compartment[1]
      sm
    })
  
  p <- ggplot() +
    geom_ribbon(
      data = smooth_df_all,
      aes(x = x_num, ymin = lo_s, ymax = hi_s, fill = Compartment),
      alpha = 0.20,
      color = NA
    ) +
    geom_line(
      data = smooth_df_all,
      aes(x = x_num, y = mean_s, color = Compartment),
      linewidth = 0.7
    ) +
    geom_point(
      data = sum_sub,
      aes(x = x_num, y = mean, color = Compartment),
      size = 1.5,
      shape = 15
    ) +
    geom_point(
      data = long_sub,
      aes(x = x_num, y = Value, color = Compartment),
      position = pos,
      size = 1.3,
      alpha = 0.55
    ) +
    geom_point(
      data = long_sub,
      aes(x = x_num, y = Value),
      position = pos,
      shape = 21,
      fill = NA,
      colour = "black",
      stroke = 0.3,
      size = 1.75
    ) +
    scale_x_continuous(
      breaks = seq_along(group_levels),
      labels = pretty_group_label(group_levels),
      expand = expansion(mult = c(0.03, 0.05))
    ) +
    scale_y_continuous(
      limits = global_y_limits,
      labels = scales::label_number(big.mark = ","),
      breaks = scales::breaks_pretty(9)
    ) +
    scale_colour_manual(values = pal_sub) +
    scale_fill_manual(values = scales::alpha(pal_sub, 0.20)) +
    labs(x = NULL, y = NULL, title = NULL, color = NULL, fill = NULL) +
    theme_classic(base_size = 12) +
    theme(
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position    = "top",
      legend.title       = element_blank(),
      legend.text        = element_text(size = 8, face = "bold"),
      legend.key.width   = unit(10, "pt"),
      legend.key.height  = unit(10, "pt"),
      legend.margin      = margin(t = 0, r = 0, b = -5, l = 0),
      axis.text.x        = element_text(size = 9, face = "bold", color = "black"),
      axis.text.y        = element_text(size = 8, face = "bold", color = "black"),
      axis.title.x       = element_blank(),
      axis.title.y       = element_blank(),
      plot.title         = element_blank(),
      plot.margin        = margin(5, 5, 5, 5),
      axis.line.x.bottom = element_line(linewidth = 0.25),
      axis.line.y.left   = element_line(linewidth = 0.25),
      axis.ticks         = element_line(linewidth = 0.5)
    )
  
  print(p)
  
  ggsave(
    filename = file.path(plots_dir, paste0(file_stub, ".tif")),
    plot = p,
    width = 7,
    height = 2.5,
    dpi = 1200
  )
  
  ggsave(
    filename = file.path(plots_dir, paste0(file_stub, "_big.tif")),
    plot = p,
    width = 7,
    height = 4,
    dpi = 1200
  )
}

make_smoothed_overlay(
  comp_subset = c("EEA1+ Compartment", "RAB11+ Compartment", "LAMP1+ Compartment"),
  file_stub   = paste0(cell_type, "_meanBGsub_norm_smoothedOverlay_all3")
)

message("\nPipeline complete.")
message("Summary CSVs saved in: ", out_dir)
message("Plots saved in: ", plots_dir)
