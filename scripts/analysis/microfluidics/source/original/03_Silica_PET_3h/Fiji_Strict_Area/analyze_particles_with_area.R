#!/usr/bin/env Rscript

# ============================================================
# Analyze Fiji particle counts + white mask area
# ============================================================
#
# Usage:
#   Rscript analyze_particles_with_area.R input_csv output_plot_dir
#
# Produces:
#   Count plots:
#     01_count_absolute_4_groups
#     02_count_foldchange_4_groups
#     03_count_absolute_silica_vs_pet_significance
#     04_count_foldchange_silica_vs_pet_significance
#
#   White area plots:
#     05_area_absolute_4_groups
#     06_area_foldchange_4_groups
#     07_area_absolute_silica_vs_pet_significance
#     08_area_foldchange_silica_vs_pet_significance
#
# Excludes all series where qc_reason contains "high".
# ============================================================

required_packages <- c("tidyverse", "RColorBrewer")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(RColorBrewer)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript analyze_particles_with_area.R input_csv output_plot_dir")
}

csv_file <- args[[1]]
plot_dir <- args[[2]]

if (!file.exists(csv_file)) {
  stop("Input CSV not found: ", csv_file)
}

dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

message("Reading: ", csv_file)
message("Output dir: ", plot_dir)

# ------------------------------------------------------------
# Data import
# ------------------------------------------------------------

df_raw <- read_csv(csv_file, show_col_types = FALSE) %>%
  mutate(
    series = as.integer(series),
    timepoint = as.integer(timepoint),
    count = as.numeric(count),
    qc_reason = replace_na(as.character(qc_reason), ""),
    white_um2_before_ws = as.numeric(white_um2_before_ws),
    white_fraction_before_ws = as.numeric(white_fraction_before_ws),
    white_um2_after_ws = as.numeric(white_um2_after_ws),
    white_fraction_after_ws = as.numeric(white_fraction_after_ws)
  )

# Use white area before watershed as the main area metric.
# Watershed can split objects and alter boundaries; before-watershed area better reflects total positive signal.
df_raw <- df_raw %>%
  mutate(
    white_area_um2 = white_um2_before_ws,
    white_area_fraction = white_fraction_before_ws
  )

# ------------------------------------------------------------
# Exclude series with high-QC
# ------------------------------------------------------------

excluded_series <- df_raw %>%
  filter(str_detect(qc_reason, regex("high", ignore_case = TRUE))) %>%
  distinct(series) %>%
  arrange(series)

write_csv(excluded_series, file.path(plot_dir, "excluded_series_due_to_high_qc.csv"))

message("Excluded series due to high-QC: ", nrow(excluded_series))

if (nrow(excluded_series) > 0) {
  print(excluded_series)
}

df <- df_raw %>%
  filter(!series %in% excluded_series$series)

# ------------------------------------------------------------
# Group definitions
# ------------------------------------------------------------

df <- df %>%
  mutate(
    group4 = case_when(
      series >= 1   & series <= 25  ~ "Silica 1",
      series >= 26  & series <= 63  ~ "Silica 2",
      series >= 64  & series <= 101 ~ "PET 1",
      series >= 102                 ~ "PET 2",
      TRUE ~ NA_character_
    ),
    material = case_when(
      group4 %in% c("Silica 1", "Silica 2") ~ "Silica",
      group4 %in% c("PET 1", "PET 2") ~ "PET",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(group4), !is.na(material)) %>%
  mutate(
    group4 = factor(group4, levels = c("Silica 1", "Silica 2", "PET 1", "PET 2")),
    material = factor(material, levels = c("Silica", "PET")),
    timepoint_f = factor(timepoint, levels = sort(unique(timepoint)))
  )

# ------------------------------------------------------------
# Fold changes per series
# ------------------------------------------------------------

df <- df %>%
  group_by(series) %>%
  arrange(timepoint, .by_group = TRUE) %>%
  mutate(
    baseline_count = count[timepoint == min(timepoint)][1],
    count_fold_change = if_else(baseline_count > 0, count / baseline_count, NA_real_),
    baseline_area_um2 = white_area_um2[timepoint == min(timepoint)][1],
    area_fold_change = if_else(baseline_area_um2 > 0, white_area_um2 / baseline_area_um2, NA_real_)
  ) %>%
  ungroup()

problem_baselines <- df %>%
  distinct(series, group4, material, baseline_count, baseline_area_um2) %>%
  filter(
    is.na(baseline_count) | baseline_count <= 0 |
      is.na(baseline_area_um2) | baseline_area_um2 <= 0
  )

write_csv(problem_baselines, file.path(plot_dir, "problematic_baseline_series.csv"))

if (nrow(problem_baselines) > 0) {
  warning("Some series have zero/NA baseline for count or area. Fold change is NA for those series.")
  print(problem_baselines)
}

# ------------------------------------------------------------
# Summary: mean ± SEM
# ------------------------------------------------------------

summary_sem <- function(data, group_var, value_var) {
  data %>%
    group_by({{ group_var }}, timepoint, timepoint_f) %>%
    summarise(
      n = sum(!is.na({{ value_var }})),
      mean = mean({{ value_var }}, na.rm = TRUE),
      sd = sd({{ value_var }}, na.rm = TRUE),
      sem = sd / sqrt(n),
      .groups = "drop"
    ) %>%
    mutate(
      sd = replace_na(sd, 0),
      sem = replace_na(sem, 0)
    )
}

sum_count_abs_4 <- summary_sem(df, group4, count)
sum_count_fc_4  <- summary_sem(df, group4, count_fold_change)
sum_count_abs_2 <- summary_sem(df, material, count)
sum_count_fc_2  <- summary_sem(df, material, count_fold_change)

sum_area_abs_4 <- summary_sem(df, group4, white_area_um2)
sum_area_fc_4  <- summary_sem(df, group4, area_fold_change)
sum_area_abs_2 <- summary_sem(df, material, white_area_um2)
sum_area_fc_2  <- summary_sem(df, material, area_fold_change)

# ------------------------------------------------------------
# Robust Wilcoxon significance per timepoint
# ------------------------------------------------------------

p_to_stars <- function(p) {
  case_when(
    is.na(p)    ~ "n/a",
    p <= 0.0001 ~ "****",
    p <= 0.001  ~ "***",
    p <= 0.01   ~ "**",
    p <= 0.05   ~ "*",
    TRUE        ~ "ns"
  )
}

safe_wilcox <- function(data, value_col) {
  value_col <- enquo(value_col)

  data %>%
    group_by(timepoint, timepoint_f) %>%
    summarise(
      n_silica = sum(material == "Silica" & !is.na(!!value_col)),
      n_pet = sum(material == "PET" & !is.na(!!value_col)),
      p = {
        silica_values <- (!!value_col)[material == "Silica"]
        pet_values <- (!!value_col)[material == "PET"]

        silica_values <- silica_values[!is.na(silica_values)]
        pet_values <- pet_values[!is.na(pet_values)]

        if (length(silica_values) >= 2 && length(pet_values) >= 2) {
          tryCatch(
            wilcox.test(silica_values, pet_values, exact = FALSE)$p.value,
            error = function(e) NA_real_
          )
        } else {
          NA_real_
        }
      },
      .groups = "drop"
    ) %>%
    mutate(
      p_adj = p.adjust(p, method = "BH"),
      signif = p_to_stars(p_adj)
    )
}

add_sig_positions <- function(stats_df, summary_df) {
  stats_df %>%
    left_join(
      summary_df %>%
        group_by(timepoint, timepoint_f) %>%
        summarise(y.position = max(mean + sem, na.rm = TRUE) * 1.12, .groups = "drop"),
      by = c("timepoint", "timepoint_f")
    ) %>%
    mutate(
      y.position = if_else(is.finite(y.position) & y.position > 0, y.position, 1),
      xmin = as.numeric(timepoint_f) - 0.22,
      xmax = as.numeric(timepoint_f) + 0.22
    )
}

stats_count_abs <- safe_wilcox(df, count) %>% add_sig_positions(sum_count_abs_2)
stats_count_fc <- df %>% filter(!is.na(count_fold_change)) %>% safe_wilcox(count_fold_change) %>% add_sig_positions(sum_count_fc_2)

stats_area_abs <- safe_wilcox(df, white_area_um2) %>% add_sig_positions(sum_area_abs_2)
stats_area_fc <- df %>% filter(!is.na(area_fold_change)) %>% safe_wilcox(area_fold_change) %>% add_sig_positions(sum_area_fc_2)

# ------------------------------------------------------------
# Plot helpers
# ------------------------------------------------------------

theme_dark2_custom <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right",
      plot.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey85", linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
}

plot_bar_time <- function(summary_data, group_col, y_label, title) {
  ggplot(
    summary_data,
    aes(
      x = timepoint_f,
      y = mean,
      fill = {{ group_col }}
    )
  ) +
    geom_col(
      position = position_dodge(width = 0.85),
      width = 0.75,
      color = "black",
      linewidth = 0.15
    ) +
    geom_errorbar(
      aes(ymin = mean - sem, ymax = mean + sem),
      position = position_dodge(width = 0.85),
      width = 0.25,
      linewidth = 0.4
    ) +
    scale_fill_brewer(palette = "Dark2") +
    theme_dark2_custom() +
    labs(
      title = title,
      x = "Timepoint",
      y = y_label,
      fill = NULL
    )
}

add_sig_bars <- function(plot_obj, stats_df) {
  plot_obj +
    geom_segment(
      data = stats_df,
      aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_segment(
      data = stats_df,
      aes(x = xmin, xend = xmin, y = y.position, yend = y.position * 0.98),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_segment(
      data = stats_df,
      aes(x = xmax, xend = xmax, y = y.position, yend = y.position * 0.98),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_text(
      data = stats_df,
      aes(x = as.numeric(timepoint_f), y = y.position * 1.03, label = signif),
      inherit.aes = FALSE,
      size = 3
    )
}

# ------------------------------------------------------------
# Build plots
# ------------------------------------------------------------

p_count_abs_4 <- plot_bar_time(
  sum_count_abs_4,
  group4,
  y_label = "Mittlere Partikelzahl ± SEM",
  title = "Absolute Partikelzahl über die Zeit"
)

p_count_fc_4 <- plot_bar_time(
  sum_count_fc_4,
  group4,
  y_label = "Fold change zu Timepoint 1 ± SEM",
  title = "Fold change der Partikelzahl über die Zeit"
)

p_count_abs_2 <- plot_bar_time(
  sum_count_abs_2,
  material,
  y_label = "Mittlere Partikelzahl ± SEM",
  title = "Absolute Partikelzahl: Silica vs PET"
) %>%
  add_sig_bars(stats_count_abs)

p_count_fc_2 <- plot_bar_time(
  sum_count_fc_2,
  material,
  y_label = "Fold change zu Timepoint 1 ± SEM",
  title = "Fold change Partikelzahl: Silica vs PET"
) %>%
  add_sig_bars(stats_count_fc)

p_area_abs_4 <- plot_bar_time(
  sum_area_abs_4,
  group4,
  y_label = "Mittlere weiße Fläche [µm²] ± SEM",
  title = "Weiße Maskenfläche über die Zeit"
)

p_area_fc_4 <- plot_bar_time(
  sum_area_fc_4,
  group4,
  y_label = "Fold change zu Timepoint 1 ± SEM",
  title = "Fold change der weißen Maskenfläche über die Zeit"
)

p_area_abs_2 <- plot_bar_time(
  sum_area_abs_2,
  material,
  y_label = "Mittlere weiße Fläche [µm²] ± SEM",
  title = "Weiße Maskenfläche: Silica vs PET"
) %>%
  add_sig_bars(stats_area_abs)

p_area_fc_2 <- plot_bar_time(
  sum_area_fc_2,
  material,
  y_label = "Fold change zu Timepoint 1 ± SEM",
  title = "Fold change weiße Maskenfläche: Silica vs PET"
) %>%
  add_sig_bars(stats_area_fc)

# ------------------------------------------------------------
# Save plots
# ------------------------------------------------------------

save_plot_pair <- function(filename_base, plot_obj, width = 12, height = 6) {
  ggsave(file.path(plot_dir, paste0(filename_base, ".png")), plot_obj, width = width, height = height, dpi = 300)
  ggsave(file.path(plot_dir, paste0(filename_base, ".pdf")), plot_obj, width = width, height = height)
}

save_plot_pair("01_count_absolute_4_groups", p_count_abs_4)
save_plot_pair("02_count_foldchange_4_groups", p_count_fc_4)
save_plot_pair("03_count_absolute_silica_vs_pet_significance", p_count_abs_2)
save_plot_pair("04_count_foldchange_silica_vs_pet_significance", p_count_fc_2)

save_plot_pair("05_area_absolute_4_groups", p_area_abs_4)
save_plot_pair("06_area_foldchange_4_groups", p_area_fc_4)
save_plot_pair("07_area_absolute_silica_vs_pet_significance", p_area_abs_2)
save_plot_pair("08_area_foldchange_silica_vs_pet_significance", p_area_fc_2)

# ------------------------------------------------------------
# Save tables
# ------------------------------------------------------------

write_csv(df, file.path(plot_dir, "filtered_data_without_high_qc_series.csv"))

write_csv(stats_count_abs, file.path(plot_dir, "stats_count_absolute_silica_vs_pet.csv"))
write_csv(stats_count_fc, file.path(plot_dir, "stats_count_foldchange_silica_vs_pet.csv"))
write_csv(stats_area_abs, file.path(plot_dir, "stats_area_absolute_silica_vs_pet.csv"))
write_csv(stats_area_fc, file.path(plot_dir, "stats_area_foldchange_silica_vs_pet.csv"))

write_csv(sum_count_abs_4, file.path(plot_dir, "summary_count_absolute_4_groups.csv"))
write_csv(sum_count_fc_4, file.path(plot_dir, "summary_count_foldchange_4_groups.csv"))
write_csv(sum_count_abs_2, file.path(plot_dir, "summary_count_absolute_silica_vs_pet.csv"))
write_csv(sum_count_fc_2, file.path(plot_dir, "summary_count_foldchange_silica_vs_pet.csv"))

write_csv(sum_area_abs_4, file.path(plot_dir, "summary_area_absolute_4_groups.csv"))
write_csv(sum_area_fc_4, file.path(plot_dir, "summary_area_foldchange_4_groups.csv"))
write_csv(sum_area_abs_2, file.path(plot_dir, "summary_area_absolute_silica_vs_pet.csv"))
write_csv(sum_area_fc_2, file.path(plot_dir, "summary_area_foldchange_silica_vs_pet.csv"))

diagnostic <- df %>%
  group_by(series, group4, material) %>%
  summarise(
    t1_count = count[timepoint == min(timepoint)][1],
    last_timepoint = max(timepoint),
    last_count = count[timepoint == max(timepoint)][1],
    count_fc_last = last_count / t1_count,
    t1_area_um2 = white_area_um2[timepoint == min(timepoint)][1],
    last_area_um2 = white_area_um2[timepoint == max(timepoint)][1],
    area_fc_last = last_area_um2 / t1_area_um2,
    had_high_qc = any(str_detect(qc_reason, regex("high", ignore_case = TRUE))),
    .groups = "drop"
  ) %>%
  arrange(group4, series)

write_csv(diagnostic, file.path(plot_dir, "diagnostic_series_last_foldchanges.csv"))

message("Finished. Plots and tables saved in: ", plot_dir)
