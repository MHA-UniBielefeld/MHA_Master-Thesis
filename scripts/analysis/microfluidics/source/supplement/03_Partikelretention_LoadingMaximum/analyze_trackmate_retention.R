#!/usr/bin/env Rscript

# ============================================================
# TrackMate-Count-Auswertung
#
# Input:
#   trackmate_spot_counts.csv
#
# WICHTIG:
# PET und Silica wurden mit unterschiedlichen Quality-Thresholds
# detektiert. Daher werden absolute PET-vs.-Silica-Counts NICHT
# direkt gegeneinander interpretiert.
#
# Stattdessen:
#   - Verlauf innerhalb jeder Kammer
#   - Normalisierung auf eigenes Maximum
#   - Zeitpunkt des Maximums
#   - Retention am Ende relativ zum Maximum
#
# Das "Loading Maximum" wird zusätzlich robust über einen
# 3-Punkt-Rollmedian bestimmt, damit ein einzelner Ausreißer
# nicht allein das Referenzmaximum festlegt.
# ============================================================


required <- c(
  "readr",
  "dplyr",
  "tidyr",
  "ggplot2"
)

for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(
      pkg,
      repos = "https://cloud.r-project.org"
    )
  }
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


# ============================================================
# Input
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1) {
  args[1]
} else {
  "trackmate_spot_counts.csv"
}


df <- read_csv(
  input_file,
  show_col_types = FALSE
) %>%
  mutate(
    series = as.integer(series),
    frame = as.integer(frame),
    time_h = as.numeric(time_h),
    count = as.numeric(count),
    particle_type = factor(
      particle_type,
      levels = c("Silica", "PET")
    )
  ) %>%
  arrange(
    particle_type,
    series,
    frame
  )


# ============================================================
# Rollmedian mit Fenster 3
#
# Am Rand werden die verfügbaren Punkte benutzt.
# ============================================================

roll_median3 <- function(x) {

  n <- length(x)

  vapply(
    seq_len(n),
    function(i) {

      lo <- max(1, i - 1)
      hi <- min(n, i + 1)

      median(
        x[lo:hi],
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}


# ============================================================
# Pro Kammer: normalisierte Verläufe
# ============================================================

df_norm <- df %>%
  group_by(
    particle_type,
    series
  ) %>%
  arrange(
    frame,
    .by_group = TRUE
  ) %>%
  mutate(

    count_smooth =
      roll_median3(count),

    max_smooth =
      max(
        count_smooth,
        na.rm = TRUE
      ),

    count_pct_of_peak =
      if_else(
        max_smooth > 0,
        100 * count_smooth / max_smooth,
        NA_real_
      ),

    count_pct_of_start =
      if_else(
        first(count_smooth) > 0,
        100 * count_smooth / first(count_smooth),
        NA_real_
      )

  ) %>%
  ungroup()


# ============================================================
# Ein Wert pro Kammer
# ============================================================

retention_summary <- df_norm %>%
  group_by(
    particle_type,
    series
  ) %>%
  summarise(

    start_count =
      first(count),

    end_count =
      last(count),

    raw_peak_count =
      max(
        count,
        na.rm = TRUE
      ),

    raw_peak_time_h =
      time_h[
        which.max(count)
      ],

    loading_peak_count =
      max(
        count_smooth,
        na.rm = TRUE
      ),

    loading_peak_time_h =
      time_h[
        which.max(count_smooth)
      ],

    end_count_smooth =
      last(count_smooth),

    retention_end_pct =
      if_else(
        loading_peak_count > 0,
        100 *
          end_count_smooth /
          loading_peak_count,
        NA_real_
      ),

    loss_after_peak_pct =
      100 - retention_end_pct,

    .groups = "drop"
  )


print(
  retention_summary,
  n = Inf
)


# ============================================================
# Summary speichern
# ============================================================

write_csv(
  retention_summary,
  "trackmate_retention_summary.csv"
)


# ============================================================
# Plot 1:
# Rohcounts
#
# NUR innerhalb eines Materialtyps sinnvoll interpretieren.
# ============================================================

p_raw <- ggplot(
  df,
  aes(
    x = time_h,
    y = count,
    group = series
  )
) +

  geom_line(
    alpha = 0.25,
    linewidth = 0.4
  ) +

  facet_wrap(
    ~ particle_type,
    scales = "free_y"
  ) +

  labs(
    title =
      "TrackMate-Spotzahl über die Zeit",

    subtitle =
      paste(
        "Absolute PET- und Silica-Counts nicht direkt vergleichen:",
        "unterschiedliche Detektionsschwellen"
      ),

    x =
      "Zeit [h]",

    y =
      "Detektierte Spots"
  ) +

  theme_classic(
    base_size = 13
  )


print(p_raw)


# ============================================================
# Plot 2:
# Jede Kammer auf eigenes Maximum normalisiert.
#
# Damit wird die Loading-Phase sichtbar:
# 100 % = höchstes robustes Spotniveau der jeweiligen Kammer.
# ============================================================

p_peak_norm <- ggplot(
  df_norm,
  aes(
    x = time_h,
    y = count_pct_of_peak,
    group = series
  )
) +

  geom_line(
    alpha = 0.28,
    linewidth = 0.45
  ) +

  facet_wrap(
    ~ particle_type
  ) +

  geom_hline(
    yintercept = 100,
    linetype = "dashed",
    colour = "grey60"
  ) +

  labs(
    title =
      "Partikelretention relativ zum eigenen Maximum",

    subtitle =
      "3-Punkt-Rollmedian; 100 % = robustes Maximum jeder Kammer",

    x =
      "Zeit [h]",

    y =
      "Spots relativ zum Maximum [%]"
  ) +

  theme_classic(
    base_size = 13
  )


print(p_peak_norm)


# ============================================================
# Plot 3:
# Median + IQR der peak-normalisierten Verläufe.
# ============================================================

summary_time <- df_norm %>%
  group_by(
    particle_type,
    frame,
    time_h
  ) %>%
  summarise(

    median =
      median(
        count_pct_of_peak,
        na.rm = TRUE
      ),

    q25 =
      quantile(
        count_pct_of_peak,
        0.25,
        na.rm = TRUE
      ),

    q75 =
      quantile(
        count_pct_of_peak,
        0.75,
        na.rm = TRUE
      ),

    .groups = "drop"
  )


p_peak_summary <- ggplot(
  summary_time,
  aes(
    x = time_h,
    y = median,
    colour = particle_type,
    fill = particle_type
  )
) +

  geom_ribbon(
    aes(
      ymin = q25,
      ymax = q75
    ),
    alpha = 0.20,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.2
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Peak-normalisierter Partikelverlauf",

    subtitle =
      "Median und Interquartilsbereich der Kammern",

    x =
      "Zeit [h]",

    y =
      "Spots relativ zum Kammermaximum [%]",

    colour = NULL,
    fill = NULL
  ) +

  theme_classic(
    base_size = 13
  ) +

  theme(
    legend.position = "top"
  )


print(p_peak_summary)


# ============================================================
# Plot 4:
# Retention am Versuchsende.
#
# Ein Punkt = eine Kammer.
# ============================================================

p_retention <- ggplot(
  retention_summary,
  aes(
    x = particle_type,
    y = retention_end_pct,
    fill = particle_type,
    colour = particle_type
  )
) +

  geom_boxplot(
    width = 0.55,
    alpha = 0.65,
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.12,
    alpha = 0.45,
    size = 1.7
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Partikelretention am Versuchsende",

    subtitle =
      "Endwert relativ zum robusten Maximum der jeweiligen Kammer",

    x = NULL,

    y =
      "Retention [%]"
  ) +

  theme_classic(
    base_size = 13
  ) +

  theme(
    legend.position = "none"
  )


print(p_retention)


# ============================================================
# Plot 5:
# Zeitpunkt des Loading-Maximums.
# ============================================================

p_peak_time <- ggplot(
  retention_summary,
  aes(
    x = particle_type,
    y = loading_peak_time_h,
    fill = particle_type,
    colour = particle_type
  )
) +

  geom_boxplot(
    width = 0.55,
    alpha = 0.65,
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.12,
    alpha = 0.45,
    size = 1.7
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Zeitpunkt des maximalen Partikelniveaus",

    subtitle =
      "Maximum des 3-Punkt-Rollmedians pro Kammer",

    x = NULL,

    y =
      "Zeit [h]"
  ) +

  theme_classic(
    base_size = 13
  ) +

  theme(
    legend.position = "none"
  )


print(p_peak_time)


message("")
message("Fertig.")
message("Summary gespeichert als: trackmate_retention_summary.csv")
message("")
message("Wichtig:")
message("Absolute PET- vs. Silica-Counts wegen unterschiedlicher")
message("LoG-Quality-Thresholds nicht direkt vergleichen.")
