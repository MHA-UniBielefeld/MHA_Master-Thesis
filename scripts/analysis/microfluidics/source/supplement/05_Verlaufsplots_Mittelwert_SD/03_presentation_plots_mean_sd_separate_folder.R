#!/usr/bin/env Rscript

# ============================================================
# 03_presentation_plots.R
#
# Präsentationsfertige Abbildungen aus results_trackmate.csv
#
# Enthalten:
#   01 Lebende Zellen – Heatmap
#   02 Tote Zellen – Heatmap
#   03 Änderung der Lebendzellzahl – Heatmap
#   04 Verlauf der Lebendzellzahl – Median + IQR
#   05 Zellveränderung gegenüber Start – Median + IQR
#   06 Lebende Zellzahlen – Start / Maximum / Ende
#   07 Partikelzahl – Silica Heatmap
#   08 Partikelzahl – PET Heatmap
#   09 Partikelzahl relativ zum Kammermaximum – Median + IQR
#
# WICHTIG:
# - Die zwei PET-Kammern mit den höchsten Lebendzellzahlen am Ende
#   werden standardmäßig automatisch ausgeschlossen.
# - Sie werden in excluded_chambers.csv dokumentiert.
# - Falls die Series-IDs bekannt sind, können sie unten unter
#   EXCLUDE_SERIES_MANUAL explizit eingetragen werden.
# - Gruppenlinien = Mittelwert, Schatten = Mittelwert ± SD.
# - PET und Silica wurden mit unterschiedlichen TrackMate-
#   Thresholds detektiert. Absolute Partikelzahlen daher nur
#   innerhalb eines Materials interpretieren.
# ============================================================


# ============================================================
# 0) Pakete
# ============================================================

required <- c(
  "tidyverse",
  "viridis"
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
  library(tidyverse)
  library(viridis)
})


# ============================================================
# 1) Einstellungen
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

INPUT_FILE <- if (length(args) >= 1) {
  args[1]
} else {
  "results_trackmate.csv"
}

OUTPUT_DIR <- if (length(args) >= 2) {
  args[2]
} else {
  "presentation_plots_mean_sd"
}


# ------------------------------------------------------------
# Ausschluss der zwei Kammern mit Zellhaufen am Ende
#
# Standard:
#   automatisch die 2 PET-Series mit der höchsten Lebendzellzahl
#   am letzten vorhandenen Zeitpunkt.
#   Silica-Kammern werden dadurch NICHT ausgeschlossen.
#
# Wenn die beiden Series-IDs bekannt sind:
#   EXCLUDE_SERIES_MANUAL <- c(123, 137)
# und AUTO_EXCLUDE_TOP_N_END_LIVE <- 0 setzen.
# ------------------------------------------------------------

EXCLUDE_SERIES_MANUAL <- integer(0)

AUTO_EXCLUDE_TOP_N_END_LIVE <- 2L


# ------------------------------------------------------------
# Experimentelle Zeitachse
# ------------------------------------------------------------

TIME_STEP_H <- 3


# ------------------------------------------------------------
# Layout / Ausgabe
# ------------------------------------------------------------

BASE_SIZE <- 15

PLOT_WIDTH <- 10.5
PLOT_HEIGHT <- 6.3

HEATMAP_WIDTH <- 10.5
HEATMAP_HEIGHT <- 7.0

DPI <- 600


dir.create(
  OUTPUT_DIR,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2) Hilfsfunktionen
# ============================================================

first_non_na <- function(x) {

  idx <- which(
    is.finite(x)
  )

  if (length(idx) == 0) {
    return(NA_real_)
  }

  x[idx[1]]
}


last_non_na <- function(x) {

  idx <- which(
    is.finite(x)
  )

  if (length(idx) == 0) {
    return(NA_real_)
  }

  x[idx[length(idx)]]
}


max_non_na <- function(x) {

  if (!any(is.finite(x))) {
    return(NA_real_)
  }

  max(
    x,
    na.rm = TRUE
  )
}


safe_quantile <- function(
  x,
  p
) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = p,
      names = FALSE
    )
  )
}


safe_divide_group <- function(
  x,
  denominator
) {

  d <- as.numeric(
    denominator
  )[1]

  if (
    length(d) == 0 ||
    !is.finite(d) ||
    d <= 0
  ) {

    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  x / d
}


roll_median3 <- function(x) {

  n <- length(x)

  if (n == 0) {
    return(
      numeric(0)
    )
  }

  vapply(
    seq_len(n),
    function(i) {

      lo <- max(
        1,
        i - 1
      )

      hi <- min(
        n,
        i + 1
      )

      z <- x[
        lo:hi
      ]

      z <- z[
        is.finite(z)
      ]

      if (length(z) == 0) {
        return(
          NA_real_
        )
      }

      median(z)

    },
    numeric(1)
  )
}


robust_symmetric_limit <- function(
  x,
  p = 0.98
) {

  x <- abs(
    x[
      is.finite(x)
    ]
  )

  if (length(x) == 0) {
    return(1)
  }

  lim <- as.numeric(
    quantile(
      x,
      probs = p,
      names = FALSE
    )
  )

  if (
    !is.finite(lim) ||
    lim <= 0
  ) {

    lim <- max(
      x,
      na.rm = TRUE
    )
  }

  if (
    !is.finite(lim) ||
    lim <= 0
  ) {
    lim <- 1
  }

  lim
}


save_plot <- function(
  plot,
  filename,
  width = PLOT_WIDTH,
  height = PLOT_HEIGHT
) {

  ggsave(
    filename =
      file.path(
        OUTPUT_DIR,
        paste0(
          filename,
          ".png"
        )
      ),
    plot = plot,
    width = width,
    height = height,
    dpi = DPI,
    bg = "white"
  )

  ggsave(
    filename =
      file.path(
        OUTPUT_DIR,
        paste0(
          filename,
          ".pdf"
        )
      ),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}


theme_presentation <- function() {

  theme_classic(
    base_size = BASE_SIZE
  ) +

    theme(

      plot.title =
        element_text(
          face = "bold",
          size = BASE_SIZE + 3,
          margin =
            margin(
              b = 9
            )
        ),

      axis.title =
        element_text(
          size = BASE_SIZE + 1
        ),

      axis.text =
        element_text(
          size = BASE_SIZE - 1,
          colour = "black"
        ),

      strip.text =
        element_text(
          face = "bold",
          size = BASE_SIZE
        ),

      strip.background =
        element_rect(
          fill = "grey94",
          colour = "grey45",
          linewidth = 0.5
        ),

      legend.title =
        element_text(
          size = BASE_SIZE - 1
        ),

      legend.text =
        element_text(
          size = BASE_SIZE - 2
        ),

      legend.key.height =
        grid::unit(
          0.75,
          "cm"
        ),

      panel.spacing =
        grid::unit(
          0.35,
          "cm"
        )
    )
}


theme_heatmap_presentation <- function() {

  theme_minimal(
    base_size = BASE_SIZE
  ) +

    theme(

      panel.grid =
        element_blank(),

      plot.title =
        element_text(
          face = "bold",
          size = BASE_SIZE + 3,
          margin =
            margin(
              b = 9
            )
        ),

      axis.title =
        element_text(
          size = BASE_SIZE + 1
        ),

      axis.text.x =
        element_text(
          size = BASE_SIZE - 1,
          colour = "black"
        ),

      axis.text.y =
        element_blank(),

      axis.ticks.y =
        element_blank(),

      strip.text =
        element_text(
          face = "bold",
          size = BASE_SIZE
        ),

      strip.background =
        element_rect(
          fill = "grey94",
          colour = "grey45",
          linewidth = 0.5
        ),

      panel.spacing.y =
        grid::unit(
          0.08,
          "lines"
        ),

      legend.title =
        element_text(
          size = BASE_SIZE - 1
        ),

      legend.text =
        element_text(
          size = BASE_SIZE - 2
        )
    )
}


# ============================================================
# 3) Daten einlesen
# ============================================================

if (!file.exists(INPUT_FILE)) {
  stop(
    "Input-Datei nicht gefunden: ",
    INPUT_FILE
  )
}


df_raw <- read_csv(
  INPUT_FILE,
  show_col_types = FALSE
)


required_cols <- c(
  "series",
  "timepoint",
  "partikeltyp",
  "partikelzahl",
  "lebende_zellen",
  "tote_zellen"
)


missing_cols <- setdiff(
  required_cols,
  names(df_raw)
)


if (length(missing_cols) > 0) {

  stop(
    "Folgende Spalten fehlen: ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}


df_raw <- df_raw %>%
  mutate(

    series =
      as.integer(series),

    timepoint =
      as.integer(timepoint),

    partikelzahl =
      as.numeric(partikelzahl),

    lebende_zellen =
      as.numeric(
        lebende_zellen
      ),

    tote_zellen =
      as.numeric(
        tote_zellen
      ),

    partikeltyp =
      factor(
        partikeltyp,
        levels = c(
          "Silica",
          "PET"
        )
      )
  ) %>%
  arrange(
    series,
    timepoint
  )


# ============================================================
# 4) Zwei auffällige Kammern bestimmen und ausschließen
# ============================================================

end_live_by_series <- df_raw %>%
  group_by(
    series,
    partikeltyp
  ) %>%
  arrange(
    timepoint,
    .by_group = TRUE
  ) %>%
  summarise(

    end_live =
      last_non_na(
        lebende_zellen
      ),

    max_live =
      max_non_na(
        lebende_zellen
      ),

    .groups =
      "drop"
  ) %>%
  arrange(
    desc(
      end_live
    )
  )


auto_excluded <- integer(0)


if (
  AUTO_EXCLUDE_TOP_N_END_LIVE >
    0
) {

  auto_excluded <-
    end_live_by_series %>%
    filter(
      partikeltyp == "PET",
      is.finite(
        end_live
      )
    ) %>%
    slice_head(
      n =
        AUTO_EXCLUDE_TOP_N_END_LIVE
    ) %>%
    pull(series)
}


exclude_series <- sort(
  unique(
    c(
      EXCLUDE_SERIES_MANUAL,
      auto_excluded
    )
  )
)


excluded_chambers <-
  end_live_by_series %>%
  filter(
    series %in%
      exclude_series
  )


message("")
message(
  "Ausgeschlossene Kammern:"
)

print(
  excluded_chambers,
  n = Inf
)


write_csv(
  excluded_chambers,
  file.path(
    OUTPUT_DIR,
    "excluded_chambers.csv"
  )
)


df <- df_raw %>%
  filter(
    !series %in%
      exclude_series
  )


# ============================================================
# 5) Gemeinsame experimentelle Zeitachse
# ============================================================

first_tp <- min(
  df$timepoint,
  na.rm = TRUE
)


df <- df %>%
  mutate(
    time_h =
      (
        timepoint -
          first_tp
      ) *
      TIME_STEP_H
  )


# ============================================================
# 6) Zell- und Partikelvariablen
# ============================================================

df <- df %>%
  group_by(series) %>%
  arrange(
    timepoint,
    .by_group = TRUE
  ) %>%
  mutate(

    delta_lebend =
      lebende_zellen -
      lag(
        lebende_zellen
      ),

    delta_start_lebend =
      lebende_zellen -
      first_non_na(
        lebende_zellen
      ),

    partikel_smooth =
      roll_median3(
        partikelzahl
      ),

    partikel_peak_smooth =
      max_non_na(
        partikel_smooth
      ),

    partikel_pct_peak =
      100 *
      safe_divide_group(
        partikel_smooth,
        partikel_peak_smooth
      )

  ) %>%
  ungroup()


# ============================================================
# 7) Kammerreihenfolge für Heatmaps
#
# Wie im explorativen Skript:
# Clustering anhand des Verlaufs der lebenden Zellen relativ
# zum Start; Silica und PET separat.
# ============================================================

get_cluster_order <- function(
  data_group
) {

  first_tp_group <- min(
    data_group$timepoint,
    na.rm = TRUE
  )


  mat_df <- data_group %>%
    filter(
      timepoint !=
        first_tp_group
    ) %>%
    select(
      series,
      timepoint,
      delta_start_lebend
    ) %>%
    pivot_wider(
      names_from =
        timepoint,
      values_from =
        delta_start_lebend,
      names_sort =
        TRUE
    ) %>%
    arrange(series)


  series_ids <-
    mat_df$series


  mat <- mat_df %>%
    select(-series) %>%
    as.matrix()


  time_values <-
    as.numeric(
      colnames(mat)
    )


  for (
    i in seq_len(
      nrow(mat)
    )
  ) {

    y <- mat[
      i,
    ]

    missing <-
      !is.finite(y)

    if (any(missing)) {

      available <-
        is.finite(y)

      if (
        sum(available) >= 2
      ) {

        mat[
          i,
          missing
        ] <-
          approx(
            x =
              time_values[
                available
              ],
            y =
              y[
                available
              ],
            xout =
              time_values[
                missing
              ],
            method =
              "linear",
            rule =
              2
          )$y

      } else {

        stop(
          "Series ",
          series_ids[i],
          " besitzt zu wenige Zellwerte fürs Clustering."
        )
      }
    }
  }


  mat_scaled <- t(
    scale(
      t(mat)
    )
  )


  mat_scaled[
    !is.finite(
      mat_scaled
    )
  ] <- 0


  hc <- hclust(
    dist(
      mat_scaled,
      method =
        "euclidean"
    ),
    method =
      "ward.D2"
  )


  tibble(
    series =
      series_ids[
        hc$order
      ],
    cluster_rank =
      seq_along(
        hc$order
      )
  )
}


cluster_order <- bind_rows(

  df %>%
    filter(
      partikeltyp ==
        "Silica"
    ) %>%
    get_cluster_order(),

  df %>%
    filter(
      partikeltyp ==
        "PET"
    ) %>%
    get_cluster_order()
)


df <- df %>%
  left_join(
    cluster_order,
    by = "series"
  )


# ============================================================
# 8) Zusammenfassungen
# ============================================================

summary_live <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(

    mean =
      mean(
        lebende_zellen,
        na.rm = TRUE
      ),

    sd =
      sd(
        lebende_zellen,
        na.rm = TRUE
      ),

    lower =
      pmax(
        mean - sd,
        0
      ),

    upper =
      mean + sd,

    .groups =
      "drop"
  )


summary_cell_change <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(

    mean =
      mean(
        delta_start_lebend,
        na.rm = TRUE
      ),

    sd =
      sd(
        delta_start_lebend,
        na.rm = TRUE
      ),

    lower =
      mean - sd,

    upper =
      mean + sd,

    .groups =
      "drop"
  )


summary_particle_peak <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(

    mean =
      mean(
        partikel_pct_peak,
        na.rm = TRUE
      ),

    sd =
      sd(
        partikel_pct_peak,
        na.rm = TRUE
      ),

    lower =
      pmax(
        mean - sd,
        0
      ),

    upper =
      mean + sd,

    .groups =
      "drop"
  )


cell_metrics <- df %>%
  group_by(
    series,
    partikeltyp
  ) %>%
  summarise(

    start_lebend =
      first_non_na(
        lebende_zellen
      ),

    max_lebend =
      max_non_na(
        lebende_zellen
      ),

    ende_lebend =
      last_non_na(
        lebende_zellen
      ),

    .groups =
      "drop"
  )


cell_sme_long <- cell_metrics %>%
  pivot_longer(

    cols = c(
      start_lebend,
      max_lebend,
      ende_lebend
    ),

    names_to =
      "phase",

    values_to =
      "zellzahl"
  ) %>%
  mutate(

    phase =
      factor(
        phase,
        levels = c(
          "start_lebend",
          "max_lebend",
          "ende_lebend"
        ),
        labels = c(
          "Start",
          "Maximum",
          "Ende"
        )
      )
  )


cell_sme_summary <- cell_sme_long %>%
  group_by(
    partikeltyp,
    phase
  ) %>%
  summarise(

    mean =
      mean(
        zellzahl,
        na.rm = TRUE
      ),

    sd =
      sd(
        zellzahl,
        na.rm = TRUE
      ),

    lower =
      pmax(
        mean - sd,
        0
      ),

    upper =
      mean + sd,

    .groups =
      "drop"
  )


# ============================================================
# 9) Heatmap: lebende Zellen
# ============================================================

p_live_heat <- ggplot(
  df,
  aes(
    x = time_h,
    y = cluster_rank,
    fill = lebende_zellen
  )
) +

  geom_tile(
    width =
      TIME_STEP_H,
    height =
      1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales =
      "free_y",
    space =
      "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(
      0,
      0
    )
  ) +

  scale_x_continuous(
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value =
      "grey90"
  ) +

  labs(
    title =
      "Lebende Zellen",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Zellzahl"
  ) +

  theme_heatmap_presentation()


print(
  p_live_heat
)

save_plot(
  p_live_heat,
  "01_lebende_zellen_heatmap",
  HEATMAP_WIDTH,
  HEATMAP_HEIGHT
)


# ============================================================
# 10) Heatmap: tote Zellen
# ============================================================

p_dead_heat <- ggplot(
  df,
  aes(
    x = time_h,
    y = cluster_rank,
    fill = tote_zellen
  )
) +

  geom_tile(
    width =
      TIME_STEP_H,
    height =
      1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales =
      "free_y",
    space =
      "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(
      0,
      0
    )
  ) +

  scale_x_continuous(
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_viridis_c(
    option = "B",
    na.value =
      "grey90"
  ) +

  labs(
    title =
      "Tote Zellen",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Zellzahl"
  ) +

  theme_heatmap_presentation()


print(
  p_dead_heat
)

save_plot(
  p_dead_heat,
  "02_tote_zellen_heatmap",
  HEATMAP_WIDTH,
  HEATMAP_HEIGHT
)


# ============================================================
# 11) Heatmap: Änderung der Lebendzellzahl
# ============================================================

delta_limit <-
  robust_symmetric_limit(
    df$delta_lebend
  )


p_delta_live <- ggplot(
  df %>%
    filter(
      timepoint !=
        first_tp
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill = delta_lebend
  )
) +

  geom_tile(
    width =
      TIME_STEP_H,
    height =
      1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales =
      "free_y",
    space =
      "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(
      0,
      0
    )
  ) +

  scale_x_continuous(
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_gradient2(
    low =
      "#2166AC",
    mid =
      "grey85",
    high =
      "#B2182B",
    midpoint =
      0,
    limits =
      c(
        -delta_limit,
        delta_limit
      ),
    oob =
      scales::squish,
    na.value =
      "grey95"
  ) +

  labs(
    title =
      "Änderung der Lebendzellzahl",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      expression(
        Delta~"Zellen"
      )
  ) +

  theme_heatmap_presentation()


print(
  p_delta_live
)

save_plot(
  p_delta_live,
  "03_aenderung_lebendzellzahl_heatmap",
  HEATMAP_WIDTH,
  HEATMAP_HEIGHT
)


# ============================================================
# 12) Verlauf der Lebendzellzahl
# ============================================================

p_live_trajectory <- ggplot() +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = lebende_zellen,
      group = series
    ),
    colour = "grey72",
    alpha = 0.35,
    linewidth = 0.38
  ) +

  geom_ribbon(
    data =
      summary_live,
    aes(
      x = time_h,
      ymin = lower,
      ymax = upper,
      fill = partikeltyp,
      group = partikeltyp
    ),
    alpha = 0.22,
    colour = NA
  ) +

  geom_line(
    data =
      summary_live,
    aes(
      x = time_h,
      y = mean,
      colour = partikeltyp,
      group = partikeltyp
    ),
    linewidth = 1.35
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette =
      "Dark2"
  ) +

  scale_fill_brewer(
    palette =
      "Dark2"
  ) +

  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.05
      )
    )
  ) +

  labs(
    title =
      "Verlauf der Lebendzellzahl",

    x =
      "Zeit [h]",

    y =
      "Lebende Zellen"
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "none"
  )


print(
  p_live_trajectory
)

save_plot(
  p_live_trajectory,
  "04_verlauf_lebendzellzahl"
)


# ============================================================
# 13) Zellveränderung gegenüber Start
#
# Präsentationsversion:
# beide Materialien in EINER Abbildung,
# Mittelwert ± SD, klare Null-Linie.
# ============================================================

p_cell_change <- ggplot(
  summary_cell_change,
  aes(
    x = time_h,
    y = mean,
    colour = partikeltyp,
    fill = partikeltyp,
    group = partikeltyp
  )
) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.55,
    linetype = "dashed",
    colour = "grey45"
  ) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.18,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.45
  ) +

  scale_colour_brewer(
    palette =
      "Dark2"
  ) +

  scale_fill_brewer(
    palette =
      "Dark2"
  ) +

  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  labs(
    title =
      "Veränderung der Lebendzellzahl",

    x =
      "Zeit [h]",

    y =
      expression(
        Delta~"Lebendzellzahl gegenüber Start"
      ),

    colour = NULL,
    fill = NULL
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "top"
  )


print(
  p_cell_change
)

save_plot(
  p_cell_change,
  "05_zellveraenderung_gegenueber_start"
)


# ============================================================
# 14) Lebende Zellzahlen: Start / Maximum / Ende
# ============================================================

p_cell_sme <- ggplot(
  cell_sme_long,
  aes(
    x = phase,
    y = zellzahl,
    colour = partikeltyp
  )
) +

  geom_point(
    position =
      position_jitterdodge(
        jitter.width = 0.10,
        dodge.width = 0.75
      ),
    alpha = 0.28,
    size = 1.6
  ) +

  geom_errorbar(
    data =
      cell_sme_summary,
    aes(
      y = mean,
      ymin = lower,
      ymax = upper,
      group = partikeltyp
    ),
    position =
      position_dodge(
        width = 0.75
      ),
    width = 0.16,
    linewidth = 0.95
  ) +

  geom_point(
    data =
      cell_sme_summary,
    aes(
      y = mean,
      group = partikeltyp
    ),
    position =
      position_dodge(
        width = 0.75
      ),
    size = 3.0
  ) +

  scale_colour_brewer(
    palette =
      "Dark2"
  ) +

  scale_y_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.05
      )
    )
  ) +

  labs(
    title =
      "Lebende Zellzahlen: Start, Maximum und Ende",

    x = NULL,

    y =
      "Lebende Zellen",

    colour = NULL
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "top"
  )


print(
  p_cell_sme
)

save_plot(
  p_cell_sme,
  "06_lebendzellzahl_start_maximum_ende"
)


# ============================================================
# 15) Partikelzahl – Silica
#
# Absolute Counts nur innerhalb Silica interpretieren.
# ============================================================

p_particle_silica <- ggplot(
  df %>%
    filter(
      partikeltyp ==
        "Silica"
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill = partikelzahl
  )
) +

  geom_tile(
    width =
      TIME_STEP_H,
    height =
      1
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(
      0,
      0
    )
  ) +

  scale_x_continuous(
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value =
      "grey90"
  ) +

  labs(
    title =
      "Partikelzahl – Silica",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Partikelzahl"
  ) +

  theme_heatmap_presentation()


print(
  p_particle_silica
)

save_plot(
  p_particle_silica,
  "07_partikelzahl_silica_heatmap",
  HEATMAP_WIDTH,
  HEATMAP_HEIGHT * 0.62
)


# ============================================================
# 16) Partikelzahl – PET
#
# Absolute Counts nur innerhalb PET interpretieren.
# ============================================================

p_particle_pet <- ggplot(
  df %>%
    filter(
      partikeltyp ==
        "PET"
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill = partikelzahl
  )
) +

  geom_tile(
    width =
      TIME_STEP_H,
    height =
      1
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(
      0,
      0
    )
  ) +

  scale_x_continuous(
    expand = c(
      0,
      0
    )
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value =
      "grey90"
  ) +

  labs(
    title =
      "Partikelzahl – PET",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Partikelzahl"
  ) +

  theme_heatmap_presentation()


print(
  p_particle_pet
)

save_plot(
  p_particle_pet,
  "08_partikelzahl_pet_heatmap",
  HEATMAP_WIDTH,
  HEATMAP_HEIGHT * 0.72
)


# ============================================================
# 17) Partikelzahl relativ zum eigenen Maximum
#
# "Peak-normalisiert" bedeutet:
#
#   Für jede Kammer:
#       geglättete Partikelzahl(t)
#       ------------------------- × 100
#       Maximum dieser Kammer
#
# Das Maximum jeder Kammer entspricht also 100 %.
#
# Dadurch werden nicht die absoluten PET- und Silica-Counts
# verglichen, sondern die zeitliche Form der Verläufe.
# ============================================================

p_particle_peak <- ggplot(
  summary_particle_peak,
  aes(
    x = time_h,
    y = mean,
    colour = partikeltyp,
    fill = partikeltyp,
    group = partikeltyp
  )
) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.18,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.45
  ) +

  scale_colour_brewer(
    palette =
      "Dark2"
  ) +

  scale_fill_brewer(
    palette =
      "Dark2"
  ) +

  # Präsentationswunsch:
  # Achsen beginnen exakt bei 0.
  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      NA
    ),
    expand = expansion(
      mult = c(
        0,
        0.03
      )
    )
  ) +

  labs(
    title =
      "Partikelzahl relativ zum Kammermaximum",

    x =
      "Zeit [h]",

    y =
      "Partikelzahl [% des Maximums]",

    colour = NULL,
    fill = NULL
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "top"
  )


print(
  p_particle_peak
)

save_plot(
  p_particle_peak,
  "09_partikelzahl_relativ_zum_kammermaximum"
)


# ============================================================
# 18) Daten hinter den Präsentationsplots speichern
# ============================================================

write_csv(
  df,
  file.path(
    OUTPUT_DIR,
    "presentation_data_filtered.csv"
  )
)


write_csv(
  summary_live,
  file.path(
    OUTPUT_DIR,
    "summary_live_mean_sd.csv"
  )
)


write_csv(
  summary_cell_change,
  file.path(
    OUTPUT_DIR,
    "summary_cell_change_mean_sd.csv"
  )
)


write_csv(
  summary_particle_peak,
  file.path(
    OUTPUT_DIR,
    "summary_particle_peak_mean_sd.csv"
  )
)


# ============================================================
# 19) Abschluss
# ============================================================

message("")
message("Fertig.")
message(
  "Präsentationsplots gespeichert in: ",
  normalizePath(
    OUTPUT_DIR,
    mustWork = FALSE
  )
)

message("")
message(
  "Linienplots: Mittelwert; Schatten: Mittelwert ± SD."
)

message(
  "Partikelnormalisierung: jede Kammer wird auf ihr eigenes ",
  "robustes Partikelmaximum (= 100 %) bezogen."
)

message(
  "Die zwei automatisch ausgeschlossenen Kammern stehen in ",
  "excluded_chambers.csv."
)
