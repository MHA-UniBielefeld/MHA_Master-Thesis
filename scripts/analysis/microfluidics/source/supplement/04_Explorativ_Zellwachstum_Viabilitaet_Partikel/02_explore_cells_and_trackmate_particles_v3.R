#!/usr/bin/env Rscript

# ============================================================
# 02_explore_cells_and_trackmate_particles.R
#
# Vollständige explorative Auswertung:
#
# ZELLEN
#   - Heatmaps: lebend, tot, Delta
#   - Median + IQR Zeitverläufe
#   - Viabilität
#   - Start / Maximum / Ende
#   - Maximum-Start / Ende-Start
#   - Zeitpunkt des Maximums
#   - AUC absolut und start-normalisiert
#
# TRACKMATE-PARTIKEL
#   - absolute Heatmaps getrennt für Silica/PET
#   - peak-normalisierte Heatmap
#   - Änderungen zwischen Frames
#   - Rohverläufe
#   - peak-normalisierte Gruppenverläufe
#   - Start / Maximum / Ende
#   - Zeitpunkt des Partikelmaximums
#   - End-Retention relativ zum Peak
#   - Zusammenhang Partikelretention ↔ Zellveränderung
#   - optional Vergleich alte Fiji-Zählung ↔ TrackMate
#
# WICHTIG
#   - PET und Silica wurden mit unterschiedlichen
#     TrackMate-Quality-Thresholds detektiert.
#   - Absolute Counts werden deshalb NICHT als direkt
#     zwischen PET und Silica vergleichbar interpretiert.
#   - Gruppenlinien = Median.
#   - Bänder = Interquartilsbereich.
#   - KEINE Mittelwerte in den Abbildungen.
#   - Standardmäßig wird NICHTS gespeichert.
#
# Input:
#   bevorzugt results_trackmate.csv
#   alternativ results.csv
#
# Optional:
#   Rscript 02_explore_cells_and_trackmate_particles.R <datei.csv>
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
# 1) Input
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1) {

  args[1]

} else if (file.exists("results_trackmate.csv")) {

  "results_trackmate.csv"

} else {

  "results.csv"
}


if (!file.exists(input_file)) {
  stop(
    "Input-Datei nicht gefunden: ",
    input_file
  )
}


df <- read_csv(
  input_file,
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
  names(df)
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


df <- df %>%
  mutate(
    series = as.integer(series),
    timepoint = as.integer(timepoint),

    partikelzahl =
      as.numeric(partikelzahl),

    lebende_zellen =
      as.numeric(lebende_zellen),

    tote_zellen =
      as.numeric(tote_zellen),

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
# 2) Hilfsfunktionen
# ============================================================

first_non_na <- function(x) {

  pos <- which(
    is.finite(x)
  )

  if (length(pos) == 0) {
    return(NA_real_)
  }

  x[pos[1]]
}


last_non_na <- function(x) {

  pos <- which(
    is.finite(x)
  )

  if (length(pos) == 0) {
    return(NA_real_)
  }

  x[pos[length(pos)]]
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


time_of_first_max <- function(time, x) {

  ok <- is.finite(time) &
    is.finite(x)

  if (!any(ok)) {
    return(NA_real_)
  }

  time_ok <- time[ok]
  x_ok <- x[ok]

  max_val <- max(
    x_ok,
    na.rm = TRUE
  )

  time_ok[
    which(
      x_ok == max_val
    )[1]
  ]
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


auc_trapezoid <- function(
  x,
  y
) {

  keep <- is.finite(x) &
    is.finite(y)

  x <- x[keep]
  y <- y[keep]

  if (length(x) < 2) {
    return(NA_real_)
  }

  ord <- order(x)

  x <- x[ord]
  y <- y[ord]

  sum(
    diff(x) *
      (
        head(y, -1) +
          tail(y, -1)
      ) /
      2
  )
}


roll_median3 <- function(x) {

  n <- length(x)

  if (n == 0) {
    return(numeric(0))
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
        return(NA_real_)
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

  if (!is.finite(lim) || lim <= 0) {
    lim <- max(
      x,
      na.rm = TRUE
    )
  }

  if (!is.finite(lim) || lim <= 0) {
    lim <- 1
  }

  lim
}



# ------------------------------------------------------------
# Sicher durch einen gruppenweisen Skalar teilen
#
# Vermeidet dplyr::if_else()-Größenfehler, wenn der Nenner
# pro Gruppe nur ein einzelner Wert ist.
# ------------------------------------------------------------

safe_divide_group <- function(x, denominator) {

  d <- as.numeric(denominator)[1]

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


# ============================================================
# 3) Zeitachse
#
# Für alle gruppierten Darstellungen verwenden wir wieder die
# gemeinsame nominelle 3-h-Zeitachse wie im alten Skript.
#
# TrackMate/Bio-Formats kann pro Series minimal unterschiedliche
# frameInterval-Werte liefern. Würden wir nach dem exakten
# trackmate_time_h gruppieren, würden Messungen desselben
# nominellen Zeitpunkts in getrennten Gruppen landen:
# Median/IQR wären dann keine Gruppenzusammenfassungen mehr.
#
# Die TrackMate-Zeit bleibt separat erhalten, wird aber NICHT
# zum Gruppieren oder für die x-Achse verwendet.
# ============================================================

global_first_timepoint <- min(
  df$timepoint,
  na.rm = TRUE
)

if ("trackmate_time_h" %in% names(df)) {
  df <- df %>%
    mutate(
      time_h_trackmate =
        as.numeric(
          trackmate_time_h
        )
    )
}

df <- df %>%
  mutate(
    time_h =
      (
        timepoint -
          global_first_timepoint
      ) * 3
  ) %>%
  arrange(
    series,
    timepoint
  )


# QC: zeigt, wie viele Kammern an jedem gemeinsamen Zeitpunkt
# tatsächlich in Median und IQR eingehen.
time_group_qc <- df %>%
  count(
    partikeltyp,
    timepoint,
    time_h,
    name = "n_kammern"
  )

message("")
message("Kammern pro Material × Zeitpunkt:")
print(
  time_group_qc,
  n = Inf
)


# ============================================================
# 4) Abgeleitete ZELL- und PARTIKELvariablen
# ============================================================

df <- df %>%
  group_by(series) %>%
  arrange(
    timepoint,
    .by_group = TRUE
  ) %>%
  mutate(

    # --------------------------------------------------------
    # Zellen
    # --------------------------------------------------------

    delta_lebend =
      lebende_zellen -
      lag(
        lebende_zellen
      ),

    delta_tot =
      tote_zellen -
      lag(
        tote_zellen
      ),

    delta_start_lebend =
      lebende_zellen -
      first_non_na(
        lebende_zellen
      ),

    delta_start_tot =
      tote_zellen -
      first_non_na(
        tote_zellen
      ),

    gesamt_zellen =
      lebende_zellen +
      tote_zellen,

    viabilitaet =
      if_else(
        gesamt_zellen > 0,
        100 *
          lebende_zellen /
          gesamt_zellen,
        NA_real_
      ),

    lebend_rel_start =
      safe_divide_group(
        lebende_zellen,
        first_non_na(
          lebende_zellen
        )
      ),


    # --------------------------------------------------------
    # Partikel
    # --------------------------------------------------------

    delta_partikel =
      partikelzahl -
      lag(
        partikelzahl
      ),

    delta_start_partikel =
      partikelzahl -
      first_non_na(
        partikelzahl
      ),

    partikel_rel_start =
      safe_divide_group(
        partikelzahl,
        first_non_na(
          partikelzahl
        )
      ),

    # 3-Punkt-Rollmedian für robustes Loading-Maximum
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
      ),

    delta_partikel_pct_peak =
      partikel_pct_peak -
      lag(
        partikel_pct_peak
      )

  ) %>%
  ungroup()


# ============================================================
# 5) QC
# ============================================================

message("")
message(
  "Input: ",
  normalizePath(
    input_file,
    mustWork = FALSE
  )
)

message(
  "NA lebende Zellen: ",
  sum(
    is.na(
      df$lebende_zellen
    )
  )
)

message(
  "NA tote Zellen: ",
  sum(
    is.na(
      df$tote_zellen
    )
  )
)

message(
  "NA TrackMate-Partikelzahl: ",
  sum(
    is.na(
      df$partikelzahl
    )
  )
)

message("")
message(
  "Alle Gruppen-Zeitverläufe verwenden Median + IQR."
)

message(
  "Es werden keine Mittelwerte geplottet."
)


# ============================================================
# 6) Cluster-Reihenfolge der Kammern
#
# Grundlage:
#   delta_start_lebend
#
# Silica und PET separat.
#
# Fehlende Zellwerte werden NUR in einer temporären Matrix
# fürs Clustering linear interpoliert.
# ============================================================

get_cluster_order <- function(
  data_group
) {

  first_tp <- min(
    data_group$timepoint,
    na.rm = TRUE
  )

  mat_df <- data_group %>%
    filter(
      timepoint != first_tp
    ) %>%
    select(
      series,
      timepoint,
      delta_start_lebend
    ) %>%
    pivot_wider(
      names_from = timepoint,
      values_from =
        delta_start_lebend,
      names_sort = TRUE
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
        ] <- approx(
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


cluster_silica <- df %>%
  filter(
    partikeltyp ==
      "Silica"
  ) %>%
  get_cluster_order()


cluster_pet <- df %>%
  filter(
    partikeltyp ==
      "PET"
  ) %>%
  get_cluster_order()


cluster_order <- bind_rows(
  cluster_silica,
  cluster_pet
)


df <- df %>%
  left_join(
    cluster_order,
    by = "series"
  )


# ============================================================
# 7) Themes
# ============================================================

theme_heatmap <- function() {

  theme_minimal(
    base_size = 12
  ) +

    theme(

      panel.grid =
        element_blank(),

      axis.text.y =
        element_blank(),

      axis.ticks.y =
        element_blank(),

      strip.text =
        element_text(
          size = 13,
          face = "bold"
        ),

      strip.background =
        element_rect(
          fill = "grey92",
          colour = "grey40"
        ),

      panel.spacing.y =
        grid::unit(
          0.08,
          "lines"
        ),

      plot.title =
        element_text(
          size = 16,
          face = "bold"
        ),

      plot.subtitle =
        element_text(
          size = 11
        ),

      legend.position =
        "right"
    )
}


theme_traj <- function() {

  theme_classic(
    base_size = 13
  ) +

    theme(

      strip.background =
        element_rect(
          fill = "grey92",
          colour = "grey40"
        ),

      strip.text =
        element_text(
          size = 12,
          face = "bold"
        ),

      plot.title =
        element_text(
          size = 16,
          face = "bold"
        ),

      plot.subtitle =
        element_text(
          size = 11
        )
    )
}


theme_box <- function() {

  theme_classic(
    base_size = 13
  ) +

    theme(

      legend.position =
        "top",

      legend.title =
        element_blank(),

      plot.title =
        element_text(
          size = 16,
          face = "bold"
        ),

      plot.subtitle =
        element_text(
          size = 11
        )
    )
}


# ============================================================
# 8) Farbgrenzen Delta-Zellen
# ============================================================

limit_live <-
  robust_symmetric_limit(
    df$delta_lebend
  )

limit_dead <-
  robust_symmetric_limit(
    df$delta_tot
  )

limit_particle_pct <-
  robust_symmetric_limit(
    df$
      delta_partikel_pct_peak
  )


first_timepoint <- min(
  df$timepoint,
  na.rm = TRUE
)


# ============================================================
# 9) ZELL-HEATMAPS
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
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value = "grey80"
  ) +

  labs(
    title =
      "Lebende Zellen",

    subtitle =
      "Kammern innerhalb von Silica bzw. PET nach Zellverlauf sortiert",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Zellzahl"
  ) +

  theme_heatmap()


print(p_live_heat)


p_dead_heat <- ggplot(
  df,
  aes(
    x = time_h,
    y = cluster_rank,
    fill = tote_zellen
  )
) +

  geom_tile(
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_viridis_c(
    option = "B",
    na.value = "grey80"
  ) +

  labs(
    title =
      "Tote Zellen",

    subtitle =
      "Identische Kammerreihenfolge wie bei den lebenden Zellen",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Zellzahl"
  ) +

  theme_heatmap()


print(p_dead_heat)


p_delta_live_heat <- ggplot(
  df %>%
    filter(
      timepoint !=
        first_timepoint
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill = delta_lebend
  )
) +

  geom_tile(
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "grey75",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -limit_live,
      limit_live
    ),
    oob =
      scales::squish,
    na.value =
      "grey95"
  ) +

  labs(
    title =
      "Änderung der lebenden Zellzahl",

    subtitle =
      "Vergleich mit dem unmittelbar vorherigen Bild",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      expression(
        Delta~"Zellen"
      )
  ) +

  theme_heatmap()


print(p_delta_live_heat)


p_delta_dead_heat <- ggplot(
  df %>%
    filter(
      timepoint !=
        first_timepoint
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill = delta_tot
  )
) +

  geom_tile(
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "grey75",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -limit_dead,
      limit_dead
    ),
    oob =
      scales::squish,
    na.value =
      "grey95"
  ) +

  labs(
    title =
      "Änderung der Zahl toter Zellen",

    subtitle =
      "Vergleich mit dem unmittelbar vorherigen Bild",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      expression(
        Delta~"Zellen"
      )
  ) +

  theme_heatmap()


print(p_delta_dead_heat)


# ============================================================
# 10) ZELL-Gruppensummaries: Median + IQR
# ============================================================

summary_live <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        lebende_zellen,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        lebende_zellen,
        0.25
      ),
    q75 =
      safe_quantile(
        lebende_zellen,
        0.75
      ),
    .groups = "drop"
  )


summary_dead <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        tote_zellen,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        tote_zellen,
        0.25
      ),
    q75 =
      safe_quantile(
        tote_zellen,
        0.75
      ),
    .groups = "drop"
  )


summary_start <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        delta_start_lebend,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        delta_start_lebend,
        0.25
      ),
    q75 =
      safe_quantile(
        delta_start_lebend,
        0.75
      ),
    .groups = "drop"
  )


summary_viability <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        viabilitaet,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        viabilitaet,
        0.25
      ),
    q75 =
      safe_quantile(
        viabilitaet,
        0.75
      ),
    .groups = "drop"
  )


# ============================================================
# 11) ZELL-Zeitverläufe
# ============================================================

p_live_trajectory <- ggplot() +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = lebende_zellen,
      group = series
    ),
    colour = "grey60",
    alpha = 0.25,
    linewidth = 0.35
  ) +

  geom_ribbon(
    data = summary_live,
    aes(
      x = time_h,
      ymin = q25,
      ymax = q75,
      fill = partikeltyp
    ),
    alpha = 0.25
  ) +

  geom_line(
    data = summary_live,
    aes(
      x = time_h,
      y = median,
      colour = partikeltyp
    ),
    linewidth = 1.2
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Verlauf der lebenden Zellzahlen",

    subtitle =
      "Graue Linien = Kammern; dicke Linie = Median; Band = IQR",

    x =
      "Zeit [h]",

    y =
      "Lebende Zellen"
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_live_trajectory)


p_dead_trajectory <- ggplot() +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = tote_zellen,
      group = series
    ),
    colour = "grey60",
    alpha = 0.25,
    linewidth = 0.35
  ) +

  geom_ribbon(
    data = summary_dead,
    aes(
      x = time_h,
      ymin = q25,
      ymax = q75,
      fill = partikeltyp
    ),
    alpha = 0.25
  ) +

  geom_line(
    data = summary_dead,
    aes(
      x = time_h,
      y = median,
      colour = partikeltyp
    ),
    linewidth = 1.2
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Verlauf der toten Zellzahlen",

    subtitle =
      "Graue Linien = Kammern; dicke Linie = Median; Band = IQR",

    x =
      "Zeit [h]",

    y =
      "Tote Zellen"
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_dead_trajectory)


p_start_change <- ggplot() +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = delta_start_lebend,
      group = series
    ),
    colour = "grey60",
    alpha = 0.20,
    linewidth = 0.35
  ) +

  geom_ribbon(
    data = summary_start,
    aes(
      x = time_h,
      ymin = q25,
      ymax = q75,
      fill = partikeltyp
    ),
    alpha = 0.25
  ) +

  geom_line(
    data = summary_start,
    aes(
      x = time_h,
      y = median,
      colour = partikeltyp
    ),
    linewidth = 1.2
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Änderung lebender Zellen gegenüber dem Start",

    subtitle =
      "Dicke Linie = Median; Band = IQR",

    x =
      "Zeit [h]",

    y =
      expression(
        Delta~"lebende Zellen"
      )
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_start_change)


p_compare_start <- ggplot(
  summary_start,
  aes(
    x = time_h,
    y = median,
    colour = partikeltyp,
    fill = partikeltyp
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +

  geom_ribbon(
    aes(
      ymin = q25,
      ymax = q75
    ),
    alpha = 0.18,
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
      "Zellveränderung: PET vs. Silica",

    subtitle =
      "Median und IQR",

    x =
      "Zeit [h]",

    y =
      expression(
        Delta~"lebende Zellen"
      ),

    colour = NULL,
    fill = NULL
  ) +

  theme_traj() +

  theme(
    legend.position =
      "top"
  )


print(p_compare_start)


p_viability <- ggplot() +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = viabilitaet,
      group = series
    ),
    colour = "grey60",
    alpha = 0.20,
    linewidth = 0.35
  ) +

  geom_ribbon(
    data = summary_viability,
    aes(
      x = time_h,
      ymin = q25,
      ymax = q75,
      fill = partikeltyp
    ),
    alpha = 0.25
  ) +

  geom_line(
    data = summary_viability,
    aes(
      x = time_h,
      y = median,
      colour = partikeltyp
    ),
    linewidth = 1.2
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_y_continuous(
    limits = c(
      0,
      100
    )
  ) +

  labs(
    title =
      "Viabilität",

    subtitle =
      "Median und IQR",

    x =
      "Zeit [h]",

    y =
      "Lebende Zellen [%]"
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_viability)


# ============================================================
# 12) Zell-Metriken pro Kammer
# ============================================================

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

    max_zuwachs =
      max_lebend -
      start_lebend,

    end_zuwachs =
      ende_lebend -
      start_lebend,

    time_max_lebend_h =
      time_of_first_max(
        time_h,
        lebende_zellen
      ),

    auc_lebend =
      auc_trapezoid(
        time_h,
        lebende_zellen
      ),

    auc_lebend_rel =
      auc_trapezoid(
        time_h,
        lebend_rel_start
      ),

    .groups =
      "drop"
  )


# ------------------------------------------------------------
# Start / Maximum / Ende
# ------------------------------------------------------------

cell_sme_long <- cell_metrics %>%
  select(
    series,
    partikeltyp,
    start_lebend,
    max_lebend,
    ende_lebend
  ) %>%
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
    phase = factor(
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


p_cell_sme <- ggplot(
  cell_sme_long,
  aes(
    x = phase,
    y = zellzahl,
    fill = partikeltyp,
    colour = partikeltyp
  )
) +

  geom_boxplot(
    position =
      position_dodge(
        width = 0.75
      ),
    width = 0.62,
    alpha = 0.65,
    outlier.shape = NA
  ) +

  geom_point(
    position =
      position_jitterdodge(
        jitter.width = 0.12,
        dodge.width = 0.75
      ),
    alpha = 0.40,
    size = 1.6
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Lebende Zellzahlen: Start, Maximum und Ende",

    subtitle =
      "Box = IQR; Mittellinie = Median; Punkte = Kammern",

    x = NULL,

    y =
      "Lebende Zellen"
  ) +

  theme_box()


print(p_cell_sme)


growth_long <- cell_metrics %>%
  select(
    series,
    partikeltyp,
    max_zuwachs,
    end_zuwachs
  ) %>%
  pivot_longer(
    cols = c(
      max_zuwachs,
      end_zuwachs
    ),
    names_to =
      "metric",
    values_to =
      "delta_zellen"
  ) %>%
  mutate(
    metric = factor(
      metric,
      levels = c(
        "max_zuwachs",
        "end_zuwachs"
      ),
      labels = c(
        "Maximum − Start",
        "Ende − Start"
      )
    )
  )


p_cell_growth <- ggplot(
  growth_long,
  aes(
    x = metric,
    y = delta_zellen,
    fill = partikeltyp,
    colour = partikeltyp
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +

  geom_boxplot(
    position =
      position_dodge(
        width = 0.75
      ),
    width = 0.62,
    alpha = 0.65,
    outlier.shape = NA
  ) +

  geom_point(
    position =
      position_jitterdodge(
        jitter.width = 0.12,
        dodge.width = 0.75
      ),
    alpha = 0.40,
    size = 1.6
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Zellzuwachs pro Kammer",

    x = NULL,

    y =
      expression(
        Delta~"lebende Zellen"
      )
  ) +

  theme_box()


print(p_cell_growth)


p_cell_max_time <- ggplot(
  cell_metrics,
  aes(
    x = partikeltyp,
    y = time_max_lebend_h,
    fill = partikeltyp,
    colour = partikeltyp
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
      "Zeitpunkt der höchsten Lebendzellzahl",

    x = NULL,

    y =
      "Zeit [h]"
  ) +

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_cell_max_time)


p_cell_auc_rel <- ggplot(
  cell_metrics,
  aes(
    x = partikeltyp,
    y = auc_lebend_rel,
    fill = partikeltyp,
    colour = partikeltyp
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
      "Start-normalisierte AUC der Lebendzellzahl",

    subtitle =
      "Jede Zellreihe wurde durch ihre eigene Startzellzahl geteilt",

    x = NULL,

    y =
      "Relative AUC [h]"
  ) +

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_cell_auc_rel)


# ============================================================
# 13) TRACKMATE-PARTIKEL:
#     Absolute Heatmaps getrennt
#
# Bewusst NICHT in einer gemeinsamen Farbskala:
# unterschiedliche Detektionsschwellen für Silica und PET.
# ============================================================

p_particle_heat_silica <- ggplot(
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
    width = 3,
    height = 1
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value = "grey85"
  ) +

  labs(
    title =
      "TrackMate-Spots: Silica",

    subtitle =
      "Absolute Spotzahl; Kammern nach Zellverlauf sortiert",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Spots"
  ) +

  theme_heatmap()


print(p_particle_heat_silica)


p_particle_heat_pet <- ggplot(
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
    width = 3,
    height = 1
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_viridis_c(
    option = "C",
    na.value = "grey85"
  ) +

  labs(
    title =
      "TrackMate-Spots: PET",

    subtitle =
      "Absolute Spotzahl; Kammern nach Zellverlauf sortiert",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "Spots"
  ) +

  theme_heatmap()


print(p_particle_heat_pet)


# ============================================================
# 14) Peak-normalisierte Partikel-Heatmap
#
# 100 % = robustes Maximum der jeweiligen Kammer
#          (3-Punkt-Rollmedian)
#
# Diese Darstellung ist für PET/Silica gemeinsam sinnvoller.
# ============================================================

p_particle_peak_heat <- ggplot(
  df,
  aes(
    x = time_h,
    y = cluster_rank,
    fill = partikel_pct_peak
  )
) +

  geom_tile(
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_viridis_c(
    option = "C",
    limits = c(
      0,
      100
    ),
    oob =
      scales::squish,
    na.value =
      "grey85"
  ) +

  labs(
    title =
      "Partikelniveau relativ zum eigenen Maximum",

    subtitle =
      "3-Punkt-Rollmedian; 100 % = robustes Maximum der Kammer",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      "% Peak"
  ) +

  theme_heatmap()


print(p_particle_peak_heat)


# ============================================================
# 15) Änderung der peak-normalisierten Partikelzahl
# ============================================================

p_particle_delta_heat <- ggplot(
  df %>%
    filter(
      timepoint !=
        first_timepoint
    ),
  aes(
    x = time_h,
    y = cluster_rank,
    fill =
      delta_partikel_pct_peak
  )
) +

  geom_tile(
    width = 3,
    height = 1
  ) +

  facet_grid(
    partikeltyp ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_reverse(
    breaks = NULL,
    expand = c(0, 0)
  ) +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "grey75",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -limit_particle_pct,
      limit_particle_pct
    ),
    oob =
      scales::squish,
    na.value =
      "grey95"
  ) +

  labs(
    title =
      "Änderung des Partikelniveaus",

    subtitle =
      "Änderung zum vorherigen Bild in Prozentpunkten des eigenen Peaks",

    x =
      "Zeit [h]",

    y =
      "Kammern",

    fill =
      expression(
        Delta~"% Peak"
      )
  ) +

  theme_heatmap()


print(p_particle_delta_heat)


# ============================================================
# 16) PARTIKEL-Zeitverläufe
# ============================================================

summary_particle_raw <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        partikelzahl,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        partikelzahl,
        0.25
      ),
    q75 =
      safe_quantile(
        partikelzahl,
        0.75
      ),
    .groups =
      "drop"
  )


p_particle_raw <- ggplot() +

  geom_line(
    data = df,
    aes(
      x = time_h,
      y = partikelzahl,
      group = series
    ),
    colour = "grey60",
    alpha = 0.20,
    linewidth = 0.35
  ) +

  geom_ribbon(
    data =
      summary_particle_raw,
    aes(
      x = time_h,
      ymin = q25,
      ymax = q75,
      fill = partikeltyp
    ),
    alpha = 0.25
  ) +

  geom_line(
    data =
      summary_particle_raw,
    aes(
      x = time_h,
      y = median,
      colour = partikeltyp
    ),
    linewidth = 1.2
  ) +

  facet_wrap(
    ~ partikeltyp,
    scales = "free_y"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "TrackMate-Spotzahl über die Zeit",

    subtitle =
      paste(
        "Median + IQR; absolute PET- und Silica-Counts",
        "wegen unterschiedlicher Detektionsschwellen nicht direkt vergleichen"
      ),

    x =
      "Zeit [h]",

    y =
      "Detektierte Spots"
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_raw)


summary_particle_peak <- df %>%
  group_by(
    partikeltyp,
    time_h
  ) %>%
  summarise(
    median =
      median(
        partikel_pct_peak,
        na.rm = TRUE
      ),
    q25 =
      safe_quantile(
        partikel_pct_peak,
        0.25
      ),
    q75 =
      safe_quantile(
        partikel_pct_peak,
        0.75
      ),
    .groups =
      "drop"
  )


p_particle_peak_summary <- ggplot(
  summary_particle_peak,
  aes(
    x = time_h,
    y = median,
    colour = partikeltyp,
    fill = partikeltyp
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

  scale_y_continuous(
    limits = c(
      0,
      105
    )
  ) +

  labs(
    title =
      "Peak-normalisierter Partikelverlauf",

    subtitle =
      "Median und IQR; 100 % = robustes Maximum jeder Kammer",

    x =
      "Zeit [h]",

    y =
      "Spots relativ zum Kammermaximum [%]",

    colour = NULL,
    fill = NULL
  ) +

  theme_traj() +

  theme(
    legend.position =
      "top"
  )


print(p_particle_peak_summary)


# ============================================================
# 17) PARTIKEL-Metriken pro Kammer
# ============================================================

particle_metrics <- df %>%
  group_by(
    series,
    partikeltyp
  ) %>%
  summarise(

    start_partikel =
      first_non_na(
        partikelzahl
      ),

    max_partikel =
      max_non_na(
        partikelzahl
      ),

    ende_partikel =
      last_non_na(
        partikelzahl
      ),

    time_max_partikel_h =
      time_of_first_max(
        time_h,
        partikel_smooth
      ),

    peak_partikel_smooth =
      max_non_na(
        partikel_smooth
      ),

    ende_partikel_smooth =
      last_non_na(
        partikel_smooth
      ),

    retention_ende_pct =
      if_else(
        is.finite(
          peak_partikel_smooth
        ) &
          peak_partikel_smooth > 0,

        100 *
          ende_partikel_smooth /
          peak_partikel_smooth,

        NA_real_
      ),

    verlust_nach_peak_pct =
      100 -
      retention_ende_pct,

    ende_vs_start_pct =
      if_else(
        is.finite(
          start_partikel
        ) &
          start_partikel > 0,

        100 *
          ende_partikel /
          start_partikel,

        NA_real_
      ),

    peak_vs_start_fold =
      if_else(
        is.finite(
          start_partikel
        ) &
          start_partikel > 0,

        peak_partikel_smooth /
          start_partikel,

        NA_real_
      ),

    auc_partikel_peaknorm =
      auc_trapezoid(
        time_h,
        partikel_pct_peak /
          100
      ),

    .groups =
      "drop"
  )


# ============================================================
# 18) Partikel: Start / Maximum / Ende
#
# Facets mit eigener y-Achse:
# KEIN direkter absoluter PET-vs.-Silica-Vergleich.
# ============================================================

particle_sme_long <- particle_metrics %>%
  select(
    series,
    partikeltyp,
    start_partikel,
    max_partikel,
    ende_partikel
  ) %>%
  pivot_longer(
    cols = c(
      start_partikel,
      max_partikel,
      ende_partikel
    ),
    names_to =
      "phase",
    values_to =
      "spots"
  ) %>%
  mutate(
    phase = factor(
      phase,
      levels = c(
        "start_partikel",
        "max_partikel",
        "ende_partikel"
      ),
      labels = c(
        "Start",
        "Maximum",
        "Ende"
      )
    )
  )


p_particle_sme <- ggplot(
  particle_sme_long,
  aes(
    x = phase,
    y = spots,
    fill = partikeltyp,
    colour = partikeltyp
  )
) +

  geom_boxplot(
    width = 0.60,
    alpha = 0.65,
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.12,
    alpha = 0.40,
    size = 1.5
  ) +

  facet_wrap(
    ~ partikeltyp,
    scales = "free_y"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "TrackMate-Spots: Start, Maximum und Ende",

    subtitle =
      "Innerhalb jedes Materials interpretieren; unterschiedliche Detektionsschwellen",

    x = NULL,

    y =
      "Detektierte Spots"
  ) +

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_sme)


# ============================================================
# 19) Zeitpunkt des Partikelmaximums
# ============================================================

p_particle_peak_time <- ggplot(
  particle_metrics,
  aes(
    x = partikeltyp,
    y = time_max_partikel_h,
    fill = partikeltyp,
    colour = partikeltyp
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

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_peak_time)


# ============================================================
# 20) Retention am Ende relativ zum Peak
# ============================================================

p_particle_retention <- ggplot(
  particle_metrics,
  aes(
    x = partikeltyp,
    y = retention_ende_pct,
    fill = partikeltyp,
    colour = partikeltyp
  )
) +

  geom_hline(
    yintercept = 100,
    linetype = "dashed",
    colour = "grey60"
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
      "Endwert relativ zum robusten Maximum jeder Kammer",

    x = NULL,

    y =
      "Retention [%]"
  ) +

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_retention)


# ============================================================
# 21) Peak vs. Start:
#     Wie stark werden Partikel zunächst in die Kammer geladen?
# ============================================================

p_particle_loading <- ggplot(
  particle_metrics,
  aes(
    x = partikeltyp,
    y = peak_vs_start_fold,
    fill = partikeltyp,
    colour = partikeltyp
  )
) +

  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "grey60"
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
      "Partikelanstieg während der Beladungsphase",

    subtitle =
      "Robustes Maximum relativ zum ersten Bild",

    x = NULL,

    y =
      "Peak / Start [Fold]"
  ) +

  theme_box() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_loading)


# ============================================================
# 22) Zell- und Partikelmetriken verbinden
# ============================================================

combined_metrics <- cell_metrics %>%
  left_join(
    particle_metrics,
    by = c(
      "series",
      "partikeltyp"
    )
  )


# ============================================================
# 23) Partikelretention vs. Zellveränderung
#
# EIN Punkt pro Kammer.
# ============================================================

p_retention_vs_cells <- ggplot(
  combined_metrics,
  aes(
    x = retention_ende_pct,
    y = end_zuwachs,
    colour = partikeltyp
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "grey75"
  ) +

  geom_point(
    alpha = 0.65,
    size = 2
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.9
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Partikelretention und Zellveränderung",

    subtitle =
      "Ein Punkt = eine Kammer; Regression nur explorativ",

    x =
      "Partikelretention am Ende [% des Peaks]",

    y =
      expression(
        Delta~"lebende Zellen: Ende - Start"
      )
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_retention_vs_cells)


# ============================================================
# 24) Dynamischer Zusammenhang:
#     Partikelniveau vs. Zelländerung
#
# Jeder Punkt = Kammer × Timepoint.
# Wiederholungsmessungen -> NICHT als unabhängige Punkte
# für einfache inferenzstatistische Tests behandeln.
# ============================================================

p_particle_cells_time <- ggplot(
  df,
  aes(
    x = partikel_pct_peak,
    y = delta_start_lebend,
    colour = partikeltyp
  )
) +

  geom_point(
    alpha = 0.18,
    size = 1.2
  ) +

  geom_smooth(
    method = "loess",
    se = TRUE,
    linewidth = 0.9
  ) +

  facet_wrap(
    ~ partikeltyp
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Partikelniveau und Zellveränderung über die Zeit",

    subtitle =
      "Jeder Punkt = Kammer × Timepoint; LOESS nur explorativ",

    x =
      "Partikelniveau [% des eigenen Peaks]",

    y =
      expression(
        Delta~"lebende Zellen gegenüber Start"
      )
  ) +

  theme_traj() +

  theme(
    legend.position =
      "none"
  )


print(p_particle_cells_time)


# ============================================================
# 25) OPTIONAL:
#     Alte Fiji-Partikelzählung vs. TrackMate
#
# Nur falls partikelzahl_alt vorhanden ist.
# ============================================================

if (
  "partikelzahl_alt" %in%
    names(df)
) {

  p_old_vs_trackmate <- ggplot(
    df,
    aes(
      x =
        partikelzahl_alt,
      y =
        partikelzahl,
      colour =
        partikeltyp
    )
  ) +

    geom_point(
      alpha = 0.30,
      size = 1.4
    ) +

    geom_smooth(
      method = "lm",
      se = TRUE,
      linewidth = 0.9
    ) +

    facet_wrap(
      ~ partikeltyp,
      scales = "free"
    ) +

    scale_colour_brewer(
      palette = "Dark2"
    ) +

    labs(
      title =
        "Alte Fiji-Zählung vs. TrackMate",

      subtitle =
        "Diagnostischer Vergleich der beiden Segmentierungsansätze",

      x =
        "Alte Fiji-Partikelzahl",

      y =
        "TrackMate-Spotzahl"
    ) +

    theme_traj() +

    theme(
      legend.position =
        "none"
    )


  print(
    p_old_vs_trackmate
  )
}


# ============================================================
# 26) Konsolentabellen
# ============================================================

message("")
message("=== Zellmetriken pro Kammer ===")
print(
  cell_metrics,
  n = Inf
)

message("")
message("=== Partikelmetriken pro Kammer ===")
print(
  particle_metrics,
  n = Inf
)

message("")
message("=== Kombinierte Metriken ===")
print(
  combined_metrics,
  n = Inf
)


# ============================================================
# 27) Plotnamen
# ============================================================
#
# Zellen:
#   p_live_heat
#   p_dead_heat
#   p_delta_live_heat
#   p_delta_dead_heat
#   p_live_trajectory
#   p_dead_trajectory
#   p_start_change
#   p_compare_start
#   p_viability
#   p_cell_sme
#   p_cell_growth
#   p_cell_max_time
#   p_cell_auc_rel
#
# Partikel:
#   p_particle_heat_silica
#   p_particle_heat_pet
#   p_particle_peak_heat
#   p_particle_delta_heat
#   p_particle_raw
#   p_particle_peak_summary
#   p_particle_sme
#   p_particle_peak_time
#   p_particle_retention
#   p_particle_loading
#   p_retention_vs_cells
#   p_particle_cells_time
#
# Optional:
#   p_old_vs_trackmate
#
# ============================================================

message("")
message("Exploration abgeschlossen.")
message("Es wurde nichts gespeichert.")
message("")
message(
  "Absolute TrackMate-Counts von PET und Silica ",
  "nicht direkt vergleichen:"
)
message(
  "Die Materialien wurden mit unterschiedlichen ",
  "Quality-Thresholds detektiert."
)
