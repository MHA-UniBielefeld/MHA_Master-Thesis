#!/usr/bin/env Rscript

# ============================================================
# 05_within_time_cell_masking_analysis.R
#
# Ziel:
# Prüfen, ob Kammern mit MEHR lebenden Zellen als andere
# Kammern desselben Materials und desselben Zeitpunkts
# systematisch WENIGER detektierbare Partikel zeigen.
#
# Das ist für die Maskierungshypothese besser geeignet als
# ΔZellen vs. ΔPartikel, weil Maskierung eher von der absoluten
# Zellmenge abhängt als davon, wie viele Zellen im letzten
# 3-h-Intervall hinzugekommen sind.
#
# Primäre Frage:
#   Innerhalb von Silica, bei gleichem Zeitpunkt:
#   mehr Zellen -> weniger detektierbare Partikel?
#
# Modell getrennt für Silica und PET:
#
#   log(1 + Partikelzahl) ~ Lebendzellzahl
#                           + Faktor(Zeitpunkt)
#                           + Faktor(Series)
#
# Der Koeffizient für Lebendzellzahl wird also aus der Variation
# innerhalb desselben Zeitpunkts und innerhalb derselben Series
# geschätzt. Standardfehler werden nach Series geclustert.
#
# Zusätzlich:
#   - Frisch-Waugh-Lovell-Residualplot:
#       Zellzahl und Partikelzahl werden jeweils um Zeit- und
#       Series-Effekte bereinigt und gegeneinander aufgetragen.
#
#   - Sensitivitätskurve:
#       Was würde das Modell erwarten, wenn die Zellzahl jeder
#       Kammer auf ihrem eigenen Startniveau geblieben wäre?
#
# WICHTIG:
# Diese "zellzahl-adjustierte" Kurve ist KEINE Rekonstruktion
# der wahren physischen Partikelzahl. Sie ist eine modellbasierte
# Sensitivitätsanalyse unter der Annahme, dass der geschätzte
# Zusammenhang tatsächlich optische Maskierung repräsentiert.
#
# Wie zuvor:
#   - 2 PET-Kammern mit den höchsten Lebendzellzahlen am Ende
#     werden ausgeschlossen.
#   - PET und Silica wurden mit verschiedenen TrackMate-
#     Thresholds detektiert. Absolute Count-Höhen deshalb nicht
#     direkt zwischen Materialien vergleichen.
#
# Input:
#   results_trackmate.csv
#
# Output:
#   within_time_cell_masking_analysis/
# ============================================================


# ============================================================
# 0) Pakete
# ============================================================

required <- c(
  "tidyverse",
  "sandwich"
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
  library(sandwich)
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
  "within_time_cell_masking_analysis"
}

TIME_STEP_H <- 3

AUTO_EXCLUDE_TOP_N_PET_END_LIVE <- 2L
EXCLUDE_SERIES_MANUAL <- integer(0)

BASE_SIZE <- 15
DPI <- 600

dir.create(
  OUTPUT_DIR,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2) Hilfsfunktionen
# ============================================================

last_non_na <- function(x) {

  idx <- which(
    is.finite(x)
  )

  if (length(idx) == 0) {
    return(NA_real_)
  }

  x[idx[length(idx)]]
}


first_non_na <- function(x) {

  idx <- which(
    is.finite(x)
  )

  if (length(idx) == 0) {
    return(NA_real_)
  }

  x[idx[1]]
}


safe_relative_to_start <- function(x) {

  start <- first_non_na(x)

  if (
    !is.finite(start) ||
    start <= 0
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  100 * x / start
}


save_plot <- function(
  p,
  filename,
  width = 10.5,
  height = 6.5
) {

  ggsave(
    file.path(
      OUTPUT_DIR,
      paste0(
        filename,
        ".png"
      )
    ),
    p,
    width = width,
    height = height,
    dpi = DPI,
    bg = "white"
  )

  ggsave(
    file.path(
      OUTPUT_DIR,
      paste0(
        filename,
        ".pdf"
      )
    ),
    p,
    width = width,
    height = height,
    bg = "white"
  )
}


theme_pub <- function() {

  theme_classic(
    base_size = BASE_SIZE
  ) +

    theme(

      plot.title =
        element_text(
          face = "bold",
          size = BASE_SIZE + 3
        ),

      plot.subtitle =
        element_text(
          size = BASE_SIZE - 2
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
          colour = "grey45"
        ),

      legend.position =
        "top",

      legend.title =
        element_blank()
    )
}


mean_sd_summary <- function(
  data,
  value_col
) {

  value_col <- rlang::ensym(
    value_col
  )

  data %>%
    group_by(
      partikeltyp,
      time_h,
      curve
    ) %>%
    summarise(

      mean =
        mean(
          !!value_col,
          na.rm = TRUE
        ),

      sd =
        sd(
          !!value_col,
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
}


# ============================================================
# 3) Daten laden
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
  "lebende_zellen"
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
# 4) Zwei auffällige PET-Kammern ausschließen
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

    .groups =
      "drop"
  )


auto_excluded <- integer(0)


if (
  AUTO_EXCLUDE_TOP_N_PET_END_LIVE > 0
) {

  auto_excluded <-
    end_live_by_series %>%
    filter(
      partikeltyp == "PET",
      is.finite(
        end_live
      )
    ) %>%
    arrange(
      desc(
        end_live
      )
    ) %>%
    slice_head(
      n =
        AUTO_EXCLUDE_TOP_N_PET_END_LIVE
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


write_csv(
  excluded_chambers,
  file.path(
    OUTPUT_DIR,
    "excluded_chambers.csv"
  )
)


message("")
message(
  "Ausgeschlossene PET-Kammern:"
)

print(
  excluded_chambers,
  n = Inf
)


df <- df_raw %>%
  filter(
    !series %in%
      exclude_series
  )


# ============================================================
# 5) Gemeinsame Zeitachse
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
      TIME_STEP_H,

    log_partikel =
      log1p(
        partikelzahl
      )
  )


# ============================================================
# 6) Modell pro Material
#
# Zwei-Wege-Fixed-Effects:
#   - Zeitpunkt
#   - Series
#
# Cluster-robuste SE nach Series.
# ============================================================

fit_material <- function(
  data_material
) {

  mat_name <-
    unique(
      as.character(
        data_material$partikeltyp
      )
    )


  model_data <- data_material %>%
    filter(
      is.finite(
        log_partikel
      ),
      is.finite(
        lebende_zellen
      )
    ) %>%
    mutate(
      time_factor =
        factor(
          timepoint
        ),
      series_factor =
        factor(
          series
        )
    )


  fit <- lm(
    log_partikel ~
      lebende_zellen +
      time_factor +
      series_factor,
    data =
      model_data
  )


  # Cluster-robuste Kovarianzmatrix nach Kammer.
  vc <- sandwich::vcovCL(
    fit,
    cluster =
      model_data$series,
    type =
      "HC1"
  )


  beta <-
    coef(
      fit
    )[
      "lebende_zellen"
    ]


  se_cluster <-
    sqrt(
      diag(
        vc
      )
    )[
      "lebende_zellen"
    ]


  z_value <-
    beta /
    se_cluster


  p_value <-
    2 *
    pnorm(
      abs(
        z_value
      ),
      lower.tail =
        FALSE
    )


  # ----------------------------------------------------------
  # Frisch-Waugh-Lovell:
  # Beide Variablen separat um Zeit + Series bereinigen.
  # Der lineare Zusammenhang der Residuen entspricht dem
  # Zellzahl-Koeffizienten im vollständigen Modell.
  # ----------------------------------------------------------

  fit_cells <- lm(
    lebende_zellen ~
      time_factor +
      series_factor,
    data =
      model_data
  )


  fit_particles <- lm(
    log_partikel ~
      time_factor +
      series_factor,
    data =
      model_data
  )


  residual_data <- model_data %>%
    mutate(

      cell_residual =
        resid(
          fit_cells
        ),

      particle_residual =
        resid(
          fit_particles
        )
    )


  list(

    material =
      mat_name,

    fit =
      fit,

    model_data =
      model_data,

    residual_data =
      residual_data,

    coefficient =
      tibble(

        partikeltyp =
          mat_name,

        beta_cells =
          as.numeric(
            beta
          ),

        cluster_se =
          as.numeric(
            se_cluster
          ),

        ci95_low =
          as.numeric(
            beta -
              1.96 *
              se_cluster
          ),

        ci95_high =
          as.numeric(
            beta +
              1.96 *
              se_cluster
          ),

        p_value_cluster =
          as.numeric(
            p_value
          ),

        n_observations =
          nrow(
            model_data
          ),

        n_series =
          n_distinct(
            model_data$series
          )
      )
  )
}


fit_silica <- fit_material(
  df %>%
    filter(
      partikeltyp ==
        "Silica"
    )
)


fit_pet <- fit_material(
  df %>%
    filter(
      partikeltyp ==
        "PET"
    )
)


coefficients <- bind_rows(
  fit_silica$coefficient,
  fit_pet$coefficient
)


write_csv(
  coefficients,
  file.path(
    OUTPUT_DIR,
    "within_time_cell_effect_coefficients.csv"
  )
)


message("")
message(
  "Zellzahl-Koeffizienten:"
)

print(
  coefficients,
  n = Inf
)


# ============================================================
# 7) Residualdaten zusammenführen
# ============================================================

residual_data <- bind_rows(
  fit_silica$residual_data,
  fit_pet$residual_data
)


write_csv(
  residual_data,
  file.path(
    OUTPUT_DIR,
    "within_time_residual_data.csv"
  )
)


# ============================================================
# 8) Plot 1:
# Primärer Silica-Test
#
# x > 0:
#   Kammer hat mehr Zellen als aufgrund von Zeitpunkt und
#   Series-Grundniveau erwartet.
#
# y < 0:
#   Kammer hat weniger detektierbare Partikel als aufgrund von
#   Zeitpunkt und Series-Grundniveau erwartet.
#
# Negative Steigung wäre mit Maskierung vereinbar.
# ============================================================

beta_silica <-
  fit_silica$coefficient$
    beta_cells[1]


p_silica <- ggplot(
  fit_silica$residual_data,
  aes(
    x =
      cell_residual,
    y =
      particle_residual
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "grey82"
  ) +

  geom_vline(
    xintercept = 0,
    colour = "grey82"
  ) +

  geom_point(
    alpha = 0.24,
    size = 1.5
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1.2
  ) +

  labs(
    title =
      "Silica: Zellzahl und detektierbare Partikel bei gleichem Zeitpunkt",

    subtitle =
      paste0(
        "Zeit- und Kammer-Effekte entfernt; ",
        "β = ",
        format(
          beta_silica,
          digits = 3
        )
      ),

    x =
      "Relative Lebendzellzahl\n(Residual nach Kontrolle von Zeit und Kammer)",

    y =
      "Relative log(1 + Partikelzahl)\n(Residual nach Kontrolle von Zeit und Kammer)"
  ) +

  theme_pub() +

  theme(
    legend.position =
      "none"
  )


print(
  p_silica
)

save_plot(
  p_silica,
  "01_silica_within_time_cells_vs_particles"
)


# ============================================================
# 9) Plot 2:
# Beide Materialien als Diagnose
# ============================================================

p_both <- ggplot(
  residual_data,
  aes(
    x =
      cell_residual,
    y =
      particle_residual,
    colour =
      partikeltyp
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "grey82"
  ) +

  geom_vline(
    xintercept = 0,
    colour = "grey82"
  ) +

  geom_point(
    alpha = 0.22,
    size = 1.35
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1.1
  ) +

  facet_wrap(
    ~ partikeltyp,
    scales = "free_x"
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  labs(
    title =
      "Zellzahl und detektierbare Partikel bei gleichem Zeitpunkt",

    subtitle =
      "Zeit- und Kammer-Effekte aus beiden Variablen entfernt",

    x =
      "Residual der Lebendzellzahl",

    y =
      "Residual von log(1 + Partikelzahl)"
  ) +

  theme_pub() +

  theme(
    legend.position =
      "none"
  )


print(
  p_both
)

save_plot(
  p_both,
  "02_both_materials_within_time_cells_vs_particles"
)


# ============================================================
# 10) Sensitivitätsanalyse:
# Partikelzahl auf eigene Startzellzahl adjustieren
#
# Für jede Beobachtung:
#
# log_partikel_cf =
#   log_partikel -
#   beta * (aktuelle Zellzahl - eigene Startzellzahl)
#
# Bei beta < 0 und wachsender Zellzahl wird die adjustierte
# Partikelzahl dadurch höher als die gemessene.
#
# Interpretation:
# "Was würde dieses Modell erwarten, wenn die Zellzahl dieser
#  Kammer auf ihrem Startniveau geblieben wäre?"
#
# NICHT:
# "wahre Partikelzahl".
# ============================================================

beta_table <- coefficients %>%
  select(
    partikeltyp,
    beta_cells
  )


df_adjusted <- df %>%
  left_join(
    beta_table,
    by =
      "partikeltyp"
  ) %>%
  group_by(series) %>%
  arrange(
    timepoint,
    .by_group = TRUE
  ) %>%
  mutate(

    start_cells =
      first_non_na(
        lebende_zellen
      ),

    delta_cells_from_start =
      lebende_zellen -
      start_cells,

    log_partikel_adjusted =
      log_partikel -
      beta_cells *
      delta_cells_from_start,

    partikelzahl_adjusted =
      pmax(
        exp(
          log_partikel_adjusted
        ) -
          1,
        0
      ),

    observed_relative_start =
      safe_relative_to_start(
        partikelzahl
      ),

    adjusted_relative_start =
      if (
        is.finite(
          first_non_na(
            partikelzahl
          )
        ) &&
        first_non_na(
          partikelzahl
        ) > 0
      ) {
        100 *
          partikelzahl_adjusted /
          first_non_na(
            partikelzahl
          )
      } else {
        rep(
          NA_real_,
          n()
        )
      }

  ) %>%
  ungroup()


write_csv(
  df_adjusted,
  file.path(
    OUTPUT_DIR,
    "cellcount_adjusted_sensitivity_data.csv"
  )
)


# ============================================================
# 11) Plot 3:
# Silica gemessen vs. auf Startzellzahl adjustiert
# ============================================================

silica_long <- df_adjusted %>%
  filter(
    partikeltyp ==
      "Silica"
  ) %>%
  select(
    series,
    partikeltyp,
    time_h,
    gemessen =
      partikelzahl,
    adjustiert =
      partikelzahl_adjusted
  ) %>%
  pivot_longer(
    cols = c(
      gemessen,
      adjustiert
    ),
    names_to =
      "curve",
    values_to =
      "value"
  ) %>%
  mutate(
    curve =
      factor(
        curve,
        levels = c(
          "gemessen",
          "adjustiert"
        ),
        labels = c(
          "Gemessen",
          "Auf Startzellzahl adjustiert"
        )
      )
  )


silica_summary <-
  mean_sd_summary(
    silica_long,
    value
  )


p_silica_adjusted <- ggplot(
  silica_summary,
  aes(
    x = time_h,
    y = mean,
    colour = curve,
    fill = curve,
    group = curve
  )
) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.16,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.4
  ) +

  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand =
      expansion(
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
    expand =
      expansion(
        mult = c(
          0,
          0.04
        )
      )
  ) +

  labs(
    title =
      "Silica: gemessene und zellzahl-adjustierte Partikelzahl",

    subtitle =
      "Mittelwert ± SD; Adjustierung auf die Startzellzahl jeder Kammer",

    x =
      "Zeit [h]",

    y =
      "Detektierte Partikelzahl",

    colour = NULL,
    fill = NULL
  ) +

  theme_pub()


print(
  p_silica_adjusted
)

save_plot(
  p_silica_adjusted,
  "03_silica_observed_vs_adjusted_counts"
)


# ============================================================
# 12) Plot 4:
# Silica relativ zum eigenen Partikel-Startwert
# ============================================================

silica_relative_long <- df_adjusted %>%
  filter(
    partikeltyp ==
      "Silica"
  ) %>%
  select(
    series,
    partikeltyp,
    time_h,
    gemessen =
      observed_relative_start,
    adjustiert =
      adjusted_relative_start
  ) %>%
  pivot_longer(
    cols = c(
      gemessen,
      adjustiert
    ),
    names_to =
      "curve",
    values_to =
      "value"
  ) %>%
  mutate(
    curve =
      factor(
        curve,
        levels = c(
          "gemessen",
          "adjustiert"
        ),
        labels = c(
          "Gemessen",
          "Auf Startzellzahl adjustiert"
        )
      )
  )


silica_relative_summary <-
  mean_sd_summary(
    silica_relative_long,
    value
  )


p_silica_relative <- ggplot(
  silica_relative_summary,
  aes(
    x = time_h,
    y = mean,
    colour = curve,
    fill = curve,
    group = curve
  )
) +

  geom_hline(
    yintercept = 100,
    linetype = "dashed",
    colour = "grey65"
  ) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.16,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.4
  ) +

  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand =
      expansion(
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
    expand =
      expansion(
        mult = c(
          0,
          0.04
        )
      )
  ) +

  labs(
    title =
      "Silica: Partikelzahl relativ zum Startwert",

    subtitle =
      "Mittelwert ± SD; 100 % = Partikelzahl der jeweiligen Kammer bei 0 h",

    x =
      "Zeit [h]",

    y =
      "Partikelzahl [% des Startwerts]",

    colour = NULL,
    fill = NULL
  ) +

  theme_pub()


print(
  p_silica_relative
)

save_plot(
  p_silica_relative,
  "04_silica_observed_vs_adjusted_relative_start"
)


# ============================================================
# 13) Zellzahlverlauf als Kontext
# ============================================================

cell_summary <- df %>%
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


p_cells <- ggplot(
  cell_summary,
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
    linewidth = 1.4
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  scale_fill_brewer(
    palette = "Dark2"
  ) +

  scale_x_continuous(
    limits = c(
      0,
      NA
    ),
    expand =
      expansion(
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
    expand =
      expansion(
        mult = c(
          0,
          0.04
        )
      )
  ) +

  labs(
    title =
      "Lebendzellzahl über die Zeit",

    subtitle =
      "Mittelwert ± SD",

    x =
      "Zeit [h]",

    y =
      "Lebende Zellen",

    colour = NULL,
    fill = NULL
  ) +

  theme_pub()


print(
  p_cells
)

save_plot(
  p_cells,
  "05_live_cells_context"
)


# ============================================================
# 14) Tabellen speichern
# ============================================================

write_csv(
  silica_summary,
  file.path(
    OUTPUT_DIR,
    "summary_silica_observed_adjusted_counts_mean_sd.csv"
  )
)


write_csv(
  silica_relative_summary,
  file.path(
    OUTPUT_DIR,
    "summary_silica_observed_adjusted_relative_start_mean_sd.csv"
  )
)


write_csv(
  cell_summary,
  file.path(
    OUTPUT_DIR,
    "summary_live_cells_mean_sd.csv"
  )
)


# ============================================================
# 15) Abschluss
# ============================================================

message("")
message("Fertig.")

message(
  "Ergebnisse gespeichert in: ",
  normalizePath(
    OUTPUT_DIR,
    mustWork = FALSE
  )
)

message("")
message(
  "Primärer Test: 01_silica_within_time_cells_vs_particles"
)

message(
  "Negatives beta_cells wäre mit Maskierung vereinbar; ",
  "beta nahe 0 spricht dagegen, dass die reine Zellzahl den ",
  "Silica-Partikelverlust gut erklärt."
)

message(
  "Die adjustierten Kurven sind nur Sensitivitätsanalysen, ",
  "keine Rekonstruktion der wahren Partikelzahl."
)
