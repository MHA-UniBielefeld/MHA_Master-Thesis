#!/usr/bin/env Rscript

# ============================================================
# 06_within_time_masking_presentation.R
#
# Präsentationsversion der Analyse:
#   Zellzahl vs. detektierbare Partikel bei gleichem Zeitpunkt.
#
# Basis:
#   results_trackmate.csv
#
# Output:
#   within_time_masking_presentation/
#
# Graphen:
#   01_silica_zellzahl_vs_partikel
#   02_pet_silica_zellzahl_vs_partikel
#   03_silica_gemessen_vs_adjustiert
#   04_silica_relativ_zum_startwert
#   05_lebendzellzahl_verlauf
#
# Tabellen:
#   beta_values.csv
#   beta_values_powerpoint.tsv
#
# Außerdem:
#   equations_powerpoint.txt
#
# Alle Graphen:
#   - ohne Unterüberschrift
#   - große Schrift
#   - PNG 600 dpi + PDF
#
# Statistik:
#   log(1 + Partikelzahl) ~ Lebendzellzahl
#                           + Zeitpunkt
#                           + Series
#
# Standardfehler:
#   cluster-robust nach Series.
#
# Zwei PET-Kammern mit den höchsten Endzellzahlen werden
# wie zuvor ausgeschlossen.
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
  "within_time_masking_presentation"
}

TIME_STEP_H <- 3

AUTO_EXCLUDE_TOP_N_PET_END_LIVE <- 2L
EXCLUDE_SERIES_MANUAL <- integer(0)

BASE_SIZE <- 17
DPI <- 600

PLOT_WIDTH <- 11.5
PLOT_HEIGHT <- 6.7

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


safe_relative_to_start <- function(
  numerator,
  denominator_vector
) {

  start <- first_non_na(
    denominator_vector
  )

  if (
    !is.finite(start) ||
    start <= 0
  ) {

    return(
      rep(
        NA_real_,
        length(numerator)
      )
    )
  }

  100 *
    numerator /
    start
}


save_plot <- function(
  p,
  filename,
  width = PLOT_WIDTH,
  height = PLOT_HEIGHT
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


theme_presentation <- function() {

  theme_classic(
    base_size = BASE_SIZE
  ) +

    theme(

      plot.title =
        element_text(
          face = "bold",
          size = BASE_SIZE + 3,
          margin = margin(
            b = 12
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
          linewidth = 0.6
        ),

      panel.spacing =
        grid::unit(
          0.4,
          "cm"
        ),

      legend.position =
        "top",

      legend.title =
        element_blank(),

      legend.text =
        element_text(
          size = BASE_SIZE - 1
        )
    )
}


mean_sd_summary <- function(
  data,
  value_col
) {

  value_col <-
    rlang::ensym(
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
      as.numeric(
        partikelzahl
      ),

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
# 4) Auffällige PET-Kammern ausschließen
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


df <- df_raw %>%
  filter(
    !series %in%
      exclude_series
  )


# ============================================================
# 5) Zeitachse + Transformation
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
# 6) Modellfunktion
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


  cluster_se <-
    sqrt(
      diag(
        vc
      )
    )[
      "lebende_zellen"
    ]


  z_value <-
    beta /
    cluster_se


  p_value <-
    2 *
    pnorm(
      abs(
        z_value
      ),
      lower.tail =
        FALSE
    )


  # Residuen nach Entfernung von Zeit- und Kammer-Effekten.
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


  coefficient <-
    tibble(

      partikeltyp =
        mat_name,

      beta =
        as.numeric(
          beta
        ),

      cluster_se =
        as.numeric(
          cluster_se
        ),

      ci95_low =
        as.numeric(
          beta -
            1.96 *
            cluster_se
        ),

      ci95_high =
        as.numeric(
          beta +
            1.96 *
            cluster_se
        ),

      p_value =
        as.numeric(
          p_value
        ),

      effect_percent_per_cell =
        100 *
        (
          exp(
            beta
          ) -
            1
        ),

      n =
        nrow(
          model_data
        ),

      n_series =
        n_distinct(
          model_data$series
        )
    )


  list(

    fit =
      fit,

    residual_data =
      residual_data,

    coefficient =
      coefficient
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


# ============================================================
# 7) Beta-Tabelle speichern
# ============================================================

beta_table <- coefficients %>%
  transmute(

    Material =
      partikeltyp,

    Beta =
      round(
        beta,
        4
      ),

    `Cluster-robuster SE` =
      round(
        cluster_se,
        4
      ),

    `95%-KI` =
      paste0(
        "[",
        formatC(
          ci95_low,
          format = "f",
          digits = 4
        ),
        "; ",
        formatC(
          ci95_high,
          format = "f",
          digits = 4
        ),
        "]"
      ),

    `p-Wert` =
      format(
        p_value,
        scientific = TRUE,
        digits = 3
      ),

    `Effekt/Zelle` =
      paste0(
        formatC(
          effect_percent_per_cell,
          format = "f",
          digits = 2
        ),
        " %"
      )
  )


write_csv(
  beta_table,
  file.path(
    OUTPUT_DIR,
    "beta_values.csv"
  )
)


write.table(
  beta_table,
  file =
    file.path(
      OUTPUT_DIR,
      "beta_values_powerpoint.tsv"
    ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# ============================================================
# 8) Gleichungen für PowerPoint
# ============================================================

equation_lines <- c(

  "Hauptmodell:",
  "\\log(1+P_{it})=\\mu+\\alpha_i+\\gamma_t+\\beta C_{it}+\\varepsilon_{it}",
  "",
  "Residualdarstellung:",
  "r_{\\log(1+P)}=\\beta\\,r_C+\\varepsilon",
  "",
  "Umrechnung von Beta in Prozent:",
  "\\%\\Delta(1+P)=100\\cdot(e^\\beta-1)"
)


writeLines(
  equation_lines,
  con =
    file.path(
      OUTPUT_DIR,
      "equations_powerpoint.txt"
    )
)


# ============================================================
# 9) Plot 1: Silica
# ============================================================

p1 <- ggplot(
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
    linewidth = 0.45,
    colour = "grey78"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    colour = "grey78"
  ) +

  geom_point(
    alpha = 0.25,
    size = 1.5
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1.25
  ) +

  labs(
    title =
      "Silica: Zellzahl und detektierbare Partikel",

    x =
      "Relative Lebendzellzahl\n(nach Kontrolle von Zeit und Kammer)",

    y =
      "Relative log(1 + Partikelzahl)\n(nach Kontrolle von Zeit und Kammer)"
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "none"
  )


print(p1)

save_plot(
  p1,
  "01_silica_zellzahl_vs_partikel"
)


# ============================================================
# 10) Plot 2: Silica und PET
# ============================================================

residual_data <- bind_rows(
  fit_silica$residual_data,
  fit_pet$residual_data
)


p2 <- ggplot(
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
    linewidth = 0.45,
    colour = "grey78"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    colour = "grey78"
  ) +

  geom_point(
    alpha = 0.23,
    size = 1.35
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1.15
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
      "Zellzahl und detektierbare Partikel",

    x =
      "Relative Lebendzellzahl\n(nach Kontrolle von Zeit und Kammer)",

    y =
      "Relative log(1 + Partikelzahl)\n(nach Kontrolle von Zeit und Kammer)"
  ) +

  theme_presentation() +

  theme(
    legend.position =
      "none"
  )


print(p2)

save_plot(
  p2,
  "02_pet_silica_zellzahl_vs_partikel"
)


# ============================================================
# 11) Sensitivitätsadjustierung auf Startzellzahl
# ============================================================

beta_table_join <- coefficients %>%
  select(
    partikeltyp,
    beta
  )


df_adjusted <- df %>%
  left_join(
    beta_table_join,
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
      beta *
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
        partikelzahl,
        partikelzahl
      ),

    adjusted_relative_start =
      safe_relative_to_start(
        partikelzahl_adjusted,
        partikelzahl
      )

  ) %>%
  ungroup()


# ============================================================
# 12) Plot 3: Silica gemessen vs. adjustiert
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

    Gemessen =
      partikelzahl,

    `Auf Startzellzahl adjustiert` =
      partikelzahl_adjusted
  ) %>%
  pivot_longer(
    cols = c(
      Gemessen,
      `Auf Startzellzahl adjustiert`
    ),
    names_to =
      "curve",
    values_to =
      "value"
  )


silica_summary <-
  mean_sd_summary(
    silica_long,
    value
  )


p3 <- ggplot(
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
    alpha = 0.17,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.45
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

    x =
      "Zeit [h]",

    y =
      "Detektierte Partikelzahl",

    colour = NULL,
    fill = NULL
  ) +

  theme_presentation()


print(p3)

save_plot(
  p3,
  "03_silica_gemessen_vs_adjustiert"
)


# ============================================================
# 13) Plot 4: Silica relativ zum Startwert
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

    Gemessen =
      observed_relative_start,

    `Auf Startzellzahl adjustiert` =
      adjusted_relative_start
  ) %>%
  pivot_longer(
    cols = c(
      Gemessen,
      `Auf Startzellzahl adjustiert`
    ),
    names_to =
      "curve",
    values_to =
      "value"
  )


silica_relative_summary <-
  mean_sd_summary(
    silica_relative_long,
    value
  )


p4 <- ggplot(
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
    linewidth = 0.55,
    colour = "grey60"
  ) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.17,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.45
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

    x =
      "Zeit [h]",

    y =
      "Partikelzahl [% des Startwerts]",

    colour = NULL,
    fill = NULL
  ) +

  theme_presentation()


print(p4)

save_plot(
  p4,
  "04_silica_relativ_zum_startwert"
)


# ============================================================
# 14) Plot 5: Lebendzellzahl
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


p5 <- ggplot(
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
    linewidth = 1.45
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

    x =
      "Zeit [h]",

    y =
      "Lebende Zellen",

    colour = NULL,
    fill = NULL
  ) +

  theme_presentation()


print(p5)

save_plot(
  p5,
  "05_lebendzellzahl_verlauf"
)


# ============================================================
# 15) Abschluss
# ============================================================

message("")
message("Fertig.")

message(
  "Präsentationsdateien gespeichert in: ",
  normalizePath(
    OUTPUT_DIR,
    mustWork = FALSE
  )
)

message("")
message(
  "Beta-Tabelle: beta_values.csv / beta_values_powerpoint.tsv"
)

message(
  "PowerPoint-Gleichungen: equations_powerpoint.txt"
)
