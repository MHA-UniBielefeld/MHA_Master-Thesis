#!/usr/bin/env Rscript

# ============================================================
# 01_prepare_results_with_trackmate.R
#
# Zweck:
#   - bestehende results.csv mit TrackMate-Spotdaten verbinden
#   - TrackMate-Spots pro Series × Frame zählen
#   - alte Partikelzählung als partikelzahl_alt erhalten
#   - neue TrackMate-Zählung als partikelzahl verwenden
#
# Erwartete Dateien im selben Ordner:
#   results.csv
#   trackmate_spots.csv
#
# Optional:
#   Rscript 01_prepare_results_with_trackmate.R <ordner>
#
# Ausgabe:
#   results_trackmate.csv
#   trackmate_counts_from_spots.csv
# ============================================================


required <- c(
  "readr",
  "dplyr",
  "tidyr"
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
})


# ============================================================
# Pfade
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

input_dir <- if (length(args) >= 1) {
  args[1]
} else {
  "."
}

results_file <- file.path(
  input_dir,
  "results.csv"
)

spots_file <- file.path(
  input_dir,
  "trackmate_spots.csv"
)

output_file <- file.path(
  input_dir,
  "results_trackmate.csv"
)

counts_file <- file.path(
  input_dir,
  "trackmate_counts_from_spots.csv"
)


if (!file.exists(results_file)) {
  stop(
    "results.csv nicht gefunden: ",
    normalizePath(
      results_file,
      mustWork = FALSE
    )
  )
}

if (!file.exists(spots_file)) {
  stop(
    "trackmate_spots.csv nicht gefunden: ",
    normalizePath(
      spots_file,
      mustWork = FALSE
    )
  )
}


# ============================================================
# Daten einlesen
# ============================================================

results <- read_csv(
  results_file,
  show_col_types = FALSE
)

spots <- read_csv(
  spots_file,
  show_col_types = FALSE
)


# ============================================================
# Spalten prüfen
# ============================================================

required_results <- c(
  "series",
  "timepoint",
  "lebende_zellen",
  "tote_zellen"
)

missing_results <- setdiff(
  required_results,
  names(results)
)

if (length(missing_results) > 0) {
  stop(
    "In results.csv fehlen: ",
    paste(
      missing_results,
      collapse = ", "
    )
  )
}


required_spots <- c(
  "series",
  "frame",
  "spot_id"
)

missing_spots <- setdiff(
  required_spots,
  names(spots)
)

if (length(missing_spots) > 0) {
  stop(
    "In trackmate_spots.csv fehlen: ",
    paste(
      missing_spots,
      collapse = ", "
    )
  )
}


# ============================================================
# Datentypen vereinheitlichen
# ============================================================

results <- results %>%
  mutate(
    series = as.integer(series),
    timepoint = as.integer(timepoint)
  )


spots <- spots %>%
  mutate(
    series = as.integer(series),
    frame = as.integer(frame)
  )


# ============================================================
# Frame ↔ Timepoint-Ausrichtung automatisch bestimmen
#
# Das Batch-Skript schreibt Frames normalerweise 1-basiert.
# Falls results.csv aber 0-basiert ist, wird das erkannt.
# Getestet werden Offsets -1, 0, +1:
#
#   timepoint = frame + offset
# ============================================================

result_keys <- results %>%
  distinct(
    series,
    timepoint
  )


score_offset <- function(offset) {

  spot_keys <- spots %>%
    transmute(
      series,
      timepoint = frame + offset
    ) %>%
    distinct()

  inner_join(
    result_keys,
    spot_keys,
    by = c(
      "series",
      "timepoint"
    )
  ) %>%
    nrow()
}


offset_candidates <- c(
  -1L,
  0L,
  1L
)

offset_scores <- vapply(
  offset_candidates,
  score_offset,
  integer(1)
)

best_offset <- offset_candidates[
  which.max(offset_scores)
]


message(
  "Gewählter Frame→Timepoint-Offset: ",
  best_offset
)

message(
  "Übereinstimmende Series×Timepoint-Kombinationen: ",
  max(offset_scores),
  " / ",
  nrow(result_keys)
)


spots <- spots %>%
  mutate(
    timepoint =
      frame + best_offset
  )


# ============================================================
# TrackMate-Spots zählen
#
# distinct() verhindert versehentliche Doppelzählung,
# falls eine Spot-ID mehrfach in der CSV auftauchen sollte.
# ============================================================

trackmate_counts_raw <- spots %>%
  distinct(
    series,
    timepoint,
    spot_id,
    .keep_all = TRUE
  ) %>%
  group_by(
    series,
    timepoint
  ) %>%
  summarise(

    partikelzahl_trackmate =
      n(),

    trackmate_time_h =
      if ("time_h" %in% names(spots)) {
        median(
          time_h,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

    trackmate_threshold =
      if ("threshold_used" %in% names(spots)) {
        median(
          threshold_used,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

    trackmate_radius_um =
      if ("radius_um" %in% names(spots)) {
        median(
          radius_um,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

    trackmate_quality_median =
      if ("quality" %in% names(spots)) {
        median(
          quality,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

    .groups = "drop"
  )


# ============================================================
# Frames ohne Spot:
#
# Wenn eine Series grundsätzlich in TrackMate vorkommt,
# aber für einen einzelnen Frame keine Zeile vorhanden ist,
# bedeutet das: 0 detektierte Spots.
#
# Wenn eine komplette Series nie in trackmate_spots.csv
# vorkommt, wird NICHT automatisch 0 angenommen.
# ============================================================

series_present_in_trackmate <- unique(
  spots$series
)


trackmate_counts <- result_keys %>%
  left_join(
    trackmate_counts_raw,
    by = c(
      "series",
      "timepoint"
    )
  ) %>%
  mutate(

    partikelzahl_trackmate =
      if_else(
        series %in%
          series_present_in_trackmate &
          is.na(partikelzahl_trackmate),

        0L,

        as.integer(
          partikelzahl_trackmate
        )
      )
  )


# ============================================================
# Materialinformation ergänzen
#
# Falls results.csv bereits partikeltyp enthält, bleibt sie
# maßgeblich.
# ============================================================

if ("partikeltyp" %in% names(results)) {

  results <- results %>%
    mutate(
      partikeltyp =
        factor(
          partikeltyp,
          levels = c(
            "Silica",
            "PET"
          )
        )
    )

} else {

  results <- results %>%
    mutate(
      partikeltyp =
        if_else(
          series <= 63,
          "Silica",
          "PET"
        ),
      partikeltyp =
        factor(
          partikeltyp,
          levels = c(
            "Silica",
            "PET"
          )
        )
    )
}


# ============================================================
# Alte Partikelzahl erhalten und TrackMate als neue
# partikelzahl einsetzen
# ============================================================

if ("partikelzahl" %in% names(results)) {

  if (!"partikelzahl_alt" %in% names(results)) {

    results <- results %>%
      rename(
        partikelzahl_alt =
          partikelzahl
      )
  }

}


results_trackmate <- results %>%
  left_join(
    trackmate_counts,
    by = c(
      "series",
      "timepoint"
    )
  ) %>%
  mutate(

    partikelzahl =
      as.numeric(
        partikelzahl_trackmate
      )
  )


# ============================================================
# QC
# ============================================================

n_missing_tm <- sum(
  is.na(
    results_trackmate$
      partikelzahl_trackmate
  )
)


if (n_missing_tm > 0) {

  missing_series <- results_trackmate %>%
    filter(
      is.na(
        partikelzahl_trackmate
      )
    ) %>%
    distinct(series) %>%
    pull(series)

  warning(
    n_missing_tm,
    " Series×Timepoint-Kombinationen haben keine ",
    "TrackMate-Zahl. Betroffene Series: ",
    paste(
      missing_series,
      collapse = ", "
    ),
    ". Komplette fehlende Series wurden bewusst NICHT als 0 behandelt."
  )
}


duplicate_check <- results_trackmate %>%
  count(
    series,
    timepoint
  ) %>%
  filter(
    n > 1
  )

if (nrow(duplicate_check) > 0) {
  stop(
    "Nach dem Join gibt es doppelte Series×Timepoint-Kombinationen."
  )
}


# ============================================================
# Speichern
# ============================================================

write_csv(
  trackmate_counts,
  counts_file
)

write_csv(
  results_trackmate,
  output_file
)


message("")
message("Fertig.")
message(
  "TrackMate-Counts: ",
  normalizePath(
    counts_file,
    mustWork = FALSE
  )
)

message(
  "Neue Gesamttabelle: ",
  normalizePath(
    output_file,
    mustWork = FALSE
  )
)

message("")
message(
  "partikelzahl = TrackMate-Spotzahl"
)

if ("partikelzahl_alt" %in% names(results_trackmate)) {
  message(
    "partikelzahl_alt = bisherige Fiji-Partikelzählung"
  )
}
