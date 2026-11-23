#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

# ==========================================
# Eingabe / Ausgabe
# ==========================================
args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1) args[1] else "counts.long.csv"
output_dir <- if (length(args) >= 2) args[2] else "plots"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ==========================================
# globale Darstellungsoptionen
# ==========================================
base_font_size <- 16
legend_breaks  <- c("PET", "WT+PET")
legend_labels  <- expression("PET", "PET + " * italic("D. discoideum"))

# ==========================================
# Daten einlesen
# ==========================================
df <- fread(input_file) |> as.data.frame()
names(df) <- trimws(names(df))

required_cols <- c("series", "group", "t_index", "t_hours", "count")
missing_cols <- setdiff(required_cols, names(df))

if (length(missing_cols) > 0) {
  stop(
    "Folgende benötigte Spalten fehlen: ",
    paste(missing_cols, collapse = ", ")
  )
}

df <- df |>
  mutate(
    series  = as.integer(series),
    group   = as.character(group),
    t_index = as.integer(t_index),
    t_hours = as.numeric(t_hours),
    count   = as.numeric(count)
  )

# ==========================================
# Importkorrektur fuer counts.long.csv vom 11.11.2026:
# "WT + PET" im Originaldatensatz -> "WT+PET" fuer Label/Statistik.
# Quelle bleibt unveraendert; alle weiteren Ausschlussregeln wie im Original.
# ==========================================
df$group <- gsub("\\s*\\+\\s*", "+", trimws(df$group))
if (!setequal(unique(df$group), c("PET", "WT+PET"))) {
  stop("Unerwartete Gruppennamen nach Import: ", paste(unique(df$group), collapse=", "))
}

# ==========================================
# Gruppenreihenfolge festlegen
# ==========================================
preferred_group_order <- c("PET", "WT+PET")
group_levels <- c(
  preferred_group_order[preferred_group_order %in% unique(df$group)],
  setdiff(unique(df$group), preferred_group_order)
)

df <- df |>
  mutate(group = factor(group, levels = group_levels))

# ==========================================
# Zeitspalte robust in Stunden interpretieren
# Falls t_hours eigentlich Minuten enthält (z.B. 60, 120, 180 ...),
# wird automatisch in Stunden umgerechnet.
# ==========================================
is_multiple_of_60 <- function(x, tol = 1e-8) {
  x <- x[!is.na(x)]
  all(abs(x / 60 - round(x / 60)) < tol)
}

if (max(df$t_hours, na.rm = TRUE) > 100 && is_multiple_of_60(df$t_hours)) {
  df <- df |> mutate(time_h = t_hours / 60)
  message("Hinweis: 't_hours' wurde als Minuten interpretiert und nach Stunden umgerechnet.")
} else {
  df <- df |> mutate(time_h = t_hours)
  message("Hinweis: 't_hours' wurde direkt als Stunden verwendet.")
}

# Hilfsfunktion für numerisch robuste Zeitvergleiche
is_time <- function(x, value, tol = 1e-8) {
  abs(x - value) < tol
}

# ==========================================
# Korrektur für series 42 und 44
# erster Count wird durch den zweiten ersetzt
# ==========================================
df <- df |>
  arrange(series, t_index) |>
  group_by(series) |>
  mutate(
    count = if_else(
      series %in% c(42, 44) & row_number() == 1L & n() >= 2L,
      dplyr::nth(count, 2),
      count
    )
  ) |>
  ungroup()

# ==========================================
# Ausschlüsse / Notizen
# ==========================================
df <- df |>
  filter(time_h <= 48) |>
  filter(!(series == 54 & is_time(time_h, 6))) |>
  filter(!(series == 47 & is_time(time_h, 48))) |>
  filter(!(series == 46 & time_h >= 30)) |>
  filter(!(series == 44 & is_time(time_h, 42)))

comparison_excluded_series <- c(42, 54, 58, 60)
df_compare <- df |>
  filter(!series %in% comparison_excluded_series)

# ==========================================
# Kleine Ausgabe: wie viele Serien pro Gruppe?
# ==========================================
series_per_group <- df_compare |>
  distinct(series, group) |>
  count(group, name = "n_series")

message("Anzahl der Serien pro Gruppe (nach Filterung):")
for (i in seq_len(nrow(series_per_group))) {
  grp_out <- if (series_per_group$group[i] == "WT+PET") {
    "PET + D. discoideum"
  } else {
    as.character(series_per_group$group[i])
  }
  message("  ", grp_out, ": ", series_per_group$n_series[i])
}

# ==========================================
# Hilfsfunktion: Summary mit SD
# ==========================================
summarise_sd <- function(data, value_col) {
  data |>
    group_by(group, t_index, time_h) |>
    summarise(
      n    = sum(!is.na(.data[[value_col]])),
      mean = mean(.data[[value_col]], na.rm = TRUE),
      sd   = sd(.data[[value_col]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      sd = if_else(is.na(sd), 0, sd)
    )
}

# ==========================================
# Hilfsfunktion: p-Wert in Sternchen umwandeln
# ==========================================
p_to_stars <- function(p) {
  dplyr::case_when(
    is.na(p)    ~ "",
    p <= 1e-4   ~ "****",
    p <= 1e-3   ~ "***",
    p <= 1e-2   ~ "**",
    p <= 5e-2   ~ "*",
    TRUE        ~ ""
  )
}

# ==========================================
# Gemeinsames Theme
# ==========================================
theme_pub <- function() {
  theme_classic(base_size = base_font_size) +
    theme(
      plot.title   = element_text(face = "bold", size = base_font_size + 2),
      axis.title   = element_text(size = base_font_size + 1),
      axis.text    = element_text(size = base_font_size - 1),
      legend.title = element_text(size = base_font_size + 1),
      legend.text  = element_text(size = base_font_size),
      axis.text.x  = element_text(angle = 45, hjust = 1),
      legend.key.size = unit(0.9, "cm")
    )
}

# ==========================================
# 1) Counts mitteln
# ==========================================
count_summary <- summarise_sd(df_compare, "count")

time_levels <- count_summary |>
  arrange(time_h) |>
  distinct(time_h) |>
  pull(time_h)

count_summary <- count_summary |>
  mutate(time_h_f = factor(time_h, levels = time_levels))

p_count <- ggplot(count_summary, aes(x = time_h_f, y = mean, fill = group)) +
  geom_col(
    position = position_dodge(width = 0.9),
    width = 0.8,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_errorbar(
    aes(ymin = mean - sd, ymax = mean + sd),
    position = position_dodge(width = 0.9),
    width = 0.22,
    linewidth = 0.6
  ) +
  scale_fill_brewer(
    palette = "Dark2",
    breaks = legend_breaks,
    labels = legend_labels
  ) +
  labs(
    title = "Partikelzahl über die Zeit",
    x = "Zeit [h]",
    y = "Partikelzahl (Mittelwert ± SD)",
    fill = "Gruppe"
  ) +
  theme_pub()

ggsave(
  filename = file.path(output_dir, "mean_counts_dark2.png"),
  plot = p_count,
  width = 11,
  height = 6.5,
  dpi = 600
)

# optional zusätzlich als PDF
ggsave(
  filename = file.path(output_dir, "mean_counts_dark2.pdf"),
  plot = p_count,
  width = 11,
  height = 6.5,
  device = cairo_pdf
)

# ==========================================
# 2) Fold Change je Serie zum ersten Bild
# ==========================================
df_fc <- df_compare |>
  arrange(series, t_index) |>
  group_by(series) |>
  mutate(
    baseline = first(count),
    fold_change = if_else(!is.na(baseline) & baseline != 0, count / baseline, NA_real_),
    log2_fold_change = if_else(!is.na(fold_change) & fold_change > 0, log2(fold_change), NA_real_)
  ) |>
  ungroup()

fc_summary <- summarise_sd(df_fc, "fold_change") |>
  mutate(time_h_f = factor(time_h, levels = time_levels))

# ==========================================
# Signifikanztests pro Zeitpunkt zwischen den Gruppen
# Test auf log2(Fold Change), zweiseitiger Welch-t-Test
# Anschließend BH/FDR-Korrektur
# ==========================================
fc_tests <- df_fc |>
  filter(!is.na(log2_fold_change), !is.na(group), !is.na(time_h)) |>
  group_by(time_h) |>
  group_modify(~{
    d <- .x
    
    group_counts <- d |>
      count(group, name = "n")
    
    if (nrow(group_counts) != 2 || any(group_counts$n < 2)) {
      return(data.frame(
        p_value = NA_real_,
        n_total = nrow(d)
      ))
    }
    
    p_val <- tryCatch(
      t.test(log2_fold_change ~ group, data = d, var.equal = FALSE)$p.value,
      error = function(e) NA_real_
    )
    
    data.frame(
      p_value = p_val,
      n_total = nrow(d)
    )
  }) |>
  ungroup() |>
  arrange(time_h) |>
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    signif_label = p_to_stars(p_adj)
  )

# ==========================================
# Positionen für Signifikanzklammern
# ==========================================
fc_sig <- fc_summary |>
  group_by(time_h, time_h_f) |>
  summarise(
    y_base = max(mean + sd, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(fc_tests, by = "time_h") |>
  filter(signif_label != "")

if (nrow(fc_sig) > 0) {
  global_y_max <- max(fc_summary$mean + fc_summary$sd, na.rm = TRUE)
  if (!is.finite(global_y_max) || global_y_max <= 0) {
    global_y_max <- max(fc_summary$mean, na.rm = TRUE)
  }
  if (!is.finite(global_y_max) || global_y_max <= 0) {
    global_y_max <- 1
  }
  
  bracket_offset <- 0.07 * global_y_max
  bracket_height <- 0.03 * global_y_max
  text_offset    <- 0.02 * global_y_max
  
  fc_sig <- fc_sig |>
    mutate(
      x       = as.numeric(time_h_f),
      x_left  = x - 0.22,
      x_right = x + 0.22,
      y       = y_base + bracket_offset,
      y_top   = y + bracket_height,
      y_text  = y_top + text_offset
    )
}

# ==========================================
# Fold-Change-Plot
# ==========================================
p_fc <- ggplot(fc_summary, aes(x = time_h_f, y = mean, fill = group)) +
  geom_col(
    position = position_dodge(width = 0.9),
    width = 0.8,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_errorbar(
    aes(ymin = mean - sd, ymax = mean + sd),
    position = position_dodge(width = 0.9),
    width = 0.22,
    linewidth = 0.6
  ) +
  scale_fill_brewer(
    palette = "Dark2",
    breaks = legend_breaks,
    labels = legend_labels
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    title = "Relative Änderung der Partikelzahl zur ersten Aufnahme",
    x = "Zeit [h]",
    y = "Relative Änderung",
    fill = "Gruppe"
  ) +
  theme_pub()

if (exists("fc_sig") && nrow(fc_sig) > 0) {
  p_fc <- p_fc +
    geom_segment(
      data = fc_sig,
      aes(x = x_left, xend = x_left, y = y, yend = y_top),
      inherit.aes = FALSE,
      linewidth = 0.6
    ) +
    geom_segment(
      data = fc_sig,
      aes(x = x_right, xend = x_right, y = y, yend = y_top),
      inherit.aes = FALSE,
      linewidth = 0.6
    ) +
    geom_segment(
      data = fc_sig,
      aes(x = x_left, xend = x_right, y = y_top, yend = y_top),
      inherit.aes = FALSE,
      linewidth = 0.6
    ) +
    geom_text(
      data = fc_sig,
      aes(x = x, y = y_text, label = signif_label),
      inherit.aes = FALSE,
      vjust = 0,
      size = 6
    )
}

ggsave(
  filename = file.path(output_dir, "fold_change_dark2.png"),
  plot = p_fc,
  width = 11,
  height = 6.5,
  dpi = 600
)

# optional zusätzlich als PDF
ggsave(
  filename = file.path(output_dir, "fold_change_dark2.pdf"),
  plot = p_fc,
  width = 11,
  height = 6.5,
  device = cairo_pdf
)

# ==========================================
# Tabellen speichern
# ==========================================
write.csv(
  count_summary,
  file = file.path(output_dir, "mean_counts_summary.csv"),
  row.names = FALSE
)

write.csv(
  fc_summary,
  file = file.path(output_dir, "fold_change_summary.csv"),
  row.names = FALSE
)

write.csv(
  fc_tests,
  file = file.path(output_dir, "fold_change_significance.csv"),
  row.names = FALSE
)

# ==========================================
# 3) Für jede Series: Count über die Zeit als Balkendiagramm
# Nur anzeigen, nicht speichern
# ==========================================
series_list <- df |>
  arrange(group, series, t_index) |>
  distinct(series) |>
  pull(series)

for (s in series_list) {
  df_s <- df |>
    filter(series == s) |>
    arrange(t_index) |>
    mutate(time_h_f = factor(time_h, levels = sort(unique(time_h))))
  
  grp <- unique(as.character(df_s$group))
  grp_label <- if (length(grp) > 0) {
    ifelse(grp == "WT+PET", "PET + D. discoideum", grp)
  } else {
    ""
  }
  
  p_series <- ggplot(df_s, aes(x = time_h_f, y = count, fill = group)) +
    geom_col(width = 0.8, colour = "black", linewidth = 0.6, show.legend = FALSE) +
    scale_fill_brewer(
      palette = "Dark2",
      breaks = legend_breaks,
      labels = legend_labels,
      drop = FALSE
    ) +
    labs(
      title = paste("Series", s, "-", paste(grp_label, collapse = ", ")),
      x = "Zeit [h]",
      y = "Partikelzahl"
    ) +
    theme_pub()
  
  print(p_series)
}

message("Fertig. Ergebnisse gespeichert in: ", normalizePath(output_dir))