library("tidyverse")
library("rstudioapi")
library("RColorBrewer")

# Arbeitsverzeichnis setzen
current_path <- rstudioapi::getActiveDocumentContext()$path 
setwd(dirname(current_path))

# Regressionsmodell für EG
df <- data.frame(conc = c(2,1,0.5,0.25,0.125),
                 area = c(52624, 24503,12382, 5918, 3232))
EGfit <- lm(conc ~ area, data=df)

# Bedingungen
condition <- c(
  "WT +Glc", "WT -Glc", "WT 1% EG", "WT 0,5% EG",
  "EC +Glc +Dox", "EC -Glc +Dox", "EC 0,5% EG +Dox", "EC 1% EG +Dox",
  "EC 1% EG -Dox"
)

# Standardfläche für Glc
GlcStd <- 82907  # entspricht 20 g/L

# Daten einlesen
raw_data <- read_csv("EC_Endpoint.txt", col_names = FALSE)
colnames(raw_data) <- c("ID", "Glc_area", "EG_area")

# Konzentrationen berechnen
data_conc <- raw_data %>%
  mutate(
    Glc_conc = Glc_area / GlcStd * 20,
    EG_conc = predict(EGfit, newdata = data.frame(area = EG_area))
  )

# Bedingungen und Replikate zuordnen
replicate_labels <- rep(c("Rep1", "Rep2"), times = length(condition))
data_conc$condition <- rep(condition, each = 2)
data_conc$condition <- factor(data_conc$condition, levels = condition)
data_conc$replicate <- replicate_labels

# Gruppierung (WT vs EC) zur Farbzuweisung
data_conc <- data_conc %>%
  mutate(group = ifelse(str_starts(condition, "WT"), "WT", "EC"))

# Farben definieren (Dark2)
dark2_colors <- brewer.pal(8, "Dark2")
group_colors <- c("WT" = dark2_colors[1], "EC" = dark2_colors[2])

# Mittelwerte berechnen für Plot
data_summary <- data_conc %>%
  group_by(condition, group) %>%
  summarise(
    Glc_mean = mean(Glc_conc),
    EG_mean = mean(EG_conc),
    .groups = "drop"
  )

# ---- Plot für Glc ----
ggplot(data_conc, aes(x = condition, y = Glc_conc)) +
  geom_col(
    data = data_summary,
    aes(x = condition, y = Glc_mean, fill = group),
    alpha = 0.6
  ) +
  geom_point(aes(color = group), size = 3) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(title = "Glc Konzentration", y = "g/L", x = "", fill = "Gruppe", color = "Gruppe") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---- Plot für EG ----
ggplot(data_conc, aes(x = condition, y = EG_conc)) +
  geom_col(
    data = data_summary,
    aes(x = condition, y = EG_mean, fill = group),
    alpha = 0.6
  ) +
  geom_point(aes(color = group), size = 3) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(title = "EG Konzentration", y = "% (v/v)", x = "", fill = "Gruppe", color = "Gruppe") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
