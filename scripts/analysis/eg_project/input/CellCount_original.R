  library("tidyverse")
  library("rstudioapi")
  
  current_path = rstudioapi::getActiveDocumentContext()$path 
  setwd(dirname(current_path ))
  
  df <- data.frame(conc = c(2,1,0.5,0.25,0.125),
                   area = c(52624, 24503,12382, 5918, 3232))
  EGfit <- lm(conc ~ area, data=df)
  dataHPLC <- read.csv("EC_combined.txt", header=FALSE, stringsAsFactors=FALSE, fileEncoding="latin1")
  time_points <- c(24, 48, 72, 96, 120)
  groups <- 1:18
  
  # 2. Erstelle das EG-Zuordnungs-DataFrame mit der richtigen Reihenfolge
  eg_df <- expand.grid(
    Time = time_points,
    Group = groups
  ) %>%
    arrange(Time, Group)  # zuerst nach Zeit, dann nach Gruppe
  
  # 3. EG-Werte aus Vorhersage zuweisen
  EG <- predict(EGfit, data.frame(area = dataHPLC[,3]))
  
  # Sicherstellen, dass Längen passen
  stopifnot(nrow(eg_df) == length(EG))
  
  eg_df$EG <- EG
  
  data <- read.csv("MHA_EC1.csv", header=TRUE, stringsAsFactors=FALSE, fileEncoding="latin1")
  
  data$Date <- sub(".*?(\\d{4}-\\d{2}-\\d{2}).*", "\\1", data$Name)
  data <- data %>%
    mutate(group_num = as.numeric(Group)) %>%
    filter(group_num %in% 1:18) %>%
    select(-group_num) %>%
    mutate(
      Date = as.Date(Date),
      min_date = min(Date, na.rm = TRUE),
      Time = as.numeric(Date - min_date) * 24 + 24
    ) %>%
    select(-min_date) %>%
    mutate(
      group_num = as.numeric(Group),
      condition_id = ceiling(group_num / 2),
      replicate = ifelse(group_num %% 2 == 1, 1, 2)
    ) %>%
    rename(
      CellCount = Counts...ml..Viable.cells.,
      Viability = X..Counts..Viable.cells.,
      Diameter = Mean.Diameter..Viable.cells.
    ) %>%
    mutate(
      Viability = str_remove(Viability, "%") %>% 
        as.numeric()
    )
  condition_labels <- tibble(
    condition_id = 1:9,
    condition = c(
      "WT +Glc",
      "WT -Glc",
      "WT 1% EG",
      "WT 0,5% EG",
      "EC +Glc +Dox",
      "EC -Glc +Dox",
      "EC 1% EG +Dox",
      "EC 1% EG -Dox",
      "EC 0,5% EG +Dox"
    )
  )
  
  data <- data %>%
    left_join(condition_labels, by = "condition_id")
  
  data$Group <- as.numeric(as.character(data$Group))
  data <- left_join(data, eg_df, by = c("Group", "Time"))
  create_Bar_graphs <- function(data, conditions_to_plot) {
    plot_data <- data %>%
      filter(condition %in% conditions_to_plot)
    
    mean_data <- plot_data %>%
      group_by(condition, Time) %>%
      summarise(mean_CellCount = mean(CellCount, na.rm = TRUE), .groups = "drop")
    
    p <- ggplot() +
      geom_col(
        data = mean_data,
        aes(x = Time, y = mean_CellCount, fill = condition),
        position = position_dodge(width = 11), width = 10, alpha = 0.6
      ) +
      geom_point(
        data = plot_data,
        aes(x = Time, y = CellCount, color = condition),
        position = position_dodge(width = 10), size = 3
      )  +
      labs(
        x = "Cultivation Time [h]",
        y = expression("Cell Count [mL"^{-1}*"]"),
        fill = "Bedingung",
        color = "Bedingung",
        title = NULL
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 12),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.line.x = element_blank()
      ) +
      scale_fill_brewer(palette = "Dark2")+
      scale_color_brewer(palette = "Dark2") +
      scale_x_continuous(
        breaks = c(24, 48, 72, 96, 120),
        labels = c("24", "48", "72", "96", "120")  # optional, falls du eigene Beschriftung willst
      )
    return(p)
  }
  
  create_Bar_graphs_EG <- function(data, conditions_to_plot) {
    plot_data <- data %>%
      filter(condition %in% conditions_to_plot)
    
    mean_data <- plot_data %>%
      group_by(condition, Time) %>%
      summarise(mean_EG = mean(EG, na.rm = TRUE), .groups = "drop")
    
    p <- ggplot() +
      geom_col(
        data = mean_data,
        aes(x = Time, y = mean_EG, fill = condition),
        position = position_dodge(width = 11), width = 10, alpha = 0.6
      ) +
      geom_point(
        data = plot_data,
        aes(x = Time, y = EG, color = condition),
        position = position_dodge(width = 10), size = 3
      )  +
      labs(
        x = "Cultivation Time [h]",
        y = expression("EG [mL"^{-1}*"]"),
        fill = "Bedingung",
        color = "Bedingung",
        title = NULL
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 12),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.line.x = element_blank()
      ) +
      scale_fill_brewer(palette = "Dark2")+
      scale_color_brewer(palette = "Dark2") +
      scale_x_continuous(
        breaks = c(24, 48, 72, 96, 120),
        labels = c("24", "48", "72", "96", "120")  # optional, falls du eigene Beschriftung willst
      )
    return(p)
  }
  
  create_Bar_graphsViability <- function(data, conditions_to_plot) {
    plot_data <- data %>%
      filter(condition %in% conditions_to_plot)
    
    mean_data <- plot_data %>%
      group_by(condition, Time) %>%
      summarise(mean_Viability = mean(Viability, na.rm = TRUE), .groups = "drop")
    
    p <- ggplot() +
      geom_col(
        data = mean_data,
        aes(x = Time, y = mean_Viability, fill = condition),
        position = position_dodge(width = 11), width = 10, alpha = 0.6
      ) +
      geom_point(
        data = plot_data,
        aes(x = Time, y = Viability, color = condition),
        position = position_dodge(width = 10), size = 3
      ) +
      labs(
        x = "Cultivation Time [h]",
        y = expression("Viability [%]"),
        fill = "Bedingung",
        color = "Bedingung",
        title = NULL
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 12),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.line.x = element_blank()
      ) +
      scale_fill_brewer(palette = "Dark2")+
      scale_color_brewer(palette = "Dark2") +
      scale_x_continuous(
        breaks = c(24, 48, 72, 96, 120),
        labels = c("24", "48", "72", "96", "120")  # optional, falls du eigene Beschriftung willst
      )
    return(p)
  }
  
  conditions_to_plot <- c("WT +Glc", "WT -Glc", "WT 1% EG", "WT 0,5% EG") 
  pWT <- create_Bar_graphs(data, conditions_to_plot)
  pWTV <- create_Bar_graphsViability(data, conditions_to_plot)
  pWT_EG <- create_Bar_graphs_EG(data, conditions_to_plot)
  pdf("pWT.pdf")
  print(pWT)
  dev.off()
  pdf("pWTV.pdf")
  print(pWTV)
  dev.off()
  pdf("pWT_EG.pdf")
  print(pWT_EG)
  dev.off()
  
  
  conditions_to_plot <- c("EC +Glc +Dox", "EC -Glc +Dox", "EC 1% EG +Dox", "EC 1% EG -Dox", "EC 0,5% EG +Dox") 
  pEC <- create_Bar_graphs(data, conditions_to_plot)
  pECV <- create_Bar_graphsViability(data, conditions_to_plot)
  pdf("pEC")
  print(pEC)
  dev.off()
  pdf("pECV")
  print(pECV)
  dev.off()