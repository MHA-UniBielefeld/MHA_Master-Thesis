# Reproducible thesis figure selection: arithmetic means and sample SD.
# All scientific processing choices stay in source/data, not on plot faces.
args <- commandArgs(FALSE)
root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value = TRUE))))
.libPaths(c(file.path(root, 'r_lib'), .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
out <- file.path(root, 'output'); dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 11, base_family = 'sans') + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = '#E9E9E9', linewidth = .3),
  axis.text = element_text(colour = '#383838'),
  axis.title = element_text(colour = '#282828'),
  axis.title.x = element_text(margin = margin(t = 9)),
  axis.title.y = element_text(margin = margin(r = 9)),
  plot.title = element_text(size = 12, face = 'bold', margin = margin(b = 10)),
  legend.title = element_blank(), legend.position = 'top',
  legend.text = element_text(size = 10), legend.key.width = grid::unit(18, 'pt'),
  plot.margin = margin(10, 12, 8, 8)))
dark2 <- c('#1B9E77', '#D95F02', '#7570B3')
save_figure <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, '.png')), p, width = w, height = h,
    units = 'in', dpi = 320, bg = 'white', type = 'cairo')
  ggsave(file.path(out, paste0(name, '.svg')), p, width = w, height = h,
    units = 'in', device = svglite::svglite, bg = 'white')
  ggsave(file.path(out, paste0(name, '.pdf')), p, width = w, height = h,
    units = 'in', device = cairo_pdf, bg = 'white')
}
line_panel <- function(d, title, ylab, pal) {
  d$group <- factor(d$group, levels = names(pal))
  ggplot(d, aes(day, mean, colour = group, group = group)) +
    geom_hline(yintercept = 0, colour = '#CBCBCB', linewidth = .3) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
      width = .10, linewidth = .48, alpha = .85, na.rm = TRUE) +
    geom_line(linewidth = .8) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_x_continuous(breaks = 0:5, expand = expansion(mult = c(.025, .035))) +
    scale_y_continuous(labels = scales::label_number(accuracy = NULL),
      expand = expansion(mult = c(.04, .09))) +
    labs(x = 'Day', y = ylab, title = title)
}

# First experiment: raw peak areas; no spiked internal standard.
f <- read.csv(file.path(root, '..', 'ms_pks13', 'input',
  'mzwizard_PKS13_neg_full_feature_table.csv'), check.names = FALSE)
cols <- grep('^datafile:.*:area$', names(f), value = TRUE)
sample_names <- sub(':area$', '', sub('^datafile:', '', cols))
use <- !sample_names %in% c('B_4_1.raw')
cols <- cols[use]; sample_names <- sample_names[use]
first <- do.call(rbind, lapply(c(77L, 88L), function(i) {
  v <- f[f$id == i, ]; stopifnot(nrow(v) == 1L)
  data.frame(id = i, sample = sample_names, group = substr(sample_names, 1, 1),
    day = as.integer(sub('^[BHP]_([0-9]+)_.*$', '\\1', sample_names)),
    area = as.numeric(unlist(v[cols], use.names = FALSE)))
}))
cells <- split(first, interaction(first$id, first$group, first$day, drop = TRUE))
s1 <- do.call(rbind, lapply(cells, function(d) data.frame(id = d$id[1],
  group = d$group[1], day = d$day[1], n = sum(is.finite(d$area)),
  mean = mean(d$area, na.rm = TRUE), sd = sd(d$area, na.rm = TRUE))))
write.csv(s1, file.path(out, 'figure_01_values.csv'), row.names = FALSE)
s1$mean <- s1$mean/1e6; s1$sd <- s1$sd/1e6
s1$group <- c(B = 'BHET', H = 'HL5', P = 'PET')[s1$group]
pal1 <- c(BHET = dark2[1], PET = dark2[2], HL5 = dark2[3])
p1 <- line_panel(s1[s1$id == 77, ], 'TPA candidate', expression('Peak area ('*10^6*')'), pal1)
p2 <- line_panel(s1[s1$id == 88, ], 'MHET candidate', expression('Peak area ('*10^6*')'), pal1)
fig1 <- (p1 | p2) + plot_layout(guides = 'collect') & theme(legend.position = 'top')
save_figure(fig1, '01_exploratory_screening', 7.2, 3.65)

# Five-day endpoint: original IS ratios, no unconfirmed concentration correction.
end <- read.csv(file.path(root, '..', 'ms_followup', '20260427', 'output', 'all_feature_summaries.csv'))
s2 <- end[end$id == 696 & end$scenario == 'IS_ratio' & end$group %in% c('TA', 'TAWT'), ]
write.csv(s2, file.path(out, 'figure_02_values.csv'), row.names = FALSE)
s2$condition <- factor(s2$group, levels = c('TA', 'TAWT'), labels = c('Cell-free', 'Wild type'))
p3 <- ggplot(s2, aes(condition, mean, fill = condition)) +
  geom_col(width = .48, show.legend = FALSE) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = .14,
    colour = '#333333', linewidth = .55) +
  scale_fill_manual(values = c('Cell-free' = dark2[3], 'Wild type' = dark2[1])) +
  scale_y_continuous(breaks = seq(0, .20, .02), labels = scales::label_number(accuracy = .01),
    limits = c(0, NA), expand = expansion(mult = c(0, .10))) +
  labs(x = NULL, y = 'Peak area / internal standard', title = 'TPA candidate') +
  theme(panel.grid.major.x = element_blank(), plot.margin = margin(12, 18, 10, 8))
save_figure(p3, '02_TA_endpoint', 3.7, 3.65)

# April time course: comparison with cell-free BHET, uncorrected IS ratios.
april <- read.csv(file.path(root, '..', 'ms_followup', '20260401', 'output', 'all_feature_summaries.csv'))
s3 <- april[april$id %in% c(996, 949) & april$scenario == 'IS_ratio' & april$group %in% c('BHET', 'BW'), ]
write.csv(s3, file.path(out, 'figure_03_values.csv'), row.names = FALSE)
s3$day <- s3$time
s3$group <- c(BHET = 'Cell-free', BW = 'Wild type')[s3$group]
pal3 <- c('Cell-free' = dark2[3], 'Wild type' = dark2[1])
p4 <- line_panel(s3[s3$id == 996, ], 'BHET formate candidate', 'Peak area / internal standard', pal3)
p5 <- line_panel(s3[s3$id == 949, ], 'MHET candidate', 'Peak area / internal standard', pal3)
fig3 <- (p4 | p5) + plot_layout(guides = 'collect') & theme(legend.position = 'top')
save_figure(fig3, '03_BHET_time_course', 7.2, 3.65)
stopifnot(nrow(s1) == 36L, nrow(s2) == 2L, nrow(s3) == 24L,
  all(s1$n[s1$group == 'BHET' & s1$day == 5] == 2L),
  all(is.finite(s1$sd[s1$group == 'BHET' & s1$day == 5])))
capture.output(sessionInfo(), file = file.path(out, 'sessionInfo.txt'))
cat('Saved 3 figures (PNG, SVG, PDF) with arithmetic means and sample SD.\n')
