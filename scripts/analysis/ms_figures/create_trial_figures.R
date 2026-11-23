# User-requested comparison variants; preserve the primary figures.
args <- commandArgs(FALSE)
script_dir <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value = TRUE))))
source(file.path(script_dir, 'create_thesis_figures.R'))

cols <- grep('^datafile:.*:area$', names(f), value = TRUE)
samples <- sub(':area$', '', sub('^datafile:', '', cols))
trial <- do.call(rbind, lapply(c(77L, 88L), function(i) {
  data.frame(id = i, sample = samples, group = substr(samples, 1, 1),
    day = as.integer(sub('^[BHP]_([0-9]+)_.*$', '\\1', samples)),
    area = as.numeric(unlist(f[f$id == i, cols], use.names = FALSE)))
}))
summarise_cells <- function(d) {
  do.call(rbind, lapply(split(d, interaction(d$id, d$group, d$day, drop = TRUE)),
    function(x) data.frame(id = x$id[1], group = x$group[1], day = x$day[1],
      n = sum(is.finite(x$area)), mean = mean(x$area, na.rm = TRUE),
      sd = sd(x$area, na.rm = TRUE))))
}
t1 <- summarise_cells(trial)
write.csv(t1, file.path(out, 'figure_01_all_samples_values.csv'), row.names = FALSE)
stopifnot(all(t1$n[t1$group == 'B' & t1$day == 5] == 2))
t1$group <- c(B = 'BHET', H = 'HL5', P = 'PET')[t1$group]
t1$mean <- t1$mean/1e6; t1$sd <- t1$sd/1e6
q1 <- line_panel(t1[t1$id == 77, ], 'TPA candidate', expression('Peak area ('*10^6*')'), pal1)
q2 <- line_panel(t1[t1$id == 88, ], 'MHET candidate', expression('Peak area ('*10^6*')'), pal1)
save_figure((q1 | q2) + plot_layout(guides = 'collect') & theme(legend.position = 'top'),
  '01_exploratory_screening_all_samples', 7.2, 3.65)

# Sample-wide concentration-factor hypothesis: divide analyte/IS ratios by 2.
# IS was added after concentration, so its denominator is not halved.
base <- file.path(root, '..', 'ms_followup', '20260401', 'output')
mat <- read.csv(file.path(base, 'areas_IS_ratio.csv'), check.names = FALSE)
meta <- read.csv(file.path(base, 'sample_qc.csv'))
meta <- meta[meta$Medium %in% c('BHET', 'BW'), ]
trial3 <- do.call(rbind, lapply(c(996L, 949L), function(i) {
  vals <- as.numeric(unlist(mat[mat$id == i, meta$filename], use.names = FALSE))
  data.frame(id = i, sample = meta$filename, group = meta$Medium,
    day = meta$Timepoint, factor = ifelse(meta$filename == '48.raw', .5, 1),
    original_ratio = vals, area = vals * ifelse(meta$filename == '48.raw', .5, 1))
}))
write.csv(trial3, file.path(out, 'figure_03_sample48_half_individual_values.csv'), row.names = FALSE)
t3 <- summarise_cells(trial3)
write.csv(t3, file.path(out, 'figure_03_sample48_half_values.csv'), row.names = FALSE)
print(t3[t3$id == 949 & t3$group == 'BW' & t3$day == 3, ])
t3$group <- c(BHET = 'Cell-free', BW = 'Wild type')[t3$group]
q3 <- line_panel(t3[t3$id == 996, ], 'BHET formate candidate', 'Peak area / internal standard', pal3)
q4 <- line_panel(t3[t3$id == 949, ], 'MHET candidate', 'Peak area / internal standard', pal3)
save_figure((q3 | q4) + plot_layout(guides = 'collect') & theme(legend.position = 'top'),
  '03_BHET_time_course_sample48_half', 7.2, 3.65)

# User recalls half concentration for TA1: analyte/IS ratio times 2.
ebase <- file.path(root, '..', 'ms_followup', '20260427', 'output')
em <- read.csv(file.path(ebase, 'areas_IS_ratio.csv'), check.names = FALSE)
esamples <- c('TA1.raw', 'TA2.raw', 'TA3.raw', 'TAWT1.raw', 'TAWT2.raw', 'TAWT3.raw')
ev <- as.numeric(unlist(em[em$id == 696, esamples], use.names = FALSE))
eindividual <- data.frame(sample = esamples, group = rep(c('TA', 'TAWT'), each = 3),
  original_ratio = ev, factor = c(2, 1, 1, 1, 1, 1), area = ev * c(2, 1, 1, 1, 1, 1))
write.csv(eindividual, file.path(out, 'figure_02_TA1_double_individual_values.csv'), row.names = FALSE)
eplot <- do.call(rbind, lapply(split(eindividual, eindividual$group), function(x)
  data.frame(group = x$group[1], n = nrow(x), mean = mean(x$area), sd = sd(x$area))))
write.csv(eplot, file.path(out, 'figure_02_TA1_double_values.csv'), row.names = FALSE)
eplot$condition <- factor(eplot$group, levels = c('TA', 'TAWT'), labels = c('Cell-free', 'Wild type'))
save_figure(p3 %+% eplot, '02_TA_endpoint_TA1_double', 3.7, 3.65)
print(eplot)
