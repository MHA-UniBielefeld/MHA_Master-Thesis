# Run with Rscript; paths are relative to this script, not the working directory.
# Base R only. Raw peak areas: no internal standard in this experiment.
args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep('^--file=', args, value = TRUE)
if (length(script_arg) != 1L) stop('Please run this file using Rscript.')
root <- dirname(normalizePath(sub('^--file=', '', script_arg)))
out <- file.path(root, 'output_R')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
input <- file.path(root, 'input', 'mzwizard_PKS13_neg_full_feature_table.csv')
features <- read.csv(input, check.names = FALSE, stringsAsFactors = FALSE)
exclusions <- c('B_4_1.raw', 'B_5_1.raw')
area_cols <- grep('^datafile:.*:area$', names(features), value = TRUE)
samples <- sub(':area$', '', sub('^datafile:', '', area_cols))
stopifnot(length(samples) == 53L, all(exclusions %in% samples))
targets <- c('TPA candidate' = 77L, 'MHET candidate' = 88L)
records <- lapply(seq_along(targets), function(k) {
  f <- features[features$id == targets[k], , drop = FALSE]
  stopifnot(nrow(f) == 1L)
  state_cols <- paste0('datafile:', samples, ':feature_state')
  data.frame(id = targets[k], candidate = names(targets)[k], mz = f$mz,
    sample = samples, group = substr(samples, 1, 1),
    day = as.integer(sub('^[BHP]_([0-9]+)_.*$', '\\1', samples)),
    area = as.numeric(unlist(f[area_cols], use.names = FALSE)),
    state = as.character(unlist(f[state_cols], use.names = FALSE)),
    excluded = samples %in% exclusions, stringsAsFactors = FALSE)
})
all_data <- do.call(rbind, records)
primary <- all_data[!all_data$excluded, ]
summaries <- list()
for (scenario in c('included', 'excluded')) {
  z <- if (scenario == 'included') all_data else primary
  cells <- split(z, interaction(z$id, z$group, z$day, drop = TRUE))
  summaries[[scenario]] <- do.call(rbind, lapply(cells, function(x) {
    v <- x$area[is.finite(x$area)]
    data.frame(scenario = scenario, id = x$id[1], group = x$group[1],
      day = x$day[1], n_samples = nrow(x), n_observed = length(v),
      n_detected = sum(x$state == 'DETECTED', na.rm = TRUE),
      mean = if (length(v)) mean(v) else NA_real_,
      median = if (length(v)) median(v) else NA_real_,
      sd = if (length(v) > 1L) sd(v) else NA_real_)
  }))
}
summary <- do.call(rbind, summaries)
write.csv(all_data, file.path(out, 'target_sample_values.csv'), row.names = FALSE)
write.csv(summary, file.path(out, 'target_summaries_both_scenarios.csv'), row.names = FALSE)
write.csv(data.frame(sample = exclusions,
  reason = 'User-approved exclusion, 2026-11-04; technical cause unconfirmed'),
  file.path(out, 'exclusions.csv'), row.names = FALSE)

draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.8, 3.3, 1), oma = c(3, 0, 1, 0))
  colors <- c(B = '#BE493C', H = '#40804C', P = '#286AB1')
  for (id in targets) {
    z <- primary[primary$id == id, ]
    good <- is.finite(z$area) & z$area > 0
    plot(NA, xlim = c(-0.2, 5.2), ylim = range(z$area[good]), log = 'y',
      xlab = 'Day', ylab = 'Raw peak area (log scale)', xaxt = 'n',
      main = sprintf('%s\nm/z %.5f', z$candidate[1], z$mz[1]))
    axis(1, at = 0:5)
    for (g in names(colors)) {
      v <- z[z$group == g & is.finite(z$area) & z$area > 0, ]
      r <- as.integer(sub('.*_([0-9]+)\\.raw$', '\\1', v$sample))
      points(v$day + (r - 2) * 0.045, v$area,
        col = colors[g], pch = ifelse(v$state == 'DETECTED', 16, 1))
      s <- summary[summary$scenario == 'excluded' & summary$id == id & summary$group == g, ]
      s <- s[order(s$day), ]
      lines(s$day, s$median, col = colors[g], lwd = 1.5)
    }
    legend('topright', c('BHET', 'HL5', 'PET'), col = colors, lty = 1, bty = 'n', cex = .8)
  }
  mtext('Primary analysis excludes B_4_1 and B_5_1; BHET n=2 on day 4, n=1 on day 5.',
    outer = TRUE, side = 1, line = .8, cex = .8)
  mtext('Filled: DETECTED; open: ESTIMATED. Lines: group medians, not fitted kinetics.',
    outer = TRUE, side = 1, line = 2, cex = .8)
}
png(file.path(out, 'first_experiment_targets.png'), width = 1800, height = 950, res = 160)
draw(); dev.off()
svg(file.path(out, 'first_experiment_targets.svg'), width = 11.25, height = 5.94)
draw(); dev.off()
capture.output(sessionInfo(), file = file.path(out, 'sessionInfo.txt'))
stopifnot(nrow(primary) == 102L,
  all(summary$n_samples[summary$scenario == 'excluded' & summary$group == 'B' & summary$day == 5] == 1L))
cat('Completed: two candidates, 51 retained samples, both exclusion scenarios, PNG and SVG.\n')
