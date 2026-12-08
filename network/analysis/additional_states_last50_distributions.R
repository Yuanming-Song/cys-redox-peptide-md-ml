#!/usr/bin/env Rscript
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# Final-50% version of additional_states_distributions_acs_doublecol.R: each metric is the mean over frames
# floor(n/2)+1..n, so communities, core max-k and the core-periphery flag (fraction of frames) are continuous and
# drawn as densities like the other metrics. Also writes the paired-delta summary used in the text.
report_dir <- file.path(REPO, "data/network/additional_states_last50")
out_dir <- file.path(REPO, "figures/out/additional_states_last50")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(file.path(report_dir, 'chunks'), pattern = '^additional_states_last50_.*\\.csv$', full.names = TRUE)
data <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))
write_csv(data, file.path(report_dir, 'additional_states_last50_combined.csv'))
cat('files', length(files), 'rows', nrow(data), 'sequences', n_distinct(data$sequence), '\n')
# communities counted only if >= 3 peptides (isolates and lone S-S pairs are not aggregates)
if ('n_communities_ge3' %in% names(data)) data$n_communities <- data$n_communities_ge3

metrics_cont <- c('assortativity', 'n_communities', 'core_max_k', 'core_frac', 'role_entropy', 'role_polarization')
metrics_flag <- c('state4_core_periphery')
metrics_plot <- c(metrics_cont, metrics_flag)

collapsed <- data %>%
  group_by(source_label, sequence, state) %>%
  summarize(across(all_of(c(metrics_cont, metrics_flag)), ~ mean(.x, na.rm = TRUE)), .groups = 'drop')

mon <- collapsed %>% filter(state == 'monomer') %>% select(source_label, sequence, all_of(c(metrics_cont, metrics_flag)))
dim <- collapsed %>% filter(state == 'dimer') %>% select(source_label, sequence, all_of(c(metrics_cont, metrics_flag)))
paired <- inner_join(mon, dim, by = c('source_label', 'sequence'), suffix = c('_mon', '_dim'))

if (nrow(paired) == 0) stop('No paired monomer/dimer rows found')

sink(file.path(report_dir, 'additional_states_last50_deltas.txt'), split = TRUE)
cat('Final 50% of each trajectory; paired deltas (dimer - monomer), communities >= 3; n =', nrow(paired), '\n')
for (m in c(metrics_cont, metrics_flag)) {
  a <- paired[[paste0(m, '_mon')]]; b <- paired[[paste0(m, '_dim')]]; d <- b - a
  cat(sprintf('%-22s median mon %.3f dim %.3f | delta median %+.3f mean %+.3f | frac delta<0 %.2f >0 %.2f\n', m,
              median(a, na.rm = TRUE), median(b, na.rm = TRUE), median(d, na.rm = TRUE), mean(d, na.rm = TRUE),
              mean(d < 0, na.rm = TRUE), mean(d > 0, na.rm = TRUE)))
}
sink()

# ACS double-column sizing
width_in <- 7.0
height_in <- 10.5
dpi <- 600

png_file <- file.path(out_dir, 'additional_states_metric_distributions_ACS_doublecol.png')
png(png_file, width = width_in * dpi, height = height_in * dpi, res = dpi)
par(mfrow = c(length(metrics_plot), 2), mar = c(3.2, 1.2, 1.8, 0.8), oma = c(0.8, 2.0, 0.4, 0.2))
par(cex = 0.9)
par(cex.lab = 1.1)
par(cex.axis = 1.0)
par(cex.main = 0.8)
par(mgp = c(2.0, 0.7, 0))

panel_labels <- letters[1:(length(metrics_plot) * 2)]
panel_idx <- 1L
add_panel_label <- function(idx) {
  mtext(sprintf("(%s)", panel_labels[idx]), side = 3, line = 0.1, adj = 0, font = 2, cex = 1.0)
}

for (m in metrics_plot) {
  v_m <- paired[[paste0(m, '_mon')]]
  v_d <- paired[[paste0(m, '_dim')]]
  delta <- v_d - v_m

  dm <- density(v_m, na.rm = TRUE)
  dd <- density(v_d, na.rm = TRUE)
  ylim <- range(0, dm$y, dd$y)
  if (m == 'role_entropy') {
    plot(dm, main = '', xlab = 'Role Entropy', ylab = '', col = '#3B6EA8', lwd = 1.2, ylim = ylim, xlim = c(0, 5))
  } else if (m == 'role_polarization') {
    plot(dm, main = '', xlab = 'Role Polarization', ylab = '', col = '#3B6EA8', lwd = 1.2, ylim = ylim, xlim = c(0, 1))
  } else if (m == 'n_communities') {
    xr <- range(c(v_m, v_d), na.rm = TRUE)
    plot(dm, main = '', xlab = 'Communities (≥ 3 Peptides)', ylab = '', col = '#3B6EA8', lwd = 1.2, ylim = ylim, xlim = xr)
    rug(v_m, col = '#3B6EA8', ticksize = 0.02)
    rug(v_d, col = '#B04A4A', ticksize = 0.02)
  } else {
    xr <- range(c(v_m, v_d), na.rm = TRUE)
    xlab_raw <- switch(m, assortativity = 'Assortativity', core_frac = 'Core Fraction', core_max_k = 'Core Max-K',
                       state4_core_periphery = 'Core–Periphery (Fraction of Frames)', m)
    plot(dm, main = '', xlab = xlab_raw, ylab = '', col = '#3B6EA8', lwd = 1.2, ylim = ylim, xlim = xr)
  }
  lines(dd, col = '#B04A4A', lwd = 1.2)
  if (m == 'assortativity') legend('topright', legend = c('mon', 'dim'), col = c('#3B6EA8', '#B04A4A'), lwd = 1.2, bty = 'n', cex = 0.8)
  add_panel_label(panel_idx); panel_idx <- panel_idx + 1L

  ddel <- density(delta, na.rm = TRUE)
  if (m == 'role_entropy') {
    plot(ddel, main = '', xlab = 'Δ Role Entropy', ylab = '', col = '#2E7D32', lwd = 1.2, xlim = c(-5, 5))
  } else if (m == 'role_polarization') {
    plot(ddel, main = '', xlab = 'Δ Role Polarization', ylab = '', col = '#2E7D32', lwd = 1.2, xlim = c(-1, 1))
  } else {
    xr_d <- range(delta, na.rm = TRUE)
    xlab_delta <- switch(m, assortativity = 'Δ Assortativity', core_frac = 'Δ Core Fraction', core_max_k = 'Δ Core Max-K',
                         n_communities = 'Δ Communities (≥ 3 Peptides)',
                         state4_core_periphery = 'Δ Core–Periphery (Fraction of Frames)', paste('Δ', m))
    plot(ddel, main = '', xlab = xlab_delta, ylab = '', col = '#2E7D32', lwd = 1.2, xlim = xr_d)
  }
  add_panel_label(panel_idx); panel_idx <- panel_idx + 1L
}

mtext('Density', side = 2, outer = TRUE, line = 0.6, cex = 1.0)

dev.off()
cat('WROTE', png_file, '\\n')
