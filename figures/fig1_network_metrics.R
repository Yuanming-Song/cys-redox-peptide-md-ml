#!/usr/bin/env Rscript
# Figure 1: network metrics of monomer and dimer aggregates, each the mean over the final 50% of frames.
# Input: data/network/additional_states_last50/additional_states_last50_combined.csv.   Rscript figures/fig1_network_metrics.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# Final-50% version of additional_states_distributions_acs_doublecol.R: each metric is the mean over frames
# floor(n/2)+1..n, so communities, core max-k and the core-periphery flag (fraction of frames) are continuous and
# drawn as densities like the other metrics. Also writes the paired-delta summary used in the text.
report_dir <- file.path(REPO, "data/network/additional_states_last50")
out_dir <- file.path(REPO, "figures/out")
data <- read_csv(file.path(report_dir, 'additional_states_last50_combined.csv'), show_col_types = FALSE)
cat('rows', nrow(data), 'sequences', n_distinct(data$sequence), '\n')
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


# ACS double-column sizing
width_in <- 6.5
height_in <- 5.4
dpi <- 600

png_file <- file.path(out_dir, 'fig1_network_metrics.png')
ragg::agg_png(png_file, width = width_in * dpi, height = height_in * dpi, res = dpi, pointsize = 8)
par(mfrow = c(4, 4), mar = c(2.6, 1.9, 1.3, 0.5), oma = c(0.2, 1.2, 0.2, 0.2))
par(cex = 1, cex.lab = 1, cex.axis = 0.85, cex.main = 1)
par(mgp = c(1.45, 0.4, 0), tcl = -0.25, las = 1, bty = "l")   # axes only, no box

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
    plot(dm, main = '', xlab = 'communities (≥ 3)', ylab = '', col = '#3B6EA8', lwd = 1.2, ylim = ylim, xlim = xr)
    rug(v_m, col = '#3B6EA8', ticksize = 0.02)
    rug(v_d, col = '#B04A4A', ticksize = 0.02)
  } else {
    xr <- range(c(v_m, v_d), na.rm = TRUE)
    xlab_raw <- switch(m, assortativity = 'Assortativity', core_frac = 'Core Fraction', core_max_k = 'Core Max-K',
                       state4_core_periphery = 'core–periphery', m)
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
                         n_communities = 'Δ communities',
                         state4_core_periphery = 'Δ core–periphery', paste('Δ', m))
    plot(ddel, main = '', xlab = xlab_delta, ylab = '', col = '#2E7D32', lwd = 1.2, xlim = xr_d)
  }
  add_panel_label(panel_idx); panel_idx <- panel_idx + 1L
}

mtext('density', side = 2, outer = TRUE, line = 0.2, cex = 1.0, las = 0)

dev.off()
cat('WROTE', png_file, '\\n')
