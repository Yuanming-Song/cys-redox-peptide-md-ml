#!/usr/bin/env Rscript
# Merge final-50% topology fractions, plot and summarize.
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr) })
root <- REPO
out_dir <- file.path(REPO, 'data/network/topology_last50'); plot_dir <- file.path(REPO, 'figures/out/topology_last50')
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(file.path(out_dir, 'chunks'), pattern = '^topology_last50_.*\\.csv$', full.names = TRUE)
df <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))
write_csv(df, file.path(out_dir, 'topology_fractions_last50.csv'))
cat('files', length(files), ' sequences', n_distinct(df$sequence), ' rows', nrow(df), '\n')
print(table(df$n_frames, df$state))

p1 <- ggplot(df, aes(x = topology, y = fraction, fill = state)) +
  geom_boxplot(outlier.alpha = 0.2, position = position_dodge(width = 0.8)) +
  labs(title = 'Topology Fraction Distributions', x = 'Topology', y = 'Fraction of nodes') +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(plot_dir, 'topology_fraction_boxplots.png'), p1, width = 10, height = 5, dpi = 300)

sink(file.path(out_dir, 'topology_last50_summary.txt'), split = TRUE)
cat('Final 50% of each trajectory (frames floor(n/2)+1..n); fraction = mean over frames of fraction of 300 nodes\n\n')
cat('Per state x topology: median, mean, q95, max of per-sequence fraction; % sequences with fraction < 0.01\n')
print(df %>% group_by(state, topology) %>% summarize(median = median(fraction), mean = mean(fraction),
  q95 = quantile(fraction, .95), max = max(fraction), pct_lt_1pct = 100 * mean(fraction < 0.01), .groups = 'drop'), n = 20)
cat('\n% sequences with every topology < 1% of nodes, by state\n')
print(df %>% group_by(state, sequence) %>% summarize(all_lt = all(fraction < 0.01), .groups = 'drop') %>%
  group_by(state) %>% summarize(n = n(), pct_all_lt_1pct = 100 * mean(all_lt)))
sink()
