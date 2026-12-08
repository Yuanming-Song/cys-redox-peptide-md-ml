# Shared settings for figures drawn at final printed size (achemso manuscript, text width 6.5 in).
# Draw at the printed size and insert with width=\linewidth, so 7 pt here is 7 pt on paper.
# save_pub() writes PNG (600 dpi, ragg) and PDF (cairo) to figures/out/.
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
TEXTW <- 6.5
theme_pub <- function(base = 7) theme_classic(base_size = base, base_family = "sans") +
  theme(axis.text = element_text(size = base - 1, colour = "grey15"), axis.title = element_text(size = base),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(size = base, face = "bold"),
        legend.text = element_text(size = base - 1), legend.title = element_text(size = base - 1),
        legend.key.size = unit(8, "pt"), plot.title = element_text(size = base, face = "bold", hjust = 0.5),
        plot.margin = margin(2, 3, 2, 3), plot.tag = element_text(size = 8, face = "bold"))
FIG_OUT <- file.path(REPO, "figures/out"); dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
save_pub <- function(p, file, w, h) {
  file <- file.path(FIG_OUT, file)
  ggsave(paste0(file, ".png"), p, width = w, height = h, units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
  ggsave(paste0(file, ".pdf"), p, width = w, height = h, units = "in", device = grDevices::cairo_pdf, bg = "white")
}
