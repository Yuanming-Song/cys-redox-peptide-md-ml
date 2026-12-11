# Figure 3: sufficient statistics vs aggregation propensity (AP) for all tripeptides (final frame), with four cases
# (CAS strong, CPL median, ASC weak, VVC reverse) colour-coded and shown as real-space networks.
# Network block: base graphics (figures/graphs/plot_realspace_tiers.R draw()) placed as a 600 dpi raster.
# Inputs: data/graphs/cases/, external/network/statistics/Tripeptide/tripeptide_network_stats_single_node.rda.   Rscript figures/fig3_stats_networks.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
source(file.path(REPO, "figures/common.R")); library(grid)
base_dir <- file.path(REPO, "data/graphs")
src <- readLines(file.path(REPO, "figures/graphs/plot_realspace_tiers.R"))
src <- sub("pad <- 0.18 * box[1]", "pad <- 0.03 * box[1]", src, fixed = TRUE)   # tighter snapshots
eval(parse(text = src[1:(grep("^make_fig <- function", src) - 1)]))
d <- file.path(base_dir, "cases"); res <- readRDS(file.path(d, "representative_graphs.rds"))
seqs <- c("CAS", "CPL", "ASC", "VVC"); case <- c(CAS = "strong", CPL = "median", ASC = "weak", VVC = "reverse")
ccol <- c(CAS = "#D62728", CPL = "#9467BD", ASC = "#2CA02C", VVC = "#FF7F0E")
out <- file.path(REPO, "figures/out")
# ---- network blocks
net_png <- function(file, w, h, byrow_cases) {
  agg_png(file, width = w, height = h, units = "in", res = 600, pointsize = 7)
  if (byrow_cases) { layout(matrix(1:8, nrow = 4, byrow = TRUE)); par(oma = c(0.05, 3.2, 1.4, 0.05), mar = c(0.12, 0.12, 0.12, 0.12), xpd = TRUE) }
  else { layout(matrix(1:8, nrow = 2, byrow = TRUE)); par(oma = c(0.05, 1.5, 3.0, 0.05), mar = c(0.12, 0.12, 0.12, 0.12), xpd = TRUE) }
  ord <- if (byrow_cases) expand.grid(st = c("monomer", "dimer"), s = seqs, stringsAsFactors = FALSE)[, c("s", "st")]
         else expand.grid(s = seqs, st = c("monomer", "dimer"), stringsAsFactors = FALSE)
  for (k in seq_len(nrow(ord))) { s <- ord$s[k]; st <- ord$st[k]
    fr <- read_frame(file.path(d, "frames", paste0(s, "_", st, "_a.gro")))
    draw(fr, res[[s]][[st]][["representative"]], st) }
  lab <- function(s) sprintf("%s (%s)\nΔEdge %+.2f", s, case[s], res[[s]]$dEdge)
  if (byrow_cases) {
    at <- 1 - (seq_along(seqs) - 0.5) / length(seqs)
    for (k in seq_along(seqs)) mtext(lab(seqs[k]), side = 2, outer = TRUE, at = at[k], line = 0.2, cex = 0.95, font = 2, col = ccol[seqs[k]])
    mtext(c("monomer", "dimer"), side = 3, outer = TRUE, at = c(0.25, 0.75), line = 0.1, cex = 1, font = 2)
  } else {
    at <- (seq_along(seqs) - 0.5) / length(seqs)
    for (k in seq_along(seqs)) mtext(lab(seqs[k]), side = 3, outer = TRUE, at = at[k], line = 0.4, cex = 0.95, font = 2, col = ccol[seqs[k]])
    mtext(c("dimer", "monomer"), side = 2, outer = TRUE, at = c(0.25, 0.75), line = 0.25, cex = 1, font = 2)
  }
  dev.off()
  wrap_elements(full = rasterGrob(png::readPNG(file), interpolate = TRUE))
}
# ---- statistics data (final frame)
load(file.path(REPO, "external/network/statistics/Tripeptide/tripeptide_network_stats_single_node.rda"))
mon <- do.call(rbind, final_results[[1]]); mon$state <- "monomer"; dim <- do.call(rbind, final_results[[2]]); dim$state <- "dimer"
x <- rbind(mon, dim); x <- x[!(x$seqname == "TCA" & x$ratio == 100) & x$stat_name != "cycle4" & x$frame == 202, ]
x$ratio[x$ratio == 100] <- 4; x$seqname <- gsub("_", "", x$seqname)
stats <- c("edges", "kstar2", "nsp1", "nsp2", "esp0", "esp1"); x <- x[x$stat_name %in% stats, ]
x$stat_name <- factor(x$stat_name, levels = stats); x$state <- factor(x$state, levels = c("monomer", "dimer"))
hl <- x[x$seqname %in% seqs, ]; hl$seqname <- factor(hl$seqname, levels = seqs)
cat("highlighted rows:", nrow(hl), "\n")
hl_layer <- list(geom_point(data = hl, aes(colour = seqname), size = 1.3, shape = 21, fill = NA, stroke = 0.6),
                 scale_colour_manual(values = ccol, name = NULL))
st_theme <- theme(strip.placement = "outside", strip.text = element_text(face = "bold", size = 7),
                  legend.position = "none", panel.spacing = unit(4, "pt"))
# statistics on the left (2 columns x 6 rows), networks on the right (cases as rows)
pB_stats <- ggplot(x, aes(ratio, value)) + geom_point(size = 0.25, alpha = 0.35, stroke = 0, colour = "grey20") + hl_layer +
  facet_grid(stat_name ~ state, scales = "free_y", switch = "y") + scale_y_continuous(labels = label_number(scale_cut = cut_short_scale())) +
  scale_x_continuous(breaks = 1:5) + labs(x = "aggregation propensity (AP)", y = NULL) + theme_pub() + st_theme +
  theme(strip.text.y.left = element_text(angle = 90, face = "bold", size = 7))
nB <- net_png(file.path(out, "netB.png"), 3.5, 6.3, TRUE)
pB <- (pB_stats | nB) + plot_layout(widths = c(2.9, 3.5)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold", family = "sans"))
save_pub(pB, "fig3_stats_networks", TEXTW, 6.6)
cat("done\n")
