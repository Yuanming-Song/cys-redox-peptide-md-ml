# Figure 2 (fig2_nhm_ab) and the SI NHM PCA figure (figS_nhm_pca): percentile shifts of the NHM parameters
# between monomer and dimer aggregation networks (final-row estimates of each fit).
# Input: external/NHM/parameters/{monomer,dimer}/*_nhm_parameters.csv (Zenodo).   Rscript figures/fig2_nhm.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressMessages({library(ggplot2); library(patchwork)})
v1 <- file.path(REPO, "external/NHM")
source(file.path(REPO, "figures/common.R"))
rd <- function(dir) {
  f <- list.files(file.path(v1, "parameters", dir), pattern = "_nhm_parameters.csv$", full.names = TRUE)
  x <- do.call(rbind, lapply(f, function(p) { y <- read.csv(p); y[nrow(y), ] })); x$sequence <- gsub("_", "", x$sequence); x
}
mon <- rd("monomer"); dim <- rd("dimer")
common <- intersect(mon$sequence, dim$sequence)
mon <- mon[match(common, mon$sequence), ]; dim <- dim[match(common, dim$sequence), ]
cols <- setdiff(names(mon), "sequence")
lab <- c(edges = "Edges", kstar_2_ = "k-star(2)", isolates = "Isolates", dimers = "Dimers", degree_0_ = "Degree(0)",
         degree_1_ = "Degree(1)", gwdegree_0.25fixed_ = "GWdegree(0.25)", gwdegree_0.5fixed_ = "GWdegree(0.5)",
         gwdegree_1fixed_ = "GWdegree(1)", gwdegree_2fixed_ = "GWdegree(2)", components = "Components",
         compsizesum_pow2_ = "CompSizeSum²", esp_0_ = "ESP(0)", esp_1_ = "ESP(1)", esp_2_ = "ESP(2)", nsp_1_ = "NSP(1)",
         nsp_2_ = "NSP(2)", gwesp_0.05fixed_ = "GWESP(0.05)", gwesp_0.25fixed_ = "GWESP(0.25)", gwesp_0.5fixed_ = "GWESP(0.5)",
         gwesp_0.75fixed_ = "GWESP(0.75)", gwesp_2fixed_ = "GWESP(2)", gwesp_1fixed_ = "GWESP(1)",
         gwesp_sum = "GWESP (sum)", gwdeg_sum = "GWdegree (sum)")
cat("sequences with both fits:", length(common), "\n")
sel <- rbind(data.frame(term = cols, pct = 100 * colMeans(mon[, cols] != 0), state = "monomer"),
             data.frame(term = cols, pct = 100 * colMeans(dim[, cols] != 0), state = "dimer"))
sel$term <- factor(lab[sel$term], levels = lab[cols]); sel$state <- factor(sel$state, levels = c("monomer", "dimer"))
pa <- ggplot(sel, aes(term, pct, fill = state)) + geom_col(position = position_dodge(0.85), width = 0.85) +
  scale_fill_manual(values = c(monomer = "#6A9BC3", dimer = "#FF9A76"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = "fits selecting term (%)") + theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), legend.position = "inside", legend.position.inside = c(0.5, 0.95), legend.direction = "horizontal")
fam <- function(X) { g <- grep("^gwesp", colnames(X)); d <- grep("^gwdegree", colnames(X))
  cbind(X[, -c(g, d), drop = FALSE], gwesp_sum = rowSums(X[, g, drop = FALSE]), gwdeg_sum = rowSums(X[, d, drop = FALSE])) }
M <- fam(as.matrix(mon[, cols])); D <- fam(as.matrix(dim[, cols]))
P <- apply(rbind(M, D), 2, function(v) (rank(v, ties.method = "average") - 0.5) / length(v))
n <- nrow(M); S <- P[(n + 1):(2 * n), ] - P[1:n, ]
dist <- rowMeans(abs(S))
pb <- ggplot(data.frame(d = dist), aes(d)) + geom_density(fill = "#6A9BC3", colour = "#3B6EA8", alpha = 0.6, linewidth = 0.4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + labs(x = "NHM percentile distance", y = "density") + theme_pub()
pc <- prcomp(S, center = TRUE, scale. = FALSE); ve <- pc$sdev^2 / sum(pc$sdev^2)
vd <- data.frame(pc = factor(paste0("PC", 1:5), levels = paste0("PC", 1:5)), ve = ve[1:5], cum = cumsum(ve)[1:5])
pv <- ggplot(vd, aes(pc)) + geom_col(aes(y = ve), fill = "#6A9BC3", width = 0.7) + geom_line(aes(y = cum, group = 1), colour = "red", linewidth = 0.5) +
  geom_point(aes(y = cum), colour = "red", size = 1.2) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02)), name = "variance ratio") +
  annotate("text", x = 5, y = vd$cum[5] + 0.08, label = "cumulative", colour = "red", size = 2.1, hjust = 1) +
  labs(x = NULL) + theme_pub()
ld <- as.data.frame(as.table(pc$rotation[, 1:5])); names(ld) <- c("term", "pc", "loading")
ld$term <- factor(lab[as.character(ld$term)], levels = lab[colnames(S)])
pl <- ggplot(ld, aes(pc, term, fill = loading)) + geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "loading") +
  labs(x = NULL, y = NULL) + theme_pub() + theme(axis.line = element_blank(), axis.ticks = element_blank(),
  legend.key.height = unit(14, "pt"), legend.key.width = unit(5, "pt"))
# main-text Fig. 2: selection frequencies (a) and NHM distance (b) in one row; PCA moved to the SI (figS_nhm_pca)
p <- (pa | free(pb)) + plot_layout(widths = c(2.6, 1)) + plot_annotation(tag_levels = "a")
save_pub(p, "fig2_nhm_ab", TEXTW, 2.4)
ps <- (pv | pl) + plot_layout(widths = c(1, 1.15)) + plot_annotation(tag_levels = "a")
save_pub(ps, "figS_nhm_pca", 5.0, 2.6)
cat("variance explained PC1-5:", round(100 * ve[1:5], 1), " cumulative:", round(100 * sum(ve[1:5]), 1), "\n")
cat("percentile distance median", round(median(dist), 3), "\n"); cat("done\n")
