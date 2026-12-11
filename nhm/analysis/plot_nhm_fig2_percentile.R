# NHM summary panels (term selection percentages, percentile NHM distance, PCA of dimer - monomer percentile
# shifts) from the fits in external/NHM/parameters. Its functions are reused by nhm/analysis/nhm_pca_interpret_full.R.
# Rscript nhm/analysis/plot_nhm_fig2_percentile.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressMessages({library(ggplot2); library(patchwork)})
v1 <- file.path(REPO, "external/NHM")
outdir <- file.path(REPO, "figures/out/nhm")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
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
th <- theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
cat("sequences with both fits:", length(common), "\n")

# (a) selection frequency
sel <- rbind(data.frame(term = cols, pct = 100 * colMeans(mon[, cols] != 0), state = "monomer"),
             data.frame(term = cols, pct = 100 * colMeans(dim[, cols] != 0), state = "dimer"))
sel$term <- factor(lab[sel$term], levels = lab[cols]); sel$state <- factor(sel$state, levels = c("monomer", "dimer"))
pa <- ggplot(sel, aes(term, pct, fill = state)) + geom_col(position = position_dodge(0.9), width = 0.9) +
  scale_fill_manual(values = c(monomer = "#6A9BC3", dimer = "#FF9A76"), name = "State") +
  labs(x = "Parameter Name", y = "Percentage (%)") + th + theme(legend.position = c(0.35, 0.8))
ggsave(file.path(outdir, "parameter_selection_percentages.png"), pa, width = 6.5, height = 3, dpi = 1100)

# percentile shifts (families summed)
fam <- function(X) { g <- grep("^gwesp", colnames(X)); d <- grep("^gwdegree", colnames(X))
  cbind(X[, -c(g, d), drop = FALSE], gwesp_sum = rowSums(X[, g, drop = FALSE]), gwdeg_sum = rowSums(X[, d, drop = FALSE])) }
M <- fam(as.matrix(mon[, cols])); D <- fam(as.matrix(dim[, cols]))
P <- apply(rbind(M, D), 2, function(v) (rank(v, ties.method = "average") - 0.5) / length(v))
n <- nrow(M); S <- P[(n + 1):(2 * n), ] - P[1:n, ]
dist <- rowMeans(abs(S))
write.csv(data.frame(sequence = common, nhm_percentile_distance = dist), file.path(outdir, "nhm_percentile_distance_all.csv"), row.names = FALSE)

# (b) distance density
pb <- ggplot(data.frame(d = dist), aes(d)) + geom_density(fill = "#6A9BC3", colour = "#3B6EA8", alpha = 0.6, linewidth = 0.4) +
  labs(x = "NHM percentile distance", y = "Density") + theme_classic(base_size = 9)
ggsave(file.path(outdir, "distance_density.png"), pb, width = 3.25, height = 1.5, dpi = 1100)

# (c,d) PCA of percentile shifts
pc <- prcomp(S, center = TRUE, scale. = FALSE); ve <- pc$sdev^2 / sum(pc$sdev^2)
vd <- data.frame(pc = factor(paste0("PC", 1:5), levels = paste0("PC", 1:5)), ve = ve[1:5], cum = cumsum(ve)[1:5])
pv <- ggplot(vd, aes(pc)) + geom_col(aes(y = ve), fill = "#6A9BC3") + geom_line(aes(y = cum, group = 1), colour = "red", linewidth = 0.8) +
  geom_point(aes(y = cum), colour = "red", size = 2.5) +
  scale_y_continuous(limits = c(0, 1), name = "Explained\nVariance Ratio", sec.axis = sec_axis(~., name = "Cumulative\nVariance Ratio")) +
  labs(x = NULL) + theme_classic(base_size = 9) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ld <- as.data.frame(as.table(pc$rotation[, 1:5])); names(ld) <- c("term", "pc", "loading")
ld$term <- factor(lab[as.character(ld$term)], levels = lab[colnames(S)])
pl <- ggplot(ld, aes(pc, term, fill = loading)) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Loading") +
  labs(x = "Principal Component", y = "Parameter Name") + theme_classic(base_size = 9) +
  theme(legend.position = "bottom", axis.text.y = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "pca_variance_and_loadings.png"), pv / pl + plot_layout(heights = c(1, 3)), width = 3.25, height = 6, dpi = 1100)
cat("variance explained PC1-5:", round(100 * ve[1:5], 1), " cumulative:", round(100 * sum(ve[1:5]), 1), "\n")
cat("percentile distance median", round(median(dist), 3), "\n"); cat("done\n")
