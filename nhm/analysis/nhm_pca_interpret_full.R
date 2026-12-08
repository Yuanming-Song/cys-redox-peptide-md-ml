# Interpret the Fig. 2 PCA (percentile shifts, dimer - monomer): loadings, and Spearman correlations of PC scores with
# observable network changes (final-50% organization metrics, dEdge) and with the monomer baseline.
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
src <- readLines(file.path(REPO, "nhm/analysis/plot_nhm_fig2_percentile.R"))
keep <- c(1:(grep("^th <-", src) - 1), grep("^# percentile shifts", src):grep("^pc <- prcomp", src))
src <- src[keep]; src <- src[!grepl("ggsave|write.csv|^pb <-|^  labs|library\\(ggplot2\\)", src)]
eval(parse(text = src))
saveRDS(list(S = S, common = common), file.path(REPO, "data/nhm/pca_interpret_full_S.rds"))
out <- file.path(REPO, "data/nhm/pca_interpret_full"); dir.create(out, showWarnings = FALSE)
L <- round(pc$rotation[, 1:5], 3); write.csv(L, file.path(out, "pca_loadings_pc1_5.csv"))
cat("variance %:", round(100 * ve[1:5], 1), "\n\nLoadings (shift = dimer - monomer percentile):\n"); print(L)
sc <- data.frame(sequence = common, pc$x[, 1:5]); write.csv(sc, file.path(out, "pca_scores_pc1_5.csv"), row.names = FALSE)
a <- read.csv(file.path(REPO, "data/network/additional_states_last50/additional_states_last50_combined.csv"))
a$sequence <- gsub("_", "", a$sequence)
met <- c("n_edges", "assortativity", "modularity", "n_communities_ge3", "core_max_k", "core_frac", "role_entropy", "giant_component_frac", "state4_core_periphery")
m <- a[a$state == "monomer", c("sequence", met)]; d <- a[a$state == "dimer", c("sequence", met)]
x <- merge(m, d, by = "sequence", suffixes = c("_mon", "_dim"))
for (k in met) x[[paste0("d_", k)]] <- x[[paste0(k, "_dim")]] - x[[paste0(k, "_mon")]]
x <- merge(sc, x, by = "sequence")
vars <- c(paste0("d_", met), paste0(c("n_edges", "giant_component_frac", "n_communities_ge3", "core_frac"), "_mon"))
r <- sapply(paste0("PC", 1:5), function(p) sapply(vars, function(v) cor(x[[p]], x[[v]], method = "spearman", use = "complete.obs")))
cat("\nSpearman correlation of PC scores with network observables (n =", nrow(x), ")\n"); print(round(r, 2))
write.csv(round(r, 3), file.path(out, "pca_score_observable_spearman.csv"))
# shift in each raw NHM coefficient (mean dimer - monomer) for top/bottom decile of each PC
cat("\nMean percentile shift of each term in top vs bottom decile of PC score\n")
for (p in paste0("PC", 1:4)) { s <- pc$x[, p]; hi <- s >= quantile(s, .9); lo <- s <= quantile(s, .1)
  cat(p, "\n"); print(round(rbind(top10 = colMeans(S[hi, ]), bottom10 = colMeans(S[lo, ])), 2)) }
