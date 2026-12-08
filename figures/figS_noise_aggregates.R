# SI figures: (figS_noise) frame-to-frame variability of dEdge; (figS_aggregates) aggregate-level changes on
# dimerization by dEdge group.   Inputs: data/review_tests/{noise_floor,aggregates}/.   Rscript figures/figS_noise_aggregates.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
source(file.path(REPO, "figures/common.R"))
rt <- file.path(REPO, "data/review_tests")
T <- read.csv(file.path(rt, "noise_floor/noise_per_sequence.csv"))
T$Length <- factor(c("2" = "Dipeptide", "3" = "Tripeptide", "4" = "Tetrapeptide")[as.character(T$L)], levels = c("Dipeptide", "Tripeptide", "Tetrapeptide"))
cat("n =", nrow(T), " median single-frame SD =", round(median(T$sd_dEdge_singleframe), 3), " median block SE =", round(median(T$se_dEdge_block), 3),
    " spearman final vs mean =", round(cor(T$dEdge_final, T$dEdge_mean, method = "spearman"), 3), "\n")
h <- rbind(data.frame(v = T$sd_dEdge_singleframe, k = "single-frame SD"), data.frame(v = T$se_dEdge_block, k = "SE of last-50% mean"))
pa <- ggplot(h, aes(v, fill = k)) + geom_histogram(bins = 40, position = "identity", alpha = 0.7) +
  scale_fill_manual(values = c("single-frame SD" = "#E07B54", "SE of last-50% mean" = "#3B6EA8"), name = NULL) +
  labs(x = expression(Delta*"Edge uncertainty"), y = "sequences") + theme_pub() + theme(legend.position = c(0.68, 0.85))
rho <- cor(T$dEdge_final, T$dEdge_mean, method = "spearman")
pb <- ggplot(T, aes(dEdge_mean, dEdge_final, colour = Length)) + geom_abline(linetype = 2, linewidth = 0.3) + geom_point(size = 0.4, alpha = 0.7) +
  scale_colour_manual(values = c(Dipeptide = "#440154", Tripeptide = "#21908C", Tetrapeptide = "#E8B500"), name = NULL) +
  annotate("text", x = -1.5, y = 3, label = sprintf("rho == %.3f", rho), parse = TRUE, size = 2.3, hjust = 0) +
  labs(x = expression(Delta*"Edge, mean of final 50%"), y = expression(Delta*"Edge, final frame")) + theme_pub() +
  theme(legend.position = c(0.75, 0.2)) + guides(colour = guide_legend(override.aes = list(size = 1.2)))
t1 <- T[T$table1 == "True" | T$table1 == TRUE, ]; t1 <- t1[order(t1$dEdge_final), ]; t1$seqname <- factor(t1$seqname, levels = t1$seqname)
pc <- ggplot(t1, aes(y = seqname)) + geom_vline(xintercept = 1, linetype = 3, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = dEdge_mean - 1.96 * sd_dEdge_singleframe, xmax = dEdge_mean + 1.96 * sd_dEdge_singleframe), height = 0, linewidth = 0.3, colour = "#3B6EA8") +
  geom_point(aes(x = dEdge_mean, shape = "mean of final 50% (± 1.96 SD)"), colour = "#3B6EA8", size = 0.8) +
  geom_point(aes(x = dEdge_final, shape = "final frame"), colour = "#E07B54", size = 1) +
  scale_shape_manual(values = c("mean of final 50% (± 1.96 SD)" = 16, "final frame" = 4), name = NULL) +
  labs(x = expression(Delta*"Edge"), y = NULL) + theme_pub() + theme(axis.text.y = element_text(size = 5), legend.position = "top", legend.direction = "vertical", legend.margin = margin(0, 0, -4, 0))
save_pub(pa + pb + pc + plot_layout(widths = c(1, 1, 0.9)) + plot_annotation(tag_levels = "a"), "figS_noise", TEXTW, 2.8)

# aggregates
A <- read.csv(file.path(rt, "aggregates/c3_tiers.csv")); A <- A[A$tier != "all", ]
lv <- c("top1%" = "top 1%", "top5%" = "top 5%", "middle 45-55%" = "middle 10%", "bottom5%" = "bottom 5%")
A$group <- factor(lv[A$tier], levels = rev(lv)); A$Length <- factor(ifelse(A$L == 3, "Tripeptide", "Tetrapeptide"), levels = c("Tripeptide", "Tetrapeptide"))
m <- list(c("mon_free", "dim_free", "isolated peptides\n(fraction)"), c("mon_LCF", "dim_LCF", "largest aggregate\n(fraction of peptides)"),
          c("mon_Nw", "dim_Nw", "mean aggregate\nsize (peptides)"), c("e_mon", "e_dim", "edges per\naggregated peptide"))
L <- do.call(rbind, lapply(m, function(z) data.frame(Length = A$Length, group = A$group, metric = z[3], mon = A[[z[1]]], dim = A[[z[2]]])))
L$metric <- factor(L$metric, levels = sapply(m, `[`, 3))
p1 <- ggplot(L, aes(y = group)) + geom_segment(aes(x = mon, xend = dim, yend = group), colour = "#9A4716", linewidth = 0.35, arrow = arrow(length = unit(2.5, "pt"), type = "closed")) +
  geom_point(aes(x = mon, fill = "monomer state"), shape = 21, colour = "#14213D", size = 1.2, stroke = 0.4) +
  geom_point(aes(x = dim, fill = "dimer state"), shape = 21, colour = "#9A4716", size = 1.2, stroke = 0.4) +
  scale_fill_manual(values = c("monomer state" = "white", "dimer state" = "#9A4716"), name = NULL) +
  facet_grid(Length ~ metric, scales = "free_x", switch = "y") + scale_x_continuous(breaks = scales::breaks_extended(3)) + labs(x = NULL, y = NULL) + theme_pub() +
  theme(strip.placement = "outside", strip.text.x = element_text(size = 6.5, face = "plain"), panel.spacing.x = unit(8, "pt"), legend.position = "bottom")
B <- rbind(data.frame(Length = A$Length, group = A$group, part = "isolated peptides joining aggregates", v = A$recruit),
           data.frame(Length = A$Length, group = A$group, part = "more edges within aggregates", v = A$densify))
p2 <- ggplot(B, aes(v, group, fill = part)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("isolated peptides joining aggregates" = "#F2A65A", "more edges within aggregates" = "#14213D"), name = NULL) +
  facet_grid(Length ~ ., switch = "y") + labs(x = "change in non-covalent\nedges per peptide", y = NULL) + guides(fill = guide_legend(nrow = 2)) + theme_pub() +
  theme(strip.text.y = element_blank(), axis.text.y = element_blank())
save_pub(p1 + p2 + plot_layout(widths = c(4, 1.1), guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom"), "figS_aggregates", TEXTW, 3.0)
cat("done\n")
