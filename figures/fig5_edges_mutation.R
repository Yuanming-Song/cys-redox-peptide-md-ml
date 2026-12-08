# Figure 5: (a-c) dimer vs monomer edges per peptide by length and Cys position; (d-e) normalized
# single-substitution DeltaDeltaEdge heatmaps (tri- and tetrapeptides).
# Inputs: data/network/candidate_table_data/dedge_source.csv, data/network/mutation_analysis_analyzed_data.rda.
# Rscript figures/fig5_edges_mutation.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
source(file.path(REPO, "figures/common.R"))
d <- read.csv(file.path(REPO, "data/network/candidate_table_data/dedge_source.csv"))
d$L <- c(Dipeptide = 2, Tripeptide = 3, Tetrapeptide = 4)[d$peptide_length]
d$col <- ifelse(d$C_position == d$L, 4L, d$C_position)
colnames_ <- c("n-C-…-c", "n-x-C-…-c", "n-x-y-C-…-c", "n-…-C-c")
d$colf <- factor(colnames_[d$col], levels = colnames_)
d$rowf <- factor(c("2" = "dipeptides", "3" = "tripeptides", "4" = "tetrapeptides")[as.character(d$L)], levels = c("dipeptides", "tripeptides", "tetrapeptides"))
d$hi <- ifelse(d$dEdge > 1.5, "ΔEdge > 1.5", "ΔEdge ≤ 1.5")
d <- d[order(d$hi == "ΔEdge > 1.5"), ]
scat_row <- function(rw, last) {
  x <- d[d$rowf == rw, ]; x$rowf <- factor(as.character(x$rowf))
  ab <- data.frame(colf = factor(levels(d$colf)[sort(unique(x$col))], levels = colnames_))
  ggplot(x, aes(monomer_edges / 300, dimer_edges / 300, colour = hi)) +
    geom_abline(data = ab, aes(slope = 1, intercept = 0), linetype = "dashed", colour = "red", linewidth = 0.3) +
    # left/bottom axis lines only on panels that hold data (no panel boxes; empty cells stay blank)
    geom_vline(data = ab, aes(xintercept = -Inf), linewidth = 0.4) + geom_hline(data = ab, aes(yintercept = -Inf), linewidth = 0.4) +
    geom_point(size = c(dipeptides = 1.1, tripeptides = 0.6, tetrapeptides = 0.35)[rw], alpha = 0.6, stroke = 0) +
    facet_grid(rowf ~ colf, drop = FALSE) +
    scale_colour_manual(values = c("ΔEdge > 1.5" = "blue", "ΔEdge ≤ 1.5" = "grey25"), name = NULL, drop = FALSE,
                        limits = c("ΔEdge > 1.5", "ΔEdge ≤ 1.5")) +
    guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
    coord_equal(xlim = c(0, 6.2), ylim = c(0, 6.2)) + scale_x_continuous(breaks = c(0, 2, 4, 6)) + scale_y_continuous(breaks = c(0, 2, 4, 6)) +
    labs(x = if (last) "monomer edges per peptide" else NULL, y = if (rw == "tripeptides") "dimer edges per peptide" else NULL) + theme_pub() +
    theme(panel.border = element_blank(), axis.line = element_blank(),
          legend.position = if (rw == "dipeptides") "inside" else "none", legend.position.inside = c(0.5, 0.5),
          legend.text = element_text(size = 7), legend.background = element_blank(),
          strip.text.x = if (rw == "dipeptides") element_text(size = 7, face = "bold") else element_blank(),
          strip.text.y = element_text(size = 7, face = "bold", angle = -90),
          axis.text.x = if (last) element_text(size = 6) else element_blank(), axis.ticks.x = if (last) element_line(linewidth = 0.3) else element_blank())
}
pa <- scat_row("dipeptides", FALSE)
pb <- scat_row("tripeptides", FALSE); pc <- scat_row("tetrapeptides", TRUE)
# blank the impossible cells (dipeptide middle positions, tripeptide third position) by leaving them empty: facet_grid shows them empty
e <- new.env(); load(file.path(REPO, "data/network/mutation_analysis_analyzed_data.rda"), e)
acidic <- c("D", "E"); basic <- c("R", "K", "H"); polar <- c("S", "T", "N", "Q"); aromatic <- c("F", "W", "Y"); aliphatic <- c("A", "G", "I", "L", "M", "P", "V")
ord <- c(acidic, basic, polar, aliphatic, aromatic)
grpcol <- c(setNames(rep("red", 2), acidic), setNames(rep("blue", 3), basic), setNames(rep("darkorange2", 4), polar),
            setNames(rep("darkgreen", 7), aliphatic), setNames(rep("black", 3), aromatic))
mut <- do.call(rbind, lapply(c("tripeptide", "tetrapeptide"), function(k) { x <- e$all_mutation_data[[k]]
  r <- range(x$DeltaDeltaEdges, na.rm = TRUE); x$norm <- (x$DeltaDeltaEdges - r[1]) / diff(r) * 2 - 1
  L <- if (k == "tripeptide") 3 else 4; x$col <- ifelse(x$C_Position == L, 4L, x$C_Position)
  x$rowf <- paste0(k, "s"); x }))
mut$colf <- factor(colnames_[mut$col], levels = colnames_); mut$rowf <- factor(mut$rowf, levels = c("tripeptides", "tetrapeptides"))
mut$From <- factor(as.character(mut$From), levels = ord); mut$To <- factor(as.character(mut$To), levels = rev(ord))
heat_row <- function(rw, last) {
  m <- mut[mut$rowf == rw, ]; m$rowf <- factor(as.character(m$rowf))
  ggplot(m, aes(From, To, fill = norm)) + geom_tile() +
  guides(fill = guide_colourbar(theme = theme(legend.key.width = unit(1.05, "in"), legend.key.height = unit(5, "pt")))) +
  facet_grid(rowf ~ colf, drop = FALSE) +
  scale_fill_gradientn(colours = c("blue", "grey", "yellow", "red"), values = rescale(c(-1, 0, 0.5, 1), from = c(-1, 1)),
                       limits = c(-1, 1), na.value = "white", name = "normalized\nΔΔEdge") +
  labs(x = if (last) "original residue" else NULL, y = "mutated to") + theme_pub() +
  theme(axis.text.x = if (last) element_text(size = 4.6, face = "plain", family = "mono", colour = grpcol[ord], angle = 90, vjust = 0.5, hjust = 1) else element_blank(),
        axis.text.y = element_text(size = 4.6, family = "mono", colour = rev(grpcol[ord])), axis.ticks = element_blank(), axis.line = element_blank(),
        legend.position = if (rw == "tripeptides") "inside" else "none", legend.position.inside = c(0.625, 0.5),
        legend.direction = "horizontal", legend.title.position = "top", legend.title = element_text(size = 7, hjust = 0.5),
        legend.text = element_text(size = 6), legend.background = element_blank(),
        strip.text.x = element_blank(), strip.text.y = element_text(size = 7, face = "bold", angle = -90),
        panel.spacing = unit(3, "pt")) + coord_equal()
}
pd <- heat_row("tripeptides", FALSE); pe <- heat_row("tetrapeptides", TRUE)
p <- (pa / pb / pc / pd / pe) + plot_layout(heights = c(1, 1, 1, 1, 1)) + plot_annotation(tag_levels = "a")
save_pub(p, "fig5_edges_mutation", TEXTW, 6.9)
cat("done\n")
