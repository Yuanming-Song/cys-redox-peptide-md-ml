# SI topology figure: per-sequence fraction of nodes in each canonical fibril topology class (Grazioli et al.),
# averaged over the final 50% of each trajectory, monomer vs dimer. Dotted line: 1% of nodes.
# Input: data/network/topology_last50/topology_fractions_last50.csv.   Rscript figures/figS3_topology.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
source(file.path(REPO, "figures/common.R"))
x <- read.csv(file.path(REPO, "data/network/topology_last50/topology_fractions_last50.csv"))
lv <- c("1-ribbon", "2-ribbon", "1,2 2-ribbon", "double 1,2 2-ribbon", "3-prism")
x$topology <- factor(x$topology, levels = lv); x$state <- factor(x$state, levels = c("monomer", "dimer"))
p <- ggplot(x, aes(topology, 100 * fraction, fill = state)) +
  geom_hline(yintercept = 1, linetype = "dotted", linewidth = 0.3) +
  geom_boxplot(width = 0.7, linewidth = 0.25, outlier.size = 0.25, outlier.stroke = 0, outlier.alpha = 0.3,
               position = position_dodge(0.8)) +
  scale_fill_manual(values = c(monomer = "#6A9BC3", dimer = "#FF9A76"), name = NULL) +
  labs(x = NULL, y = "nodes in class (%)") + theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.12, 0.85), legend.background = element_blank())
save_pub(p, "figS3_topology", 5.0, 2.3)
cat("done\n")
