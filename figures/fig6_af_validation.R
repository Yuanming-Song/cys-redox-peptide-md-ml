# Figure 6a-f: transformer validation. Rows: Iteration 1 (di-, tri-, Cys-1 tetrapeptides) and Iteration 2
# (curriculum; Cys 2-4 tetrapeptides). Columns: predicted vs true (test set, metrics inset); dEdge distribution by
# split; absolute and squared error vs true.   Inputs: data/ml/iteration{1,2}/.   Rscript figures/fig6_af_validation.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
source(file.path(REPO, "figures/common.R"))
B <- file.path(REPO, "data/ml")
d1 <- file.path(B, "iteration1/training/Sequential_Peptides_edges"); d2 <- file.path(B, "iteration2/training/Sequential_Peptides_edges")
t1 <- read.csv(Sys.glob(file.path(d1, "Test_reg_Transformer_MAE_*_lr_0.2_bs_1024.csv"))[1]); t1 <- data.frame(true = t1$label, pred = t1$predict)
t2 <- read.csv(file.path(d2, "curriculum_test_results_Transformer_lr_0.2_bs_1024.csv")); t2 <- data.frame(true = t2$Label, pred = t2$Prediction)
splits <- function(dir, pre) do.call(rbind, lapply(c(train = "Train", valid = "Validation", test = "Test"), function(s) NULL)) # placeholder
sp <- function(dir, pre) { r <- NULL; for (s in c("train", "valid", "test")) r <- rbind(r, data.frame(set = c(train = "train", valid = "validation", test = "test")[s],
        v = read.csv(file.path(dir, paste0(pre, s, "_seqs.csv")))$Label)); r$set <- factor(r$set, levels = c("train", "validation", "test")); r }
s1 <- sp(d1, "ddedge_"); s2 <- sp(d2, "dedge_")
cols <- c(train = "grey35", validation = "#E69F00", test = "#0072B2")
lims <- c(-2.1, 3.4)
metr <- function(t) { e <- t$true - t$pred; sprintf("n = %s\nMAE = %.3f\nR² = %.3f", format(nrow(t), big.mark = ","), mean(abs(e)), 1 - sum(e^2) / sum((t$true - mean(t$true))^2)) }
pp <- function(t) ggplot(t, aes(true, pred)) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 0.4, alpha = 0.35, stroke = 0, colour = "black") +
  annotate("text", x = lims[1] + 0.1, y = lims[2] - 0.1, label = metr(t), hjust = 0, vjust = 1, size = 6 / .pt, lineheight = 0.95) +
  coord_equal(xlim = lims, ylim = lims) + labs(x = "true ΔEdge", y = "predicted ΔEdge") + theme_pub()
pd <- function(s, leg) ggplot(s, aes(v, colour = set)) + geom_density(linewidth = 0.45, adjust = 1) +
  scale_colour_manual(values = cols, name = NULL) + coord_cartesian(xlim = lims) + labs(x = "ΔEdge", y = "density") + theme_pub() +
  theme(legend.position = if (leg) "inside" else "none", legend.position.inside = c(0.78, 0.8), legend.background = element_blank())
pe <- function(t, leg) { e <- rbind(data.frame(true = t$true, err = abs(t$true - t$pred), type = "absolute error"),
                                   data.frame(true = t$true, err = (t$true - t$pred)^2, type = "squared error"))
  ggplot(e, aes(true, err, colour = type)) + geom_point(size = 0.4, alpha = 0.4, stroke = 0) +
  scale_colour_manual(values = c("absolute error" = "#009E73", "squared error" = "#D55E00"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  coord_cartesian(xlim = lims, ylim = c(0, 1.05)) + labs(x = "true ΔEdge", y = "error") + theme_pub() +
  theme(legend.position = if (leg) "inside" else "none", legend.position.inside = c(0.72, 0.88), legend.background = element_blank()) }
cat("points above error 1.05 (clipped):", sum(abs(t1$true - t1$pred) > 1.05), sum(abs(t2$true - t2$pred) > 1.05), "\n")
p <- (pp(t1) | pd(s1, TRUE) | pe(t1, TRUE)) / (pp(t2) | pd(s2, FALSE) | pe(t2, FALSE)) + plot_annotation(tag_levels = "a")
save_pub(p, "fig6_af_validation", TEXTW, 3.6)
cat(metr(t1), "\n", metr(t2), "\n")
