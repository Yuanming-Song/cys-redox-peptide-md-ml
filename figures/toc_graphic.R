# Table-of-contents graphic (3.25 x 1.75 in): CAS monomer -> disulfide-linked dimer in real space, the screening
# flow and the design rule. Uses read_frame/unwrap from figures/graphs/plot_realspace_tiers.R and the frames in data/graphs/.
# Rscript figures/toc_graphic.R
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
base_dir <- file.path(REPO, "data/graphs")
src <- readLines(file.path(REPO, "figures/graphs/plot_realspace_tiers.R"))
eval(parse(text = src[1:(grep("^draw <- function", src) - 1)]))
res <- readRDS(file.path(base_dir, "representative_graphs.rds"))
out <- file.path(REPO, "figures/out"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
blue <- "#2a5c9a"; light <- "#a9c1de"; ss_col <- "#d9822b"; ink <- "grey15"

net_panel <- function(seq, state) {
  fr <- read_frame(file.path(base_dir, "realspace/frames", paste0(seq, "_", state, "_a.gro")))
  keys <- res[[seq]][[state]]$representative
  g <- make_empty_graph(300, directed = FALSE)
  if (length(keys)) g <- add_edges(g, rbind(keys %/% 1000, keys %% 1000))
  cs <- components(g); big <- cs$membership == which.max(cs$csize)
  pos <- unwrap(fr$com, g, fr$box); box <- fr$box
  i <- keys %/% 1000; j <- keys %% 1000; ss <- state == "dimer" & keys %in% pair_keys
  d <- pos[j, 1:2, drop = FALSE] - pos[i, 1:2, drop = FALSE]
  w <- abs(d[, 1]) > box[1] / 2 | abs(d[, 2]) > box[2] / 2; d[w, ] <- mic(d[w, , drop = FALSE], box[1:2])
  pad <- 0.06 * box[1]
  plot(NA, xlim = c(-pad, box[1] + pad), ylim = c(-pad, box[2] + pad), asp = 1, axes = FALSE, xlab = "", ylab = "")
  segments(pos[i, 1], pos[i, 2], pos[i, 1] + d[, 1], pos[i, 2] + d[, 2],
           col = ifelse(ss, ss_col, adjustcolor("grey45", 0.5)), lwd = ifelse(ss, 0.7, 0.3))
  agg <- big & max(cs$csize) > 2
  points(pos[, 1], pos[, 2], pch = 16, cex = 0.22, col = ifelse(state == "dimer" & agg, blue, light))
}

draw_toc <- function() {
  layout(matrix(1:4, nrow = 1), widths = c(1, 0.32, 1, 1.15))
  par(oma = c(0, 0, 0, 0), family = "sans")
  par(mar = c(0.9, 0.1, 0.9, 0.1))
  net_panel("CAS", "monomer")
  mtext("monomer", side = 3, line = 0.05, cex = 0.55, col = ink, font = 2)
  mtext("transient clusters", side = 1, line = 0.0, cex = 0.45, col = "grey35")
  par(mar = c(0.9, 0, 0.9, 0))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  arrows(0.08, 0.5, 0.92, 0.5, length = 0.06, lwd = 1.4, col = ss_col)
  text(0.5, 0.62, "S–S", cex = 0.65, font = 2, col = ss_col)
  text(0.5, 0.36, "CAS", cex = 0.55, font = 2, col = ink)
  par(mar = c(0.9, 0.1, 0.9, 0.1))
  net_panel("CAS", "dimer")
  mtext("dimer", side = 3, line = 0.05, cex = 0.55, col = ink, font = 2)
  mtext("persistent aggregate", side = 1, line = 0.0, cex = 0.45, col = "grey35")
  # right: screening flow and design rule
  par(mar = c(0.3, 0.4, 0.3, 0.2))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  box_txt <- function(y, h, lab, fill, col = ink, cex = 0.5, font = 1) {
    rect(0.03, y - h / 2, 0.97, y + h / 2, col = fill, border = NA)
    text(0.5, y, lab, cex = cex, col = col, font = font)
  }
  box_txt(0.88, 0.2, "28,557 single-Cys\npeptides, paired CG-MD", "grey92")
  arrows(0.5, 0.775, 0.5, 0.715, length = 0.03, lwd = 0.8, col = "grey40")
  box_txt(0.61, 0.2, "contact networks:\nΔEdge, NHM, transformer", "#dfe7f2")
  arrows(0.5, 0.505, 0.5, 0.445, length = 0.03, lwd = 0.8, col = "grey40")
  box_txt(0.23, 0.42, "", blue)
  text(0.5, 0.38, "design rule", cex = 0.52, col = "white", font = 2)
  text(0.5, 0.29, "acidic/polar N-terminus", cex = 0.44, col = "white")
  text(0.5, 0.20, "small/polar internal residues", cex = 0.44, col = "white")
  text(0.5, 0.11, "no aromatics", cex = 0.44, col = "white")
}

ragg::agg_png(file.path(out, "toc_graphic.png"), width = 3.25, height = 1.75, units = "in", res = 600)
draw_toc(); dev.off()
grDevices::cairo_pdf(file.path(out, "toc_graphic.pdf"), width = 3.25, height = 1.75)
draw_toc(); dev.off()
cat("done\n")
