# Real-space aggregation networks: peptides at their centre of mass in the representative frame (x-y projection),
# aggregates made whole across the periodic boundary, largest aggregate centred. Provides read_frame(), unwrap() and draw()
# for figures/fig3_stats_networks.R and figures/toc_graphic.R.
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressMessages({library(igraph); library(ragg)})
out <- file.path(REPO, "data/graphs")
res <- readRDS(file.path(out, "representative_graphs.rds"))
aa3 <- c("ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL")
pair_keys <- seq(1, 299, 2) * 1000 + seq(2, 300, 2)
rows <- list(
  list(label = "Strong\ndipeptides", seqs = c("CH", "YC", "CY")),
  list(label = "Strong\ntripeptides", seqs = c("CAS", "CAT", "CGQ")),
  list(label = "Strong\ntetrapeptides", seqs = c("CAAA", "INAC", "QAGC")),
  list(label = "Fluid or\nfragmented", seqs = c("SC", "CAV", "CANN")),
  list(label = "F/W-rich,\nno gain", seqs = c("CW", "CFF", "WCFF")),
  list(label = "Non-\naggregating", seqs = c("EC", "DAC", "EEAC")))

read_frame <- function(f) {
  l <- readLines(f); n <- as.integer(l[2]); a <- l[3:(n + 2)]
  rn <- trimws(substr(a, 6, 10)); pep <- which(rn %in% aa3)
  stopifnot(length(pep) %% 300 == 0, all(diff(pep) == 1))
  xyz <- cbind(as.numeric(substr(a, 21, 28)), as.numeric(substr(a, 29, 36)), as.numeric(substr(a, 37, 44)))[pep, ]
  box <- as.numeric(strsplit(trimws(l[n + 3]), "\\s+")[[1]])[1:3]
  chain <- rep(1:300, each = length(pep) / 300)
  com <- t(sapply(1:300, function(k) {
    p <- xyz[chain == k, , drop = FALSE]; d <- sweep(p, 2, p[1, ]); d <- d - sweep(round(sweep(d, 2, box, "/")), 2, box, "*")
    (p[1, ] + colMeans(d)) %% box
  }))
  list(com = com, box = box)
}
mic <- function(d, box) d - sweep(round(sweep(d, 2, box, "/")), 2, box, "*")
unwrap <- function(com, g, box) {
  pos <- com; memb <- components(g)$membership
  for (cid in unique(memb)) {
    v <- which(memb == cid); if (length(v) == 1) next
    b <- bfs(g, root = v[1], unreachable = FALSE, parent = TRUE, order = TRUE)
    ord <- as.integer(b$order[!is.na(b$order)]); fa <- as.integer(b$parent)
    for (u in ord[-1]) pos[u, ] <- pos[fa[u], ] + mic(com[u, , drop = FALSE] - com[fa[u], , drop = FALSE], box)
  }
  big <- which.max(tabulate(memb))
  pos <- sweep(pos, 2, box / 2 - colMeans(pos[memb == big, , drop = FALSE]), "+")
  for (cid in unique(memb)) {
    v <- which(memb == cid); c0 <- colMeans(pos[v, , drop = FALSE])
    pos[v, ] <- sweep(pos[v, , drop = FALSE], 2, floor(c0 / box) * box, "-")
  }
  pos
}
draw <- function(fr, keys, state) {
  box <- fr$box
  g <- make_empty_graph(300, directed = FALSE)
  if (length(keys)) g <- add_edges(g, rbind(keys %/% 1000, keys %% 1000))
  cs <- components(g); big <- cs$membership == which.max(cs$csize)
  pos <- unwrap(fr$com, g, box)
  pad <- 0.18 * box[1]
  plot(NA, xlim = c(-pad, box[1] + pad), ylim = c(-pad, box[2] + pad), asp = 1, axes = FALSE, xlab = "", ylab = "")
  rect(0, 0, box[1], box[2], border = "grey80", lwd = 0.5, lty = 2)
  i <- keys %/% 1000; j <- keys %% 1000; ss <- state == "dimer" & keys %in% pair_keys
  d <- pos[j, 1:2, drop = FALSE] - pos[i, 1:2, drop = FALSE]
  wrapped <- abs(d[, 1]) > box[1] / 2 | abs(d[, 2]) > box[2] / 2
  d[wrapped, ] <- mic(d[wrapped, , drop = FALSE], box[1:2])
  ecol <- ifelse(ss, "#d9822b", adjustcolor("#6f6f6f", 0.55)); ew <- ifelse(ss, 0.8, 0.35)
  segments(pos[i, 1], pos[i, 2], pos[i, 1] + d[, 1], pos[i, 2] + d[, 2], col = ecol, lwd = ew)
  o <- order(pos[, 3])
  points(pos[o, 1], pos[o, 2], pch = 16, cex = 0.28,
         col = ifelse(big[o] & max(cs$csize) > 2, "#2a5c9a", "#a9c1de"))
  c(contacts = sum(!ss), largest = max(cs$csize), spans = sum(wrapped) > 0)
}

make_fig <- function(which, file, subtitle) {
  agg_png(file.path(out, file), width = 7.2, height = 8.6, units = "in", res = 300)
  layout(matrix(1:36, nrow = 6, byrow = TRUE))
  par(oma = c(0.2, 5.2, 2.4, 0.2), mar = c(0.7, 0.1, 0.9, 0.1))
  for (r in rows) for (s in r$seqs) for (st in c("monomer", "dimer")) {
    fr <- read_frame(file.path(out, "realspace/frames", paste0(s, "_", st, "_a.gro")))
    info <- draw(fr, res[[s]][[st]][[which]], st)
    if (st == "monomer") mtext(sprintf("%s  ΔEdge %+.2f", s, res[[s]]$dEdge), side = 3, line = 0.05, adj = 0.02, cex = 0.5, font = 2)
    mtext(sprintf("%d contacts | largest %d%s", info["contacts"], info["largest"], if (info["spans"]) " | spans box" else ""),
          side = 1, line = -0.05, cex = 0.36, col = "grey30")
  }
  at <- 1 - (seq_along(rows) - 0.5) / length(rows)
  for (k in seq_along(rows)) mtext(rows[[k]]$label, side = 2, outer = TRUE, at = at[k], line = 0.8, cex = 0.6, font = 2)
  mtext(rep(c("monomer", "dimer"), 3), side = 3, outer = TRUE, at = (seq_len(6) - 0.5) / 6, line = 0.05, cex = 0.48, col = "grey30")
  mtext(subtitle, side = 3, outer = TRUE, line = 1.1, cex = 0.52, col = "grey20")
  dev.off()
}
make_fig("representative", "fig_realspace_tiers_representative.png",
         "Representative frame in real space: peptide centres of mass (x-y), aggregates made whole; dashed = box; orange = S-S")
make_fig("median", "fig_realspace_tiers_median.png",
         "Persistent contacts (> 50% of final-half frames) on representative-frame positions; dashed = box; orange = S-S")
cat("done\n")
