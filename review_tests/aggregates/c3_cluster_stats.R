source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# c3: cluster recruitment vs densification from peptide-level contact edge lists (final 50% of frames).
# Usage: Rscript c3_cluster_stats.R <task_id> <n_tasks>
# Monomer graph: 300 peptide nodes. Dimer graph (single_node files): 300 chain nodes, partners = (2k-1, 2k);
# the (2k-1,2k) edge is the covalent/intra-dimer edge (always present, 150 per frame) and cannot be split into
# covalent vs intra-dimer non-covalent contact in a binary edge list; all other edges are inter-dimer.
suppressMessages({library(igraph)})
args <- commandArgs(trailingOnly = TRUE); task <- as.integer(args[1]); ntask <- as.integer(args[2])
E <- file.path(REPO, "external/edgelist/")
OUT <- file.path(REPO, "data/review_tests/aggregates/parts/")
dir.create(OUT, showWarnings = FALSE)
src <- read.csv(file.path(REPO, "data/network/candidate_table_data/dedge_source.csv"))
src <- src[nchar(src$seqname) %in% c(3, 4), ]
src <- src[seq_len(nrow(src)) %% ntask == task, ]
N <- 300L
und <- function(m) { m <- m[, 1:2, drop = FALSE]; a <- pmin(m[, 1], m[, 2]); b <- pmax(m[, 1], m[, 2]); k <- a != b
  u <- unique(a[k] * 1000 + b[k]); cbind(u %/% 1000, u %% 1000) }
comp_stats <- function(ed, n) {
  g <- make_empty_graph(n, directed = FALSE); if (nrow(ed)) g <- add_edges(g, as.vector(t(ed)))
  cs <- components(g)$csize; c(Nw = sum(cs^2) / n, LCF = max(cs) / n, n_clusters_ge2 = sum(cs >= 2))
}
frame_mon <- function(m) {
  ed <- und(m); deg <- tabulate(ed, N); fc <- mean(deg > 0)
  c(E = nrow(ed) / N, free = 1 - fc, fc = fc, comp_stats(ed, N))
}
frame_dim <- function(m) {
  ed <- und(m); pair <- (ed[, 2] - ed[, 1] == 1) & (ed[, 1] %% 2 == 1)
  inter <- ed[!pair, , drop = FALSE]; deg <- tabulate(inter, N); fc <- mean(deg > 0)
  cs <- comp_stats(ed, N)                     # chain-level clusters incl. covalent partner
  ue <- unique(cbind((inter[, 1] + 1) %/% 2, (inter[, 2] + 1) %/% 2)); ue <- ue[ue[, 1] != ue[, 2], , drop = FALSE]
  cu <- comp_stats(ue, N / 2)                  # dimer-unit level (150 nodes)
  udeg <- tabulate(ue, N / 2)
  c(E = nrow(ed) / N, n_pair = sum(pair), E_inter = nrow(inter) / N, free = 1 - fc, fc = fc, cs,
    unit_free = mean(udeg == 0), unit_Nw = cu[["Nw"]], unit_LCF = cu[["LCF"]],
    inter_per_unit_contact = if (nrow(ue)) nrow(inter) / nrow(ue) else NA)
}
ld <- function(f) { e <- new.env(); load(f, envir = e); get("edgelist", envir = e) }
rows <- list()
for (i in seq_len(nrow(src))) {
  s <- src$seqname[i]; L <- nchar(s); us <- paste(strsplit(s, "")[[1]], collapse = "_")
  dir <- if (L == 3) "Tripeptide" else "Tetrapeptide"
  fm <- paste0(E, dir, "/monomer/", us, ".rda"); fd <- paste0(E, dir, "/dimer/", us, "_single_node.rda")
  if (!file.exists(fm) || !file.exists(fd)) { cat("MISSING", s, "\n"); next }
  r <- tryCatch({
    m <- ld(fm); d <- ld(fd); nm <- length(m); nd <- length(d)
    im <- (floor(nm / 2) + 1):nm; id <- (floor(nd / 2) + 1):nd
    M <- colMeans(do.call(rbind, lapply(m[im], function(x) frame_mon(as.matrix(x)))), na.rm = TRUE)
    D <- colMeans(do.call(rbind, lapply(d[id], function(x) frame_dim(as.matrix(x)))), na.rm = TRUE)
    lastm <- nrow(und(as.matrix(m[[nm]]))); lastd <- nrow(und(as.matrix(d[[nd]])))
    c(setNames(M, paste0("mon_", names(M))), setNames(D, paste0("dim_", names(D))),
      nframes_mon = nm, nframes_dim = nd, last_mon_edges = lastm, last_dim_edges = lastd)
  }, error = function(e) { cat("ERR", s, conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) rows[[length(rows) + 1]] <- data.frame(seqname = s, L = L, C_position = src$C_position[i], t(r))
  if (i %% 100 == 0) cat(i, "/", nrow(src), "\n")
}
out <- do.call(rbind, rows)
write.csv(out, sprintf("%sc3_part_%03d.csv", OUT, task), row.names = FALSE)
cat("WROTE", nrow(out), "\n")
