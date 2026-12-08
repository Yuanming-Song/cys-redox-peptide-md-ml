#!/usr/bin/env Rscript

# Topology fractions over the final 50% of each trajectory (frames floor(n/2)+1 .. n), monomer and dimer (single node).
# Same classification rules as Network_stat/fibril_assay.R, vectorized over nodes; per-frame fractions are computed on
# all N_NODES peptides and then averaged over frames.
# Usage: Rscript topology_last50_analysis.R <monomer_rda> <dimer_single_node_rda> <label> <output_csv> [n_chunks chunk_id]

source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(orca)
})

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4, 6))) {
  stop('Usage: Rscript topology_last50_analysis.R <monomer_rda> <dimer_rda> <label> <output_csv> [n_chunks chunk_id]')
}
monomer_file <- args[[1]]; dimer_file <- args[[2]]; label <- args[[3]]; out_csv <- args[[4]]
n_chunks <- if (length(args) == 6) as.integer(args[[5]]) else 1L
chunk_id <- if (length(args) == 6) as.integer(args[[6]]) else 0L
n_nodes <- as.integer(Sys.getenv('N_NODES', '300'))
topology_types <- c('1-ribbon', '2-ribbon', '1,2 2-ribbon', 'double 1,2 2-ribbon', '3-prism')

classify_frame <- function(edge) {
  if (is.data.frame(edge)) edge <- as.matrix(edge)
  edge <- edge[, 1:2, drop = FALSE]
  edge <- edge[edge[, 1] != edge[, 2], , drop = FALSE]
  edge <- unique(cbind(pmin(edge[, 1], edge[, 2]), pmax(edge[, 1], edge[, 2])))
  storage.mode(edge) <- 'integer'
  member <- matrix(0, nrow = n_nodes, ncol = length(topology_types), dimnames = list(NULL, topology_types))
  if (nrow(edge) == 0) return(colMeans(member))
  od <- count5(edge)
  O <- function(k) od[, k + 1]
  r1 <- O(15) == 2 & O(16) == 2 & O(8) == 0 & O(7) == 0
  r2 <- O(15) == 12 & O(16) == 12 & O(37) == 4
  r12 <- (O(59) == 1 & O(60) == 1 & O(13) == 1) |
    (O(45) == 2 & O(46) == 2 & O(47) == 2 & O(48) == 4 & O(61) == 1 & O(60) == 2 & O(59) == 2)
  rd12 <- (O(67) == 4 & O(66) == 4 & O(65) == 2) | (O(67) == 0 & O(66) == 2 & O(65) == 1)
  rp3 <- O(53) == 4 & O(52) == 2 & O(51) == 4 & O(38) == 4 & O(37) == 8 & O(36) == 4 & O(35) == 4 & O(33) == 1
  k <- seq_len(nrow(od))
  member[k, ] <- cbind(r1, r2, r12, rd12, rp3)
  colMeans(member)
}

summarize_traj <- function(traj) {
  if (!is.list(traj) || length(traj) == 0) return(NULL)
  n <- length(traj)
  idx <- (floor(n / 2) + 1):n
  fr <- do.call(rbind, lapply(traj[idx], classify_frame))
  data.frame(topology = topology_types, fraction = colMeans(fr), fraction_max = apply(fr, 2, max),
             frac_frames_nonzero = colMeans(fr > 0), n_frames = length(idx), n_frames_total = n,
             stringsAsFactors = FALSE)
}

load_edgelist <- function(path) {
  env <- new.env(); load(path, envir = env); get('edgelist', envir = env)
}

cat('=== Job Label:', label, ' chunk', chunk_id, 'of', n_chunks, '===\n')
monomer <- load_edgelist(monomer_file)
dimer <- load_edgelist(dimer_file)
common <- sort(intersect(names(monomer), names(dimer)))
common <- common[(seq_along(common) - 1L) %% n_chunks == chunk_id]
monomer <- monomer[common]; dimer <- dimer[common]; invisible(gc())
cat('Sequences in this chunk:', length(common), '\n')

t0 <- Sys.time()
records <- vector('list', 2 * length(common)); j <- 0L
for (s in common) {
  for (state in c('monomer', 'dimer')) {
    res <- summarize_traj(if (state == 'monomer') monomer[[s]] else dimer[[s]])
    if (is.null(res)) next
    j <- j + 1L
    records[[j]] <- cbind(data.frame(source_label = label, sequence = s, state = state, stringsAsFactors = FALSE), res)
  }
  if (j %% 200 == 0) cat(j, 'trajectories,', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), 'min\n')
}
out <- bind_rows(records[seq_len(j)])
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write_csv(out, out_csv)
cat('Wrote', nrow(out), 'rows to', out_csv, 'in', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), 'min\n')
