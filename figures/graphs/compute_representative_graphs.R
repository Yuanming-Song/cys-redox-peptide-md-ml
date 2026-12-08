source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# Representative aggregation networks for Figure 3 and the TOC graphic.
# For each sequence and state, over the final 50% of frames:
#   median graph = edges present in > 50% of frames (Hamming median of labeled graphs)
#   medoid frame = sampled frame with smallest Hamming distance to the median graph
# representative frame = frame whose edge count is closest to the window median edge count
#   (ties broken by Hamming distance to the median graph); the Hamming medoid itself is also kept,
#   but for sparse, transient monomer networks it collapses onto the sparsest frame.
# Monomer edgelists are the files after the pair-edge correction (network/pair_edge_correction).
# Dimer graphs are the single_node (one node per chain) networks incl. the 150 S-S edges.
# Run with: module load R/4.5.2; Rscript compute_representative_graphs.R

base <- REPO
outdir <- file.path(REPO, "data/graphs")
n_nodes <- 300

seqs <- data.frame(
  seq = c("CH", "YC", "CY", "CAS", "CAT", "CGQ", "CAAA", "INAC", "QAGC",
          "SC", "CAV", "CANN",
          "CW", "CFF", "WCFF",
          "EC", "DAC", "EEAC"),
  class = c(rep("strong", 9), rep("fluid_or_fragmented", 3), rep("FW_no_gain", 3), rep("non_aggregating", 3)),
  stringsAsFactors = FALSE
)

len_dir <- c("2" = "Dipeptide", "3" = "Tripeptide", "4" = "Tetrapeptide")
pair_keys <- seq(1, n_nodes - 1, 2) * 1000 + seq(2, n_nodes, 2)

edge_keys <- function(m) {
  m <- m[m[, 1] != m[, 2], , drop = FALSE]
  unique(pmin(m[, 1], m[, 2]) * 1000 + pmax(m[, 1], m[, 2]))
}
load_el <- function(f) { load(f); edgelist }

dedge <- read.csv(file.path(REPO, "data/network/candidate_table_data/dedge_source.csv"))

res <- list()
for (i in seq_len(nrow(seqs))) {
  s <- seqs$seq[i]
  ldir <- file.path(REPO, "external/edgelist", len_dir[as.character(nchar(s))])
  ps <- paste(strsplit(s, "")[[1]], collapse = "_")
  el <- list(
    monomer = lapply(load_el(file.path(ldir, "monomer", paste0(ps, ".rda"))), edge_keys),
    dimer = lapply(load_el(file.path(ldir, "dimer", paste0(ps, "_single_node.rda"))), edge_keys)
  )
  out <- list(seq = s, class = seqs$class[i])
  for (st in names(el)) {
    k <- el[[st]]
    nf <- length(k)
    win <- (floor(nf / 2) + 1):nf
    cnt <- table(unlist(k[win]))
    med <- as.numeric(names(cnt)[cnt > length(win) / 2])
    ham <- sapply(k[win], function(e) length(e) + length(med) - 2 * length(intersect(e, med)))
    mf <- win[max(which(ham == min(ham)))]
    ne <- sapply(k[win], length)
    dn <- abs(ne - median(ne))
    cand <- which(dn == min(dn))
    rf <- win[cand[which.min(ham[cand])]]
    out[[st]] <- list(
      median = med, medoid = k[[mf]], medoid_frame = mf, medoid_hamming = min(ham),
      representative = k[[rf]], representative_frame = rf, window_median_edges = median(ne),
      edge_freq = setNames(as.numeric(cnt) / length(win), names(cnt)),
      final_edges = length(k[[nf]]),
      window_mean_edges = mean(sapply(k[win], length)),
      n_frames = nf, window = range(win)
    )
  }
  ref <- dedge[dedge$seqname == s, ]
  out$ref_monomer_edges <- ref$monomer_edges
  out$ref_dimer_edges <- ref$dimer_edges
  out$dEdge <- ref$dEdge
  cat(sprintf("%-5s %-16s final edges mon %4d (ref %4d)  dim %4d (ref %4d) | median %4d/%4d medoid f%d %4d/%4d f%d\n",
              s, out$class, out$monomer$final_edges, ref$monomer_edges,
              out$dimer$final_edges, ref$dimer_edges,
              length(out$monomer$median), length(out$dimer$median),
              out$monomer$medoid_frame, length(out$monomer$medoid),
              length(out$dimer$medoid), out$dimer$medoid_frame))
  res[[s]] <- out
}

saveRDS(res, file.path(outdir, "representative_graphs.rds"))
summ <- do.call(rbind, lapply(res, function(r) data.frame(
  seq = r$seq, class = r$class, dEdge = r$dEdge,
  mon_final = r$monomer$final_edges, dim_final = r$dimer$final_edges,
  mon_ref = r$ref_monomer_edges, dim_ref = r$ref_dimer_edges,
  mon_window_mean = r$monomer$window_mean_edges, dim_window_mean = r$dimer$window_mean_edges,
  mon_median = length(r$monomer$median), dim_median = length(r$dimer$median),
  mon_medoid = length(r$monomer$medoid), dim_medoid = length(r$dimer$medoid),
  mon_medoid_frame = r$monomer$medoid_frame, dim_medoid_frame = r$dimer$medoid_frame,
  mon_medoid_hamming = r$monomer$medoid_hamming, dim_medoid_hamming = r$dimer$medoid_hamming,
  mon_rep = length(r$monomer$representative), dim_rep = length(r$dimer$representative),
  mon_rep_frame = r$monomer$representative_frame, dim_rep_frame = r$dimer$representative_frame)))
write.csv(summ, file.path(outdir, "representative_graphs_summary.csv"), row.names = FALSE)
cat("all final-frame edge counts match dEdge source:",
    all(summ$mon_final == summ$mon_ref & summ$dim_final == summ$dim_ref), "\n")
