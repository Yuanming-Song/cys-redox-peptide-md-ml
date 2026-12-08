source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# Per-frame unique-edge counts (rows/2) for monomer & dimer(single_node) edgelists, frames 1..202
args <- commandArgs(TRUE); task <- as.integer(args[1]); ntask <- as.integer(args[2])
E <- file.path(REPO, "external/edgelist")
s <- read.csv(file.path(REPO, "data/review_tests/noise_floor/sample.csv"))
idx <- which((seq_len(nrow(s)) - 1) %% ntask == task - 1)
out <- list()
for (i in idx) {
  sq <- s$seqname[i]; L <- s$peptide_length[i]; u <- paste(strsplit(sq, "")[[1]], collapse = "_")
  for (st in c("monomer", "dimer")) {
    f <- file.path(E, L, st, if (st == "dimer") paste0(u, "_single_node.rda") else paste0(u, ".rda"))
    if (!file.exists(f)) { cat("missing", f, "\n"); next }
    edgelist <- NULL; load(f)
    n <- sapply(edgelist, function(e) if (is.null(e)) NA else nrow(e) / 2)
    out[[length(out) + 1]] <- data.frame(seqname = sq, state = st, frame = seq_along(n), n_edges = n)
  }
}
write.csv(do.call(rbind, out), sprintf(file.path(REPO, "data/review_tests/noise_floor/parts/part_%02d.csv"), task), row.names = FALSE)
cat("done", length(idx), "\n")
