# Final-frame undirected edge count of each cleaned monomer edgelist (the quantity used for dEdge).
args <- commandArgs(trailingOnly = TRUE)
m <- read.delim("manifest.tsv", stringsAsFactors = FALSE)
task <- as.integer(args[1]); n_tasks <- as.integer(args[2])
m <- m[seq_len(nrow(m)) %% n_tasks == task, ]
m$n_frames <- NA; m$monomer_final_edges <- NA
for (i in seq_len(nrow(m))) {
  load(m$path[i]); x <- edgelist[[length(edgelist)]]; x <- x[x[, 1] != x[, 2], , drop = FALSE]
  m$n_frames[i] <- length(edgelist)
  m$monomer_final_edges[i] <- length(unique(pmin(x[, 1], x[, 2]) * 1e5 + pmax(x[, 1], x[, 2])))
}
write.csv(m[, c("seq", "peptide_length", "C_position", "n_frames", "monomer_final_edges")],
          sprintf("final_edges/task_%02d.csv", task), row.names = FALSE)
