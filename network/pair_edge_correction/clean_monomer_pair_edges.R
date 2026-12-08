# Remove the artificial (2k-1, 2k) "disulfide" edges that getedge_base.R appended to monomer edgelists
# when run with single_node = TRUE. getedge_base writes real contacts first (forward block, then the
# reversed block) and appends the pair edges not already present after them, so the artificial edges
# are the trailing pair-edge block; real contacts between paired peptides are kept.
# A file is flagged affected only if every frame contains all n/2 pair edges and every frame splits
# cleanly into a symmetric real block + trailing block of pair edges.
# Usage: Rscript clean_monomer_pair_edges.R <manifest> <task_id> <n_tasks>
args <- commandArgs(trailingOnly = TRUE)
manifest <- read.delim(args[1], stringsAsFactors = FALSE)
task <- as.integer(args[2]); n_tasks <- as.integer(args[3])
rows <- manifest[seq_len(nrow(manifest)) %% n_tasks == (task %% n_tasks), ]

is_pair <- function(m) abs(m[, 1] - m[, 2]) == 1 & pmin(m[, 1], m[, 2]) %% 2 == 1

split_frame <- function(m, n_pairs) {
  N <- nrow(m); p <- is_pair(m)
  r <- rle(rev(p)); t <- if (r$values[1]) r$lengths[1] else 0
  for (k in seq(t, 0, by = -1)) {
    if ((N - k) %% 2) next
    h <- (N - k) / 2
    real <- m[seq_len(N - k), , drop = FALSE]
    if (h > 0 && !all(real[(h + 1):(2 * h), 1:2] == real[1:h, c(2, 1)])) next
    app <- m[seq_len(k) + (N - k), , drop = FALSE]
    key <- function(x) pmin(x[, 1], x[, 2]) * 100000 + pmax(x[, 1], x[, 2])
    real_pairs <- unique(key(real[is_pair(real), , drop = FALSE]))
    app_pairs <- unique(key(app))
    if (length(intersect(real_pairs, app_pairs)) == 0 && length(union(real_pairs, app_pairs)) == n_pairs)
      return(list(ok = TRUE, k = k, real = real, real_pair_contacts = length(real_pairs)))
  }
  list(ok = FALSE)
}

rec <- vector("list", nrow(rows))
for (i in seq_len(nrow(rows))) {
  r <- rows[i, ]
  src <- r$orig_path; dst <- r$path
  res <- tryCatch({
    load(src)
    n <- attr(edgelist[[1]], "n"); n_pairs <- n / 2
    keyp <- function(m) { q <- m[is_pair(m), , drop = FALSE]; length(unique(pmin(q[, 1], q[, 2]))) }
    all_pairs <- sapply(edgelist, keyp) == n_pairs
    status <- "unchanged"; removed <- 0; kept_pair <- NA; bad <- 0
    if (all(all_pairs)) {
      sp <- lapply(edgelist, split_frame, n_pairs = n_pairs)
      ok <- sapply(sp, `[[`, "ok")
      if (all(ok)) {
        removed <- sum(sapply(sp, `[[`, "k")) / 2
        kept_pair <- mean(sapply(sp, `[[`, "real_pair_contacts"))
        edgelist <- lapply(sp, function(s) { x <- s$real; attr(x, "n") <- n; x })
        status <- "cleaned"
      } else { status <- "irregular"; bad <- sum(!ok) }
    } else if (any(all_pairs)) status <- "partial_all_pairs_frames"
    if (status == "cleaned") save(edgelist, file = dst) else file.copy(src, dst, overwrite = TRUE, copy.date = TRUE)
    data.frame(status = status, n_frames = length(edgelist), frames_with_all_pairs = sum(all_pairs),
               undirected_pair_edges_removed_total = removed, mean_real_pair_contacts_kept = kept_pair,
               irregular_frames = bad)
  }, error = function(e) data.frame(status = paste("error:", conditionMessage(e)), n_frames = NA,
       frames_with_all_pairs = NA, undirected_pair_edges_removed_total = NA,
       mean_real_pair_contacts_kept = NA, irregular_frames = NA))
  rec[[i]] <- cbind(r[, c("seq", "peptide_length", "C_position", "path")], res)
}
write.csv(do.call(rbind, rec), sprintf("records/task_%03d.csv", task), row.names = FALSE)
