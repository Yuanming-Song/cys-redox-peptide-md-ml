#!/usr/bin/env Rscript
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# Network organization metrics over the final 50% of each trajectory (frames floor(n/2)+1 .. n).
# Metric functions are taken unchanged from additional_states_pair_analysis.R; each metric (and each 0/1 state flag)
# is computed per frame and averaged over frames, so flags become the fraction of frames flagged.
# Usage: Rscript additional_states_last50_analysis.R <monomer_rda> <dimer_rda> <label> <out_csv> [n_chunks chunk_id]
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4, 6))) stop('Usage: <monomer_rda> <dimer_rda> <label> <out_csv> [n_chunks chunk_id]')
monomer_file <- args[[1]]; dimer_file <- args[[2]]; label <- args[[3]]; out_csv <- args[[4]]
n_chunks <- if (length(args) == 6) as.integer(args[[5]]) else 1L
chunk_id <- if (length(args) == 6) as.integer(args[[6]]) else 0L

src <- readLines(file.path(REPO, "network/analysis/additional_states_pair_analysis.R"))
keep <- src[1:(grep('^monomer <- load_edgelist', src) - 1)]
keep <- keep[!grepl('^args <- |^if \\(length\\(args\\)|^(monomer|dimer)_file <- args|^label <- args|^out_csv <- args', keep)]
eval(parse(text = keep))

add_flags <- function(out) out %>% mutate(
  state2_assortative = ifelse(!is.na(assortativity) & assortativity >= 0.10, 1L, 0L),
  state2_disassortative = ifelse(!is.na(assortativity) & assortativity <= -0.10, 1L, 0L),
  state3_modular = ifelse(!is.na(modularity) & modularity >= 0.30 & !is.na(n_communities) & n_communities >= 2, 1L, 0L),
  state4_core_periphery = ifelse(!is.na(core_frac) & core_frac <= 0.40 & !is.na(core_max_k) & core_max_k >= 3, 1L, 0L),
  state5_role_polarized = ifelse(!is.na(role_polarization) & role_polarization >= 0.35, 1L, 0L))

frame_matrix <- function(y) {
  if (is.null(y)) return(NULL)
  if (is.data.frame(y)) y <- as.matrix(y)
  if (!is.matrix(y) || ncol(y) < 2 || nrow(y) == 0) return(NULL)
  y[, 1:2, drop = FALSE]
}

summarize_traj <- function(traj) {
  if (!is.list(traj) || length(traj) == 0) return(NULL)
  n <- length(traj); idx <- (floor(n / 2) + 1):n
  per <- bind_rows(lapply(idx, function(k) { e <- frame_matrix(traj[[k]]); if (is.null(e)) NULL else compute_metrics(e) }))
  if (nrow(per) == 0) return(NULL)
  per <- add_flags(per)
  res <- as.data.frame(lapply(per, function(v) mean(v, na.rm = TRUE)))
  res$n_frames <- nrow(per); res$n_frames_total <- n
  res
}

monomer <- load_edgelist(monomer_file); dimer <- load_edgelist(dimer_file)
common <- sort(intersect(names(monomer), names(dimer)))
common <- common[(seq_along(common) - 1L) %% n_chunks == chunk_id]
monomer <- monomer[common]; dimer <- dimer[common]; invisible(gc())
cat('=== ', label, ' chunk ', chunk_id, '/', n_chunks, ': ', length(common), ' sequences\n', sep = '')
t0 <- Sys.time(); rows <- vector('list', 2 * length(common)); j <- 0L
for (s in common) for (state in c('monomer', 'dimer')) {
  r <- summarize_traj(if (state == 'monomer') monomer[[s]] else dimer[[s]])
  if (is.null(r)) { cat('SKIP', s, state, '\n'); next }
  j <- j + 1L
  rows[[j]] <- cbind(data.frame(source_label = label, sequence = s, state = state, stringsAsFactors = FALSE), r)
  if (j %% 100 == 0) cat(j, 'trajectories,', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), 'min\n')
}
out <- bind_rows(rows[seq_len(j)])
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write_csv(out, out_csv)
cat('WROTE', nrow(out), 'rows to', out_csv, 'in', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), 'min\n')
