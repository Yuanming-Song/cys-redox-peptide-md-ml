# Contact networks, network statistics and Delta Edge for one sequence from its monomer and dimer MARTINI trajectories.
# Called by network/run_sequence.sh (see that script for the options). Paper definitions:
#   nodes      one node per peptide chain (300 per box); the dimer network also holds the disulfide (S-S) edges
#   contact    any two beads of different chains within 0.55 nm (network/lib/MARTINIcutoff.R)
#   frames     every saved frame from --first-frame to the end (paper: frames 200-401 of a 50 ns run);
#              with --monomer-gro/--dimer-gro, the single frame in each .gro file (released final frames)
#   Delta Edge (dimer edges - monomer edges) / number of chains, in the final frame; *_last50 columns use the mean
#              over the final 50% of the analysed frames
# Monomer networks contain intermolecular contacts only (the pair-edge correction of the paper is built in).
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))
suppressPackageStartupMessages({
  library(bio3d); library(SOMMD); library(Rcpp); library(doParallel); library(network); library(ergm)
})
a <- commandArgs(trailingOnly = TRUE)
opt <- list(seq = NA, monomer_dir = NA, dimer_dir = NA, monomer_gro = NA, dimer_gro = NA, out = NA, first_frame = NA, cores = NA)
for (i in seq(1, length(a), 2)) opt[[gsub("-", "_", sub("^--", "", a[i]))]] <- a[i + 1]
seq_ <- toupper(gsub("[_ ]", "", opt$seq)); U <- paste(strsplit(seq_, "")[[1]], collapse = "_")
ncores <- if (!is.na(opt$cores)) as.integer(opt$cores) else as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
registerDoParallel(cores = ncores)
for (f in c("getedge_base.R", "MARTINIcutoff.R", "getEdge.R", "extract_element.R", "find_contacts_for_residue.R"))
  source(file.path(REPO, "network/lib", f))

read_run <- function(d) {
  gro <- Sys.glob(file.path(d, "*_CG_md.gro")); xtc <- Sys.glob(file.path(d, "*_CG_md.xtc"))
  if (!length(gro)) gro <- Sys.glob(file.path(d, "*md*gro")); if (!length(xtc)) xtc <- Sys.glob(file.path(d, "*md*xtc"))
  if (!length(gro) || !length(xtc)) stop("no *md*.gro / *md*.xtc in ", d)
  read.trj(xtc[1], gro[1])
}
# One frame from a .gro file (for example external/MD/final_frames/<Length>/<state>/<SEQ>.gro). The box corner is added
# as one extra point after the peptides so that the box lengths taken from the coordinates equal the .gro box.
read_gro <- function(f) {
  l <- readLines(f); n <- as.integer(trimws(l[2])); a <- l[3:(n + 2)]
  box <- as.numeric(strsplit(trimws(l[n + 3]), "[[:space:]]+")[[1]])[1:3]
  top <- data.frame(resno = as.integer(substr(a, 1, 5)), resid = trimws(substr(a, 6, 10)), elety = trimws(substr(a, 11, 15)),
                    stringsAsFactors = FALSE)
  xyz <- cbind(as.numeric(substr(a, 21, 28)), as.numeric(substr(a, 29, 36)), as.numeric(substr(a, 37, 44)))
  xyz <- xyz - floor(sweep(xyz, 2, box, "/")) %*% diag(box)    # wrap into the box, as in the trajectory frames
  top <- rbind(top, data.frame(resno = 0L, resid = "BOX", elety = "BOX")); xyz <- rbind(xyz, box)
  list(coord = array(xyz, dim = c(nrow(xyz), 3, 1)), top = top)
}
edges_of <- function(sim, dimer) {
  nfr <- dim(sim$coord)[3]
  framei <<- if (!is.na(opt$first_frame)) as.integer(opt$first_frame) else max(1L, nfr %/% 2L)
  cat(sprintf("  %d frames; using frames %d-%d\n", nfr, framei, nfr))
  # monomer: one node per chain, contacts only; dimer: one node per chain plus the S-S edge of each dimer
  if (dimer) getEdge(sim, 1, TRUE) else getEdge(sim, 0, FALSE)
}
stats_of <- function(el) {
  n <- attr(el, "n"); el <- el[el[, 1] != el[, 2], , drop = FALSE]
  net <- network(el[, 1:2], directed = FALSE, loops = FALSE, matrix.type = "edgelist", num.vertices = n)
  summary(net ~ edges + kstar(2) + nsp(1) + nsp(2) + esp(0) + esp(1) + cycle(4))
}
res <- list()
for (st in c("monomer", "dimer")) {
  d <- if (st == "monomer") opt$monomer_dir else opt$dimer_dir
  g <- if (st == "monomer") opt$monomer_gro else opt$dimer_gro
  cat("==", seq_, st, "\n")
  if (!is.na(g)) opt$first_frame <- 1
  edgelist <- edges_of(if (!is.na(g)) read_gro(g) else read_run(d), st == "dimer")
  od <- file.path(opt$out, "edgelists", st); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  save(edgelist, file = file.path(od, paste0(U, if (st == "dimer") "_single_node" else "", ".rda")))
  m <- length(edgelist); last <- (m %/% 2 + 1):m
  s_fin <- stats_of(edgelist[[m]])
  e_last <- mean(sapply(edgelist[last], function(x) stats_of(x)[["edges"]]))
  res[[st]] <- list(stats = s_fin, edges_last50 = e_last, n = attr(edgelist[[1]], "n"), frames = m)
}
n <- res$monomer$n
row <- data.frame(seqname = seq_, peptide_length = nchar(seq_), C_position = regexpr("C", seq_)[1],
                  n_chains = n, n_frames = res$monomer$frames,
                  monomer_edges = res$monomer$stats[["edges"]], dimer_edges = res$dimer$stats[["edges"]])
row$dEdge <- (row$dimer_edges - row$monomer_edges) / n
row$monomer_edges_last50 <- res$monomer$edges_last50; row$dimer_edges_last50 <- res$dimer$edges_last50
row$dEdge_last50 <- (row$dimer_edges_last50 - row$monomer_edges_last50) / n
for (st in c("monomer", "dimer")) for (k in names(res[[st]]$stats)) row[[paste0(st, "_", gsub("[()]", "", k))]] <- res[[st]]$stats[[k]]
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
write.csv(row, file.path(opt$out, paste0(seq_, "_network.csv")), row.names = FALSE)
print(row[, c("seqname", "monomer_edges", "dimer_edges", "dEdge", "dEdge_last50")])
