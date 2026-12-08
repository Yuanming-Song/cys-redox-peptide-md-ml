# NHM PC scores vs assembly behaviour: final-frame network sufficient statistics (mon, dim, delta, closure fractions),
# final-50% organization metrics (levels in both states), final-50% topology fractions. Spearman rho, 28,557 sequences (full library).
source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
E0 <- file.path(REPO, "external/edgelist")
sc <- read.csv(file.path(REPO, "data/nhm/pca_interpret_full/pca_scores_pc1_5.csv"))
grab <- function(f) { e <- new.env(); load(f, e); fr <- e$final_results
  one <- function(lst, st) { x <- if (is.data.frame(lst)) lst else do.call(rbind, lst); x <- x[x$frame == max(x$frame), c("seqname", "stat_name", "value")]; x$state <- st; x }
  rbind(one(fr[[1]], "mon"), one(fr[[2]], "dim")) }
files <- c(file.path(E0, "Dipeptide/dipeptide_network_stats_single_node.rda"), file.path(E0, "Tripeptide/tripeptide_network_stats_single_node.rda"),
           file.path(E0, sprintf("Tetrapeptide/tetrapeptide_network_stats_C%d_single_node.rda", 1:4)))
s <- do.call(rbind, lapply(files, function(f) { cat("loading", basename(f), "\n"); grab(f) }))
s$seqname <- gsub("_", "", s$seqname); s <- s[!duplicated(s[, c("seqname", "stat_name", "state")]), ]
s$key <- paste(s$state, s$stat_name, sep = "_"); w <- reshape(s[, c("seqname", "key", "value")], idvar = "seqname", timevar = "key", direction = "wide")
names(w) <- sub("^value\\.", "", names(w))
st <- intersect(c("edges", "kstar2", "nsp1", "nsp2", "esp0", "esp1", "esp2", "cycle4"), sub("^mon_", "", grep("^mon_", names(w), value = TRUE)))
for (k in st) w[[paste0("d_", k)]] <- w[[paste0("dim_", k)]] - w[[paste0("mon_", k)]]
for (k in intersect(c("esp0", "esp1", "esp2"), st)) for (z in c("mon", "dim")) w[[paste0(z, "_", k, "_per_edge")]] <- w[[paste0(z, "_", k)]] / pmax(w[[paste0(z, "_edges")]], 1)
for (k in intersect(c("esp0", "esp1", "esp2"), st)) w[[paste0("d_", k, "_per_edge")]] <- w[[paste0("dim_", k, "_per_edge")]] - w[[paste0("mon_", k, "_per_edge")]]
a <- read.csv(file.path(REPO, "data/network/additional_states_last50/additional_states_last50_combined.csv")); a$sequence <- gsub("_", "", a$sequence)
met <- c("assortativity", "modularity", "n_communities_ge3", "core_max_k", "core_frac", "role_entropy", "role_polarization", "giant_component_frac", "state4_core_periphery")
am <- a[a$state == "monomer", c("sequence", met)]; ad <- a[a$state == "dimer", c("sequence", met)]
names(am)[-1] <- paste0("L50mon_", met); names(ad)[-1] <- paste0("L50dim_", met)
tp <- read.csv(file.path(REPO, "data/network/topology_last50/topology_fractions_last50.csv")); tp$sequence <- gsub("_", "", tp$sequence)
tp$key <- paste0("topo_", tp$state, "_", gsub("[ ,]+", "_", tp$topology)); tw <- reshape(tp[, c("sequence", "key", "fraction")], idvar = "sequence", timevar = "key", direction = "wide")
names(tw) <- sub("^fraction\\.", "", names(tw))
x <- merge(merge(merge(sc, w, by.x = "sequence", by.y = "seqname"), am, by = "sequence"), merge(ad, tw, by = "sequence"), by = "sequence")
cat("merged sequences:", nrow(x), "\n")
vars <- setdiff(names(x), c("sequence", paste0("PC", 1:5)))
vars <- vars[sapply(x[vars], function(v) is.numeric(v) && sd(v, na.rm = TRUE) > 0)]
r <- sapply(paste0("PC", 1:5), function(p) sapply(vars, function(v) suppressWarnings(cor(x[[p]], x[[v]], method = "spearman", use = "complete.obs"))))
out <- file.path(REPO, "data/nhm/pca_interpret_full")
write.csv(round(r, 3), file.path(out, "pca_score_assembly_spearman.csv"))
for (p in paste0("PC", 1:5)) { o <- sort(r[, p], decreasing = TRUE); cat("\n", p, " top +:", paste(sprintf("%s=%+.2f", names(head(o, 6)), head(o, 6)), collapse = "  "),
  "\n     top -:", paste(sprintf("%s=%+.2f", names(tail(o, 6)), tail(o, 6)), collapse = "  "), "\n") }
