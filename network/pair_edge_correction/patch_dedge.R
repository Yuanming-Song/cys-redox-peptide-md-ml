source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# Patch dEdge with final-frame monomer edge counts from the cleaned edgelists.
# Dipeptides and tetrapeptides C2-C4 get new monomer_edges; tripeptides and tetrapeptide C1 keep
# their (already clean) values and serve as a consistency check.
base <- REPO
load(file.path(REPO, "data/network/edge_correlation_analyzed_data_orig_pairedges.rda"))
old <- all_peptide_data
fe <- do.call(rbind, lapply(list.files("final_edges", full.names = TRUE), read.csv))
stopifnot(nrow(fe) == nrow(old), all(fe$n_frames == 202))
fe$key <- paste(fe$peptide_length, fe$seq); old$key <- paste(old$peptide_length, old$seqname)
new_mon <- fe$monomer_final_edges[match(old$key, fe$key)]
fix <- old$peptide_length == "Dipeptide" | (old$peptide_length == "Tetrapeptide" & old$C_position != 1)

chk <- data.frame(group = ifelse(fix, "patched", "kept"), len = old$peptide_length, cpos = old$C_position,
                  diff = old$monomer_edges - new_mon)
cat("old monomer_edges - cleaned final-frame edges (patched groups expect ~150 minus real pair contacts; kept groups expect ~0):\n")
print(aggregate(diff ~ group + len + cpos, chk, function(v) c(min = min(v), median = median(v), max = max(v))))

all_peptide_data <- old
all_peptide_data$monomer_edges[fix] <- new_mon[fix]
all_peptide_data$dEdge <- (all_peptide_data$dimer_edges - all_peptide_data$monomer_edges) / 300
all_peptide_data$dEdge_gt1.5 <- factor(ifelse(all_peptide_data$dEdge > 1.5, "dEdge > 1.5", "dEdge ≤ 1.5"),
                                       levels = levels(old$dEdge_gt1.5))
all_peptide_data$key <- NULL
save(all_peptide_data, file = file.path(REPO, "data/network/edge_correlation_analyzed_data.rda"))

cmp <- data.frame(seqname = old$seqname, peptide_length = old$peptide_length, C_position = old$C_position,
                  patched = fix, monomer_edges_old = old$monomer_edges, monomer_edges_new = all_peptide_data$monomer_edges,
                  dimer_edges = old$dimer_edges, dEdge_old = old$dEdge, dEdge_new = all_peptide_data$dEdge)
write.csv(cmp, "dEdge_old_vs_new.csv", row.names = FALSE)
cat("\nmean dEdge by length/C position (old -> new):\n")
print(aggregate(cbind(dEdge_old, dEdge_new) ~ peptide_length + C_position, cmp, function(v) round(mean(v), 3)))
cat("\nfraction dEdge > 1 (old -> new):\n")
print(aggregate(cbind(dEdge_old > 1, dEdge_new > 1) ~ peptide_length, cmp, function(v) round(mean(v), 3)))
