source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
base <- REPO; d <- file.path(REPO, "data/graphs/cases")
res <- readRDS(file.path(d, "representative_graphs.rds")); rows <- NULL
for (s in names(res)) for (st in c("monomer", "dimer")) {
  us <- paste(strsplit(s, "")[[1]], collapse = "_")
  sd <- file.path(REPO, "external/md/Tripeptide/MARTINI22", paste0("Tripeptide_", if (st == "monomer") "mon" else "dis", "_C", regexpr("C", s)), us)
  j <- res[[s]][[st]]$representative_frame
  rows <- rbind(rows, data.frame(id = paste(s, st, sep = "_"), gro = Sys.glob(file.path(sd, "*md*gro"))[1],
                                 xtc = Sys.glob(file.path(sd, "*md*xtc"))[1], fa = 198 + j, fb = 199 + j))
}
write.table(rows, file.path(d, "frames.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
