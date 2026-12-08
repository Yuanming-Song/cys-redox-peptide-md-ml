source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
base <- file.path(REPO, "external/edgelist")
out <- NULL
for (L in c("Dipeptide", "Tripeptide", "Tetrapeptide")) {
  f <- list.files(file.path(base, L, "monomer_orig_pairedges"), pattern = "\\.rda$")
  seq <- gsub("_", "", sub("\\.rda$", "", f))
  out <- rbind(out, data.frame(seq = seq, peptide_length = L, C_position = regexpr("C", seq),
    orig_path = file.path(base, L, "monomer_orig_pairedges", f), path = file.path(base, L, "monomer", f)))
}
write.table(out, "manifest.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(table(out$peptide_length, out$C_position))
