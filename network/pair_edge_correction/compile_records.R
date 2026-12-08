# Combine per-task cleanup records into the affected-sequence list.
r <- do.call(rbind, lapply(list.files("records", full.names = TRUE), read.csv))
write.csv(r[order(r$peptide_length, r$C_position, r$seq), ], "monomer_pair_edge_cleanup_record.csv", row.names = FALSE)
aff <- r[r$status == "cleaned", c("seq", "peptide_length", "C_position")]
write.csv(aff[order(aff$peptide_length, aff$C_position, aff$seq), ], "affected_monomer_sequences.csv", row.names = FALSE)
cat("files:", nrow(r), "\n"); print(table(paste(r$peptide_length, "C", r$C_position), r$status))
cat("\nmean real pair contacts kept per frame (cleaned files):\n"); print(summary(r$mean_real_pair_contacts_kept))
