source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# ============================================================================
# Edge Correlation Data Analysis Script
# This script loads and processes network statistics data for dipeptides,
# tripeptides, and tetrapeptides, then saves the analyzed data ready for plotting.
# ============================================================================

# Function to get position of C
get_C_position <- function(seq) {
  seq_chars <- strsplit(seq, "")[[1]]
  return(which(seq_chars == "C"))
}
single_node<-TRUE
# ============================================================================
# Load and Process Dipeptide Data
# ============================================================================
if (loadnetstat && !exists("combined_df_ddedge_dipep")) {
  #Load the network stats data
  load(file.path(REPO, "external/network/statistics/Dipeptide/dipeptide_network_stats_single_node.rda"))
  
  # Combine monomer and dimer data
  combined_df_ddedge_dipep_mon<-c()
  state<-"monomer"
  for (i in 1:(length(final_results[[1]]))) {
    combined_df_ddedge_dipep_mon<-rbind(combined_df_ddedge_dipep_mon,final_results[[1]][[i]])
  }
  combined_df_ddedge_dipep_mon<-cbind(combined_df_ddedge_dipep_mon,state)
  
  combined_df_ddedge_dipep_dim<-c()
  state<-"dimer"
  for (i in 1:length(final_results[[2]])) {
    combined_df_ddedge_dipep_dim<-rbind(combined_df_ddedge_dipep_dim,final_results[[2]][[i]])
  }
  combined_df_ddedge_dipep_dim<-cbind(combined_df_ddedge_dipep_dim,state)
  combined_df_ddedge_dipep <- rbind(combined_df_ddedge_dipep_dim, combined_df_ddedge_dipep_mon)
}

# Process dipeptide edge data
if (exists("combined_df_ddedge_dipep")) {
  edge_data_di <- combined_df_ddedge_dipep[combined_df_ddedge_dipep$stat_name == "edges" & 
                                           combined_df_ddedge_dipep$frame == max(combined_df_ddedge_dipep$frame), ]
  
  means_di <- aggregate(value ~ seqname + state, data = edge_data_di, FUN = mean)
  wide_di <- reshape(means_di, 
                     idvar = "seqname", 
                     timevar = "state", 
                     direction = "wide")
  colnames(wide_di) <- c("seqname", "dimer_edges", "monomer_edges")
  
  wide_di$C_position <- sapply(wide_di$seqname, get_C_position)
  wide_di$dEdge <- (wide_di$dimer_edges - wide_di$monomer_edges) / 300
  wide_di$dEdge_gt1.5 <- ifelse(wide_di$dEdge > 1.5, "dEdge > 1.5", "dEdge ≤ 1.5")
  wide_di$dEdge_gt1.5 <- factor(wide_di$dEdge_gt1.5, levels = c("dEdge ≤ 1.5", "dEdge > 1.5"))
  wide_di$peptide_length <- "Dipeptide"
  wide_di$label <- wide_di$seqname
}

# ============================================================================
# Load and Process Tripeptide Data
# ============================================================================
if (loadnetstat && !exists("combined_df_ddedge_tripep")) {
  base_dir <- file.path(REPO, "external/network/statistics/Tripeptide")
    load(file.path(base_dir, "tripeptide_network_stats_single_node.rda"))
    combined_df_ddedge_tripep_mon<-c()
    state<-"monomer"
    for (i in 1:(length(final_results[[1]]))) {
      combined_df_ddedge_tripep_mon<-rbind(combined_df_ddedge_tripep_mon,final_results[[1]][[i]])
    }
    combined_df_ddedge_tripep_mon<-cbind(combined_df_ddedge_tripep_mon,state)
    
    combined_df_ddedge_tripep_dim<-c()
    state<-"dimer"
    for (i in 1:length(final_results[[2]])) {
      combined_df_ddedge_tripep_dim<-rbind(combined_df_ddedge_tripep_dim,final_results[[2]][[i]])
    }
    combined_df_ddedge_tripep_dim<-cbind(combined_df_ddedge_tripep_dim,state)

  combined_df_ddedge_tripep <- rbind(combined_df_ddedge_tripep_dim, combined_df_ddedge_tripep_mon)
}

# Process tripeptide edge data
if (exists("combined_df_ddedge_tripep")) {
  edge_data_tri <- combined_df_ddedge_tripep[combined_df_ddedge_tripep$stat_name == "edges" & 
                                             combined_df_ddedge_tripep$frame == max(combined_df_ddedge_tripep$frame), ]
  
  means_tri <- aggregate(value ~ seqname + state, data = edge_data_tri, FUN = mean)
  wide_tri <- reshape(means_tri, 
                      idvar = "seqname", 
                      timevar = "state", 
                      direction = "wide")
  colnames(wide_tri) <- c("seqname", "dimer_edges", "monomer_edges")
  
  wide_tri$C_position <- sapply(wide_tri$seqname, get_C_position)
  # Use 300 for dEdge calculation (consistent scaling)
  wide_tri$dEdge <- (wide_tri$dimer_edges - wide_tri$monomer_edges) / 300
  wide_tri$dEdge_gt1.5 <- ifelse(wide_tri$dEdge > 1.5, "dEdge > 1.5", "dEdge ≤ 1.5")
  wide_tri$dEdge_gt1.5 <- factor(wide_tri$dEdge_gt1.5, levels = c("dEdge ≤ 1.5", "dEdge > 1.5"))
  wide_tri$peptide_length <- "Tripeptide"
  wide_tri$label <- wide_tri$seqname
}

# ============================================================================
# Load and Process Tetrapeptide Data
# ============================================================================
if (loadnetstat && !exists("combined_df_netstat_tetra")) {
  combined_df_netstat_tetra <- data.frame()
  
  c_positions <- c(1,2,3,4)
  
  for(pos in c_positions) {
    rda_file <- paste0(file.path(REPO, "external/network/statistics/Tetrapeptide/tetrapeptide_network_stats_C"), pos, "_single_node.rda")
    if(file.exists(rda_file)) {
      load(rda_file)
      pos_data <- rbind(final_results[[1]], final_results[[2]])
      combined_df_netstat_tetra <- rbind(combined_df_netstat_tetra, pos_data)
    }
  }
}

# Process tetrapeptide edge data
if (exists("combined_df_netstat_tetra") && nrow(combined_df_netstat_tetra) > 0) {
  edge_data_tetra <- combined_df_netstat_tetra[combined_df_netstat_tetra$stat_name == "edges" & 
                                               combined_df_netstat_tetra$frame == max(combined_df_netstat_tetra$frame), ]
  
  means_tetra <- aggregate(value ~ seqname + state, data = edge_data_tetra, FUN = mean)
  wide_tetra <- reshape(means_tetra, 
                        idvar = "seqname", 
                        timevar = "state", 
                        direction = "wide")
  colnames(wide_tetra) <- c("seqname", "dimer_edges", "monomer_edges")
  
  wide_tetra$C_position <- sapply(wide_tetra$seqname, get_C_position)
  wide_tetra$dEdge <- (wide_tetra$dimer_edges - wide_tetra$monomer_edges) / 300
  wide_tetra$dEdge_gt1.5 <- ifelse(wide_tetra$dEdge > 1.5, "dEdge > 1.5", "dEdge ≤ 1.5")
  wide_tetra$dEdge_gt1.5 <- factor(wide_tetra$dEdge_gt1.5, levels = c("dEdge ≤ 1.5", "dEdge > 1.5"))
  wide_tetra$peptide_length <- "Tetrapeptide"
  wide_tetra$label <- wide_tetra$seqname
}

# ============================================================================
# Combine all data and save
# ============================================================================
# Combine all peptide data
all_peptide_data <- data.frame()

if (exists("wide_di")) {
  all_peptide_data <- rbind(all_peptide_data, wide_di)
}

if (exists("wide_tri")) {
  all_peptide_data <- rbind(all_peptide_data, wide_tri)
}

if (exists("wide_tetra")) {
  all_peptide_data <- rbind(all_peptide_data, wide_tetra)
}

# Save the analyzed data
if (nrow(all_peptide_data) > 0) {
  save(all_peptide_data, 
       file = file.path(REPO, "data/network/edge_correlation_analyzed_data.rda"))
  cat("Analyzed data saved to: data/network/edge_correlation_analyzed_data.rda\n")
}


