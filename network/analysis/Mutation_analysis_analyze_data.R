source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))   # defines REPO and the R library path
# ============================================================================
# Mutation Analysis Data Gathering Script (for HPC)
# Based on Mutation_analysis_C_position_tri.R and Mutation_analysis_C_position_tetra.R
# Stops right before plotting, saves data to rda file
# ============================================================================

# Function to get position of C
get_C_position <- function(seq) {
  seq_chars <- strsplit(seq, "")[[1]]
  return(which(seq_chars == "C"))
}

# Define residues
residues <- c("A", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y", "E", "D")

# ============================================================================
# Process Tripeptide Data (exactly as in Mutation_analysis_C_position_tri.R)
# ============================================================================
if (loadnetstat) {
  cat("Loading tripeptide network stats...\n")
  #Load the network stats data
  load(file.path(REPO, "external/network/statistics/Tripeptide/tripeptide_network_stats_single_node.rda"))
  
  # Combine monomer and dimer data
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
  
  # Pre-process the data: create a lookup table for edge differences
  # First, filter for only edge statistics
  edge_data <- combined_df_ddedge_tripep[combined_df_ddedge_tripep$stat_name == "edges" & combined_df_ddedge_tripep$frame == max(combined_df_ddedge_tripep$frame), ]
  
  # Create a data frame with sequence, state, and mean value
  edge_means <- aggregate(value ~ seqname + state, data = edge_data, FUN = mean)
  
  # Reshape to wide format for easy difference calculation
  edge_wide <- reshape(edge_means, 
                       idvar = "seqname", 
                       timevar = "state", 
                       direction = "wide")
  edge_wide$edge_diff <- edge_wide$value.dimer - edge_wide$value.monomer
  
  # Create a lookup table for quick access
  edge_lookup <- setNames(edge_wide$edge_diff, edge_wide$seqname)
  
  # Function to get edge difference (now just a lookup)
  get_edge_difference <- function(seq) {
    return(edge_lookup[seq])
  }
  
  # Pre-compute all possible mutations
  all_seqs <- unique(edge_wide$seqname)
  mutation_pairs <- expand.grid(from = residues, to = residues, c_pos = 1:3)
  mutation_pairs <- mutation_pairs[mutation_pairs$from != mutation_pairs$to, ]
  
  cat("Processing tripeptide mutations...\n")
  
  # Calculate mutation effects using parallel processing
  library(parallel)
  num_cores <- detectCores() - 1  # Leave one core free
  cl <- makeCluster(num_cores)
  
  # Export necessary objects to the cluster
  clusterExport(cl, c("residues", "all_seqs", "edge_lookup", "get_edge_difference", "get_C_position"))
  
  # Function to process a single mutation based on C position
  process_mutation_pos <- function(mutation) {
    from_res <- mutation[[1]]
    to_res <- mutation[[2]]
    target_c_pos <- as.numeric(mutation[3])
    deltas <- c()
    
    # Get all sequences where C is at the target position
    target_seqs <- all_seqs[sapply(all_seqs, function(seq) {
      c_pos <- get_C_position(seq)
      return(c_pos == target_c_pos && any(strsplit(seq, "")[[1]] == from_res))
    })]
    
    for (seq in target_seqs) {
      seq_res <- strsplit(seq, "")[[1]]
      mut_positions <- which(seq_res == from_res)
      
      for (pos in mut_positions) {
        mutated_seq <- seq_res
        mutated_seq[pos] <- as.character(to_res)
        mutated_seq <- paste(mutated_seq, collapse = "")
        
        orig_diff <- get_edge_difference(seq)
        mut_diff <- get_edge_difference(mutated_seq)
        
        if (!is.na(orig_diff) && !is.na(mut_diff)) {
          deltas <- c(deltas, mut_diff - orig_diff)
        }
      }
    }
    
    if (length(deltas) > 0) {
      return(c(mean(deltas), sd(deltas), min(deltas), max(deltas), median(deltas), length(deltas)))
    } else {
      return(c(NA, NA, NA, NA, NA, 0))
    }
  }
  
  # Process mutations in parallel
  mutation_results <- parApply(cl, mutation_pairs, 1, process_mutation_pos)
  
  # Stop the cluster
  stopCluster(cl)
  
  # Create a data frame for plotting
  tripeptide_mutation_data <- data.frame(
    From = mutation_pairs$from,
    To = mutation_pairs$to,
    C_Position = mutation_pairs$c_pos,
    DeltaDeltaEdges = mutation_results[1,],
    StdDevEdges = mutation_results[2,],
    MinEdges = mutation_results[3,],
    MaxEdges = mutation_results[4,],
    MedianEdges = mutation_results[5,],
    Count = mutation_results[6,]
  )
  
  cat("Tripeptide mutations processed:", nrow(tripeptide_mutation_data), "\n")
}

# ============================================================================
# Process Tetrapeptide Data (exactly as in Mutation_analysis_C_position_tetra.R)
# ============================================================================
if (loadnetstat) {
  cat("Loading tetrapeptide network stats...\n")
  # Initialize empty dataframe for combined results
  combined_df_netstat_tetra <- data.frame()
  
  # List of available C positions (all 4 positions available)
  c_positions <- c(1, 2, 3, 4)  # All C positions available
  
  # Load and combine data for each C position
  for(pos in c_positions) {
    rda_file <- paste0(file.path(REPO, "external/network/statistics/Tetrapeptide/tetrapeptide_network_stats_C"), pos, "_single_node.rda")
    if(file.exists(rda_file)) {
      load(rda_file)
      pos_data <- rbind(final_results[[1]], final_results[[2]])
      combined_df_netstat_tetra <- rbind(combined_df_netstat_tetra, pos_data)
    }
  }
  
  # Pre-process the data: create a lookup table for edge differences
  # First, filter for only edge statistics
  edge_data <- combined_df_netstat_tetra[combined_df_netstat_tetra$stat_name == "edges" & 
                                         combined_df_netstat_tetra$frame == max(combined_df_netstat_tetra$frame), ]
  
  # Create a data frame with sequence, state, and mean value
  edge_means <- aggregate(value ~ seqname + state, data = edge_data, FUN = mean)
  
  # Reshape to wide format for easy difference calculation
  edge_wide <- reshape(edge_means, 
                       idvar = "seqname", 
                       timevar = "state", 
                       direction = "wide")
  edge_wide$edge_diff <- edge_wide$value.dimer - edge_wide$value.monomer
  
  # Create a lookup table for quick access
  edge_lookup <- setNames(edge_wide$edge_diff, edge_wide$seqname)
  
  # Function to get edge difference (now just a lookup)
  get_edge_difference <- function(seq) {
    return(edge_lookup[seq])
  }
  
  # Pre-compute all possible mutations
  all_seqs <- unique(edge_wide$seqname)
  mutation_pairs <- expand.grid(from = residues, to = residues, c_pos = c_positions)
  mutation_pairs <- mutation_pairs[mutation_pairs$from != mutation_pairs$to, ]
  
  cat("Processing tetrapeptide mutations...\n")
  
  # Calculate mutation effects using parallel processing
  library(parallel)
  num_cores <- detectCores() - 1  # Leave one core free
  cl <- makeCluster(num_cores)
  
  # Export necessary objects to the cluster
  clusterExport(cl, c("residues", "all_seqs", "edge_lookup", "get_edge_difference", "get_C_position"))
  
  # Function to process a single mutation based on C position
  process_mutation_pos <- function(mutation) {
    from_res <- mutation[[1]]
    to_res <- mutation[[2]]
    target_c_pos <- as.numeric(mutation[3])
    deltas <- c()
    
    # Get all sequences where C is at the target position
    target_seqs <- all_seqs[sapply(all_seqs, function(seq) {
      c_pos <- get_C_position(seq)
      return(c_pos == target_c_pos && any(strsplit(seq, "")[[1]] == from_res))
    })]
    
    for (seq in target_seqs) {
      seq_res <- strsplit(seq, "")[[1]]
      mut_positions <- which(seq_res == from_res)
      
      for (pos in mut_positions) {
        mutated_seq <- seq_res
        mutated_seq[pos] <- as.character(to_res)
        mutated_seq <- paste(mutated_seq, collapse = "")
        
        orig_diff <- get_edge_difference(seq)
        mut_diff <- get_edge_difference(mutated_seq)
        
        if (!is.na(orig_diff) && !is.na(mut_diff)) {
          deltas <- c(deltas, mut_diff - orig_diff)
        }
      }
    }
    
    if (length(deltas) > 0) {
      return(c(mean(deltas), sd(deltas), min(deltas), max(deltas), median(deltas), length(deltas)))
    } else {
      return(c(NA, NA, NA, NA, NA, 0))
    }
  }
  
  # Process mutations in parallel
  mutation_results <- parApply(cl, mutation_pairs, 1, process_mutation_pos)
  
  # Stop the cluster
  stopCluster(cl)
  
  # Create a data frame for plotting
  tetrapeptide_mutation_data <- data.frame(
    From = mutation_pairs$from,
    To = mutation_pairs$to,
    C_Position = mutation_pairs$c_pos,
    DeltaDeltaEdges = mutation_results[1,],
    StdDevEdges = mutation_results[2,],
    MinEdges = mutation_results[3,],
    MaxEdges = mutation_results[4,],
    MedianEdges = mutation_results[5,],
    Count = mutation_results[6,]
  )
  
  cat("Tetrapeptide mutations processed:", nrow(tetrapeptide_mutation_data), "\n")
}

# ============================================================================
# Combine and Save Data
# ============================================================================
# Combine into a list
all_mutation_data <- list(
  tripeptide = if(exists("tripeptide_mutation_data")) tripeptide_mutation_data else NULL,
  tetrapeptide = if(exists("tetrapeptide_mutation_data")) tetrapeptide_mutation_data else NULL
)

# Save the analyzed data
save(all_mutation_data, 
     file = file.path(REPO, "data/network/mutation_analysis_analyzed_data.rda"))
cat("Mutation analysis data saved to: data/network/mutation_analysis_analyzed_data.rda\n")
cat("Tripeptide data rows:", if(!is.null(all_mutation_data$tripeptide)) nrow(all_mutation_data$tripeptide) else 0, "\n")
cat("Tetrapeptide data rows:", if(!is.null(all_mutation_data$tetrapeptide)) nrow(all_mutation_data$tetrapeptide) else 0, "\n")
