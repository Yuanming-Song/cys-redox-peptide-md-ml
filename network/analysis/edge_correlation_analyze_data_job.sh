#!/bin/bash
#SBATCH --job-name=edge_corr_analyze
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/network/edge_correlation_analyze_%j.out
#SBATCH --error=logs/network/edge_correlation_analyze_%j.err

source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}/data/network

module load R/4.3.3; export R_LIBS=${CYS_R_LIBS}

Rscript --vanilla -e "loadnetstat <- TRUE; cat('=== Starting Edge Correlation Data Analysis ===\n'); cat('Timestamp:', Sys.time(), '\n'); tryCatch({source('Edge_correlation_analyze_data.R'); cat('\n=== Analysis completed successfully ===\n'); cat('Timestamp:', Sys.time(), '\n'); if (file.exists('edge_correlation_analyzed_data.rda')) {file_info <- file.info('edge_correlation_analyzed_data.rda'); cat('Data file created successfully!\n'); cat('File size:', file_info\$size, 'bytes\n')} else {cat('WARNING: Data file was not created!\n')}}, error = function(e) {cat('\n=== ERROR ===\n'); cat('Error message:', conditionMessage(e), '\n'); print(sys.calls()); quit(status = 1)}, warning = function(w) {cat('\n=== WARNING ===\n'); cat('Warning:', conditionMessage(w), '\n')})"
