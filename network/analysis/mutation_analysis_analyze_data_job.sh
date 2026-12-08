#!/bin/bash
#SBATCH --job-name=mutation_analyze
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/network/mutation_analysis_analyze_%j.out
#SBATCH --error=logs/network/mutation_analysis_analyze_%j.err

source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}/data/network

module load R

Rscript --vanilla -e "loadnetstat <- TRUE; cat('=== Starting Mutation Analysis Data Gathering ===\n'); cat('Timestamp:', Sys.time(), '\n'); tryCatch({source('Mutation_analysis_analyze_data.R'); cat('\n=== Analysis completed successfully ===\n'); cat('Timestamp:', Sys.time(), '\n'); if (file.exists('mutation_analysis_analyzed_data.rda')) {file_info <- file.info('mutation_analysis_analyzed_data.rda'); cat('Data file created successfully!\n'); cat('File size:', file_info\$size, 'bytes\n')} else {cat('WARNING: Data file was not created!\n')}}, error = function(e) {cat('\n=== ERROR ===\n'); cat('Error message:', conditionMessage(e), '\n'); print(sys.calls()); quit(status = 1)}, warning = function(w) {cat('\n=== WARNING ===\n'); cat('Warning:', conditionMessage(w), '\n')})"

