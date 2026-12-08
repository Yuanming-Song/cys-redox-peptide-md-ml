#!/bin/bash
#SBATCH --job-name=c3_clu
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --array=0-39
#SBATCH --output=logs/review_tests/c3_%A_%a.log
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
module purge; module load R/4.4.2
cd ${CYS_REPO}/data/review_tests/aggregates
Rscript c3_cluster_stats.R ${SLURM_ARRAY_TASK_ID} 40
