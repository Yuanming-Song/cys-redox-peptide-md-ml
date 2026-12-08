#!/bin/bash
#SBATCH --job-name=t5_edges
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=1-20
#SBATCH --output=logs/review_tests/edges_%a.log
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
module load R/4.4.2
Rscript ${CYS_REPO}/review_tests/noise_floor/count_edges.R $SLURM_ARRAY_TASK_ID 20
