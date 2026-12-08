#!/bin/bash
#SBATCH --job-name=final_frame_edges
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=0-49
#SBATCH --output=logs/fe_%A_%a.out
#SBATCH --error=logs/fe_%A_%a.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}/network/pair_edge_correction
module load R/4.5.2
Rscript final_frame_edges.R $SLURM_ARRAY_TASK_ID 50
