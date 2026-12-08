#!/bin/bash
#SBATCH --job-name=clean_mon_pairs
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=04:00:00
#SBATCH --array=0-199
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}/network/pair_edge_correction
module load R/4.5.2
Rscript clean_monomer_pair_edges.R manifest.tsv $SLURM_ARRAY_TASK_ID 200
