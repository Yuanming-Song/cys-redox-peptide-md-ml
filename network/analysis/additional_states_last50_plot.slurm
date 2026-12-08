#!/bin/bash
#SBATCH --job-name=addst_last50_plot
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/additional_states_last50/plot_%j.out
#SBATCH --error=logs/additional_states_last50/plot_%j.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
set -euo pipefail
module purge
module load R/4.4.2
Rscript ${CYS_REPO}/network/analysis/additional_states_last50_distributions.R
