#!/bin/bash
#SBATCH --job-name=topo_last50_merge
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/topology_last50/merge_%j.out
#SBATCH --error=logs/topology_last50/merge_%j.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
set -euo pipefail
module purge
module load R/4.4.2
Rscript ${CYS_REPO}/network/analysis/topology_last50_merge.R
