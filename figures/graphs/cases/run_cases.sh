#!/bin/bash
#SBATCH --job-name=cases
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%j.out
#SBATCH --error=logs/%j.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
set -e
cd ${CYS_REPO}/data/graphs/cases
module load R/4.5.2
Rscript compute_graphs_cases.R
Rscript make_frames_tsv.R
${CYS_VMD} -dispdev text -e ${CYS_REPO}/network/pair_edge_correction/extract_frames.tcl -args frames.tsv frames
Rscript plot_cases.R
