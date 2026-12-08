#!/bin/bash
#SBATCH --job-name=t5a
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/review_tests/noise.log
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}/data/review_tests/noise_floor
python3 noise.py
