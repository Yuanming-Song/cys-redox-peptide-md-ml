#!/bin/bash
#SBATCH --job-name=addst_last50
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --time=12:00:00
#SBATCH --output=logs/additional_states_last50/as_%A_%a.out
#SBATCH --error=logs/additional_states_last50/as_%A_%a.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Same task list as the topology run (label,monomer_file,dimer_file,n_chunks,chunk_id); row = task id + 2.
set -euo pipefail
module purge
module load R/4.4.2
ROOT=${CYS_REPO}
TASKS=$ROOT/data/network/topology_last50/topology_last50_tasks.csv
IFS=',' read -r LABEL MON DIM NCH CID <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID + 2))p" "$TASKS")"
Rscript $ROOT/network/analysis/additional_states_last50_analysis.R "$MON" "$DIM" "$LABEL" \
  "$ROOT/data/network/additional_states_last50/chunks/additional_states_last50_${LABEL}_${CID}.csv" "$NCH" "$CID"
