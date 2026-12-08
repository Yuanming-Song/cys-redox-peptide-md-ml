#!/bin/bash

source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Define the list of natural amino acids excluding C
amino_acids=("A" "D" "E" "F" "G" "H" "I" "K" "L" "M" "N" "P" "Q" "R" "S" "T" "V" "W" "Y")
amino_acids=("R" "H" "K" "D" "E")
amino_acids=("E")
#amino_acids=("A")
# Loop through each amino acid for amino1
for amino1 in "${amino_acids[@]}"; do
        # Check if neither amino1 nor amino2 is H; if so, skip to the next iteration
        #if [[ "$amino1" != "H" && "$amino2" != "H" ]]; then
        #    continue  # Skip this loop iteration
        #fi
        
        # Submit the job using sbatch
        sbatch --job-name="C_${amino1}_dim" --account=${CYS_SLURM_ACCOUNT} --partition=standard --nodes=1 --ntasks-per-node=1 --cpus-per-task=40 --time=24:00:00 --out=out/C_${amino1}.out --wrap="bash ${CYS_REPO}/md/templates/dipeptide/Cys_stapled_dipeptide_MARTINI_run.sh C ${amino1}  "
done
