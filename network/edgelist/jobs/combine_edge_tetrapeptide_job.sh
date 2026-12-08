#!/bin/bash
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Define arrays for positions and first non-C residues (inpres)
positions=(1 2 3 4)
inpres=("A" "F" "G" "H" "I" "K" "L" "M" "N" "P" "Q" "R" "S" "T" "V" "W" "Y" "E" "D")

# Set paths
script="${CYS_REPO}/network/edgelist/tetrapeptide/combine_edge_Tetrapeptide.R"
log_dir="${CYS_REPO}/logs/edgelist"
err_dir="${CYS_REPO}/logs/edgelist"

# Create output directories if they don't exist
mkdir -p "${log_dir}" "${err_dir}"

# Create array to store job IDs
declare -a job_ids



# Loop over positions and inpres combinations
for pos in "${positions[@]}"; do
    for inpres_val in "${inpres[@]}"; do
        jobname="C${pos}_${inpres_val}_combine_edge"
        out_log="${log_dir}/${jobname}.out"
        err_log="${err_dir}/${jobname}.err"
        
        # Submit job and capture job ID
        job_id=$(sbatch --parsable \
                       --job-name="${jobname}" \
 \
                       --account=${CYS_SLURM_ACCOUNT} \
                       --partition=standard \
                       --nodes=1 \
                       --ntasks-per-node=1 \
                       --cpus-per-task=10 \
                       --time=4:00:00 \
                       --output="${out_log}" \
                       --error="${err_log}" \
                       --mem=20G \
                       --wrap="module load R; cd ${CYS_REPO}/external/edgelist && Rscript --vanilla ${script} ${pos} ${inpres_val} TRUE")
        
        # Store job ID
        job_ids+=($job_id)
    done
done

# Create a comma-separated list of job IDs
dependency_list=$(IFS=,; echo "${job_ids[*]}")

# Export the dependency list to a file for potential downstream jobs
echo "${dependency_list}" > "${log_dir}/combine_edge_tetrapeptide_job_ids.txt"

echo "All combine edge jobs submitted. Job IDs saved to ${log_dir}/combine_edge_tetrapeptide_job_ids.txt"
echo "Total jobs submitted: ${#job_ids[@]}"
echo "Dependency list: ${dependency_list}" 
