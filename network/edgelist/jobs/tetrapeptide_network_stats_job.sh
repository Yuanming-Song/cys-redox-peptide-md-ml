#!/bin/bash
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Define arrays for positions and first non-C residues (inpres)
positions=(2 3 4)
inpres=("A" "F" "G" "H" "I" "K" "L" "M" "N" "P" "Q" "R" "S" "T" "V" "W" "Y" "E" "D")

# Set single_node parameter (TRUE by default)
single_node="TRUE"

# Set paths
script="${CYS_REPO}/network/edgelist/tetrapeptide/network_stats_tetrapeptide.R"
log_dir="${CYS_REPO}/logs/edgelist"
err_dir="${CYS_REPO}/logs/edgelist"

# Create output directories if they don't exist
mkdir -p "${log_dir}" "${err_dir}"

# Load dependency from combine edge jobs
if [ -f "${log_dir}/combine_edge_tetrapeptide_job_ids.txt" ]; then
    combine_edge_deps=$(cat "${log_dir}/combine_edge_tetrapeptide_job_ids.txt")
    echo "Found combine edge job dependencies: ${combine_edge_deps}"
else
    echo "WARNING: combine_edge_tetrapeptide_job_ids.txt not found. Jobs will run without dependency."
    combine_edge_deps=""
fi

# Create array to store job IDs
declare -a job_ids

# Loop over positions and inpres combinations
for pos in "${positions[@]}"; do
    for inpres_val in "${inpres[@]}"; do
        jobname="C${pos}_${inpres_val}_network_stats"
        out_log="${log_dir}/${jobname}.out"
        err_log="${err_dir}/${jobname}.err"
        
        # Submit job and capture job ID
        # Add dependency on combine edge jobs if available
        if [ -n "${combine_edge_deps}" ]; then
            job_id=$(sbatch --parsable \
                           --job-name="${jobname}" \
 \
                           --account=${CYS_SLURM_ACCOUNT} \
                           --partition=standard \
                           --nodes=1 \
                           --ntasks-per-node=1 \
                           --cpus-per-task=40 \
                           --time=24:00:00 \
                           --output="${out_log}" \
                           --error="${err_log}" \
                           --dependency=afterok:${combine_edge_deps} \
                           --wrap="module load R; cd ${CYS_REPO}/external/edgelist && Rscript --vanilla ${script} ${pos} ${inpres_val} ${single_node}")
        else
            job_id=$(sbatch --parsable \
                           --job-name="${jobname}" \
 \
                           --account=${CYS_SLURM_ACCOUNT} \
                           --partition=standard \
                           --nodes=1 \
                           --ntasks-per-node=1 \
                           --cpus-per-task=40 \
                           --time=24:00:00 \
                           --output="${out_log}" \
                           --error="${err_log}" \
                           --wrap="module load R; cd ${CYS_REPO}/external/edgelist && Rscript --vanilla ${script} ${pos} ${inpres_val} ${single_node}")
        fi
        
        # Store job ID
        job_ids+=($job_id)
    done
done

# Create a comma-separated list of job IDs
dependency_list=$(IFS=,; echo "${job_ids[*]}")

# Export the dependency list to a file for the combine script to use
echo "${dependency_list}" > "${log_dir}/network_stats_job_ids.txt"

echo "All jobs submitted. Job IDs saved to ${log_dir}/network_stats_job_ids.txt" 
