#!/bin/bash

source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Set paths
script="${CYS_REPO}/network/edgelist/tetrapeptide/combine_network_stats_tetrapeptide.R"
log_dir="${CYS_REPO}/logs/edgelist"
err_dir="${CYS_REPO}/logs/edgelist"

# Read dependency list from file if it exists
if [ -f "${log_dir}/network_stats_job_ids.txt" ]; then
    dependency_list=$(cat "${log_dir}/network_stats_job_ids.txt")
    echo "Found network stats job dependencies: ${dependency_list}"
else
    echo "WARNING: network_stats_job_ids.txt not found. Jobs will run without dependency."
    dependency_list=""
fi

# Submit a combine job for each Cys position 2-4 (position 1 has its own job below)
for pos in 2 3 4
do
    jobname="combine_network_stats_C${pos}"
    out_log="${log_dir}/${jobname}.out"
    err_log="${err_dir}/${jobname}.err"

    # Submit job with dependency if available
    if [ -n "${dependency_list}" ]; then
        job_id=$(sbatch --parsable \
                   --job-name="${jobname}" \
 \
                   --account=${CYS_SLURM_ACCOUNT} \
                   --partition=standard \
                   --nodes=1 \
                   --ntasks-per-node=1 \
                   --cpus-per-task=20 \
                   --mem=40G \
                   --time=2:00:00 \
                   --output="${out_log}" \
                   --error="${err_log}" \
                   --dependency=afterok:${dependency_list} \
                   --wrap="module load R; cd ${CYS_REPO}/external/edgelist && Rscript --vanilla ${script} ${pos} TRUE TRUE ${pos}")
    else
        job_id=$(sbatch --parsable \
                   --job-name="${jobname}" \
 \
                   --account=${CYS_SLURM_ACCOUNT} \
                   --partition=standard \
                   --nodes=1 \
                   --ntasks-per-node=1 \
                   --cpus-per-task=20 \
                   --mem=40G \
                   --time=2:00:00 \
                   --output="${out_log}" \
                   --error="${err_log}" \
                   --wrap="module load R; cd ${CYS_REPO}/external/edgelist && Rscript --vanilla ${script} ${pos} TRUE TRUE ${pos}")
    fi
    
    echo "Submitted job ${job_id} for position C${pos}"
done

if [ -n "${dependency_list}" ]; then
    echo "Combine jobs submitted for positions 2-4 with dependency on network stats jobs: ${dependency_list}"
else
    echo "Combine jobs submitted for positions 2-4 (no dependencies)"
fi 
