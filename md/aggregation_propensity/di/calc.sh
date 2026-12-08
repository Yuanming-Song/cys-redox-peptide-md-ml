source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
sbatch --job-name="SASA_calc_dim" \

               --account=${CYS_SLURM_ACCOUNT} \
               --partition=standard \
               --out=SASA_calc_dim.out \
	       --nodes=1 \
               --ntasks-per-node=1 \
               --cpus-per-task=5 \
               --time=24:00:00 \
               --wrap="bash ${CYS_REPO}/md/aggregation_propensity/SASAcalc_dipeptide.sh"
