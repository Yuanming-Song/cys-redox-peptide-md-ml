source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
sbatch --job-name="MARTINI22_mon_SASA_calc" \

               --account=${CYS_SLURM_ACCOUNT} \
               --partition=standard \
               --nodes=1 \
               --ntasks-per-node=1 \
               --cpus-per-task=5 \
               --time=24:00:00 \
               --out=SASA_calc_mon.out \
               --wrap="bash ${CYS_REPO}/md/aggregation_propensity/SASAcalc_mon.sh"
