#!/bin/bash
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# Recompute monomer network stats (and dEdge) after removing artificial pair edges from monomer edgelists.
# Tetrapeptide C2-C4 (C1 clean) and dipeptides; tripeptide stats come from the clean combined file.
# Usage: bash submit_sufficient_stats.sh [dependency_jobid]   (dEdge itself is patched by patch_dedge.R)
set -euo pipefail
CLEAN=${1:-}
DEP=""; [ -n "$CLEAN" ] && DEP="--dependency=afterok:$CLEAN"
ED=${CYS_REPO}/external/edgelist
LOG=$ED/pair_edge_cleanup/logs
RT=$ED/Rscript/Tetrapeptide
RLOAD="module load R/4.3.3; export R_LIBS=${CYS_R_LIBS}; cd $ED"
inpres=(A F G H I K L M N P Q R S T V W Y E D)
all_stats=()
for pos in 2 3 4; do
  pos_jobs=()
  for r in "${inpres[@]}"; do
    j=$(sbatch --parsable --job-name="mon_stats_C${pos}_${r}" --account=${CYS_SLURM_ACCOUNT} --partition=standard \
      --nodes=1 --ntasks=1 --cpus-per-task=40 --mem=40G --time=24:00:00 \
      $DEP --output=$LOG/mon_stats_C${pos}_${r}_%j.out --error=$LOG/mon_stats_C${pos}_${r}_%j.err \
      --wrap="$RLOAD; Rscript --vanilla $RT/combine_edge_Tetrapeptide.R $pos $r TRUE monomer && Rscript --vanilla $RT/network_stats_tetrapeptide.R $pos $r TRUE monomer")
    pos_jobs+=($j)
  done
  dep=$(IFS=:; echo "${pos_jobs[*]}")
  c=$(sbatch --parsable --job-name="combine_stats_C${pos}" --account=${CYS_SLURM_ACCOUNT} --partition=standard \
    --nodes=1 --ntasks=1 --cpus-per-task=20 --mem=40G --time=4:00:00 \
    --dependency=afterok:$dep --output=$LOG/combine_stats_C${pos}_%j.out --error=$LOG/combine_stats_C${pos}_%j.err \
    --wrap="$RLOAD; Rscript --vanilla $RT/combine_network_stats_tetrapeptide.R $pos TRUE TRUE $pos")
  all_stats+=($c)
  echo "C$pos: batch jobs ${pos_jobs[*]} -> combine $c"
done
d=$(sbatch --parsable --job-name="dipep_mon_stats" --account=${CYS_SLURM_ACCOUNT} --partition=standard \
  --nodes=1 --ntasks=1 --cpus-per-task=40 --mem=20G --time=4:00:00 \
  $DEP --output=$LOG/dipep_stats_%j.out --error=$LOG/dipep_stats_%j.err \
  --wrap="$RLOAD; Rscript --vanilla Rscript/Dipeptide/combine_edge_dipeptide.R && Rscript --vanilla Rscript/Dipeptide/network_stats_analysis_dipeptide.R")
all_stats+=($d)
echo "dipeptide: $d"
echo "stats jobs: ${all_stats[*]}" | tee logs/sufficient_stats_jobids.txt
