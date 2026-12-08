#!/bin/bash
#SBATCH --job-name=figures
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=logs/figures/figures_%j.out
# Regenerate every paper figure into figures/out/. Run from the repository root:
#   sbatch -A <account> figures/run_figures.sh      (or: bash figures/run_figures.sh)
set -uo pipefail
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd "${CYS_REPO}"; mkdir -p figures/out
module load R/4.5.2 2>/dev/null || true
export CYS_SKIP_R_LIBS=1   # plotting scripts use the packages of the R 4.5 installation
for f in fig1_network_metrics fig2_nhm fig3_stats_networks fig5_edges_mutation fig6_af_validation \
         figS3_topology figS_noise_aggregates figS_edge_comparison_single_vs_non figS_edge_definition_comparison toc_graphic; do
  echo "== ${f}.R"; Rscript "figures/${f}.R" || echo "FAILED ${f}.R"
done
if [ -n "${CYS_CONDA_SH}" ]; then source "${CYS_CONDA_SH}"; conda activate "${CYS_CONDA_ENV}"; fi
for f in fig6g_pc1_chemistry figS_effective_dim; do
  echo "== ${f}.py"; python "figures/${f}.py" || echo "FAILED ${f}.py"
done
ls -la figures/out
