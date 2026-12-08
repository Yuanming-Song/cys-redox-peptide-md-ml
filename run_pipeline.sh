#!/bin/bash
# Full workflow for one Cys peptide, chained as Slurm jobs:
#   1 MD (monomer and dimer)  ->  2 contact networks and Delta Edge  ->  3 NHM fits
#   and, right away, 4 the transformer prediction of Delta Edge with per-residue attribution.
# Run from the repository root after setting config/paths.local.yml.
#
#   ./run_pipeline.sh --seq CAS                         # paper settings (50 ns, 300 chains)
#   ./run_pipeline.sh --seq CAS --ns 2 --cpus 16        # short test
#   ./run_pipeline.sh --seq KLVCF --no-nhm --outdir my_runs
#
# --seq SEQ        sequence (required)
# --outdir DIR     all outputs under DIR/SEQ/                                                   [runs]
# --no-nhm         skip step 3
# --no-ml          skip step 4
# Any other option goes to md/run_sequence.sh (--ns, --nchains, --box, --temp, --dt, --nstxout, --ff, --gmx,
# --cpus, --time, --partition, --account, --mem).
#
# Outputs: DIR/SEQ/{monomer,dimer}/  trajectories        DIR/SEQ/network/SEQ_network.csv  Delta Edge and statistics
#          DIR/SEQ/nhm/{monomer,dimer}/*_nhm_parameters.csv                DIR/SEQ/ml_prediction.csv
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"
cd "${CYS_REPO}"
SEQ=""; OUTDIR=runs; NHM=1; ML=1; PASS=()
while [ $# -gt 0 ]; do case $1 in
  --seq) SEQ=$2; shift;; --outdir) OUTDIR=$2; shift;; --no-nhm) NHM=0;; --no-ml) ML=0;;
  -h|--help) sed -n '2,20p' "$0"; exit 0;; *) PASS+=("$1" "$2"); shift;; esac; shift; done
SEQ=$(echo "${SEQ}" | tr '[:lower:]' '[:upper:]' | tr -d '_ ')
[ -n "${SEQ}" ] || { echo "--seq is required"; exit 1; }
mkdir -p "${OUTDIR}"; OUTDIR=$(cd "${OUTDIR}" && pwd); R=${OUTDIR}/${SEQ}

echo "== 1 MD"
JOBS=$(bash md/run_sequence.sh --seq ${SEQ} --outdir ${OUTDIR} "${PASS[@]}" | tee /dev/stderr | grep -oE 'job [0-9]+' | awk '{print $2}' | paste -sd:)
echo "== 2 networks and Delta Edge (after ${JOBS})"
NET=$(bash network/run_sequence.sh --seq ${SEQ} --rundir ${R} --submit --dependency afterok:${JOBS} | tee /dev/stderr | grep -oE 'job [0-9]+' | awk '{print $2}')
if [ ${NHM} -eq 1 ]; then
  echo "== 3 NHM fits (after ${NET})"
  mkdir -p ${R}/network/edgelists
  bash nhm/run_sequence.sh --seq ${SEQ} --edgelist-dir ${R}/network/edgelists --out ${R}/nhm --submit --dependency afterok:${NET}
fi
if [ ${ML} -eq 1 ]; then
  echo "== 4 transformer prediction"
  if [ -n "${CYS_CONDA_SH}" ]; then source "${CYS_CONDA_SH}"; conda activate "${CYS_CONDA_ENV}"; fi
  PYTHONNOUSERSITE=1 python ml/predict.py --seqs ${SEQ} --attribution --out ${R}/ml_prediction.csv
fi
echo "== submitted; results will appear under ${R}"
