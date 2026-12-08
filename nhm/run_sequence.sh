#!/bin/bash
# Fit the paper's network Hamiltonian model (NHM) to the monomer and dimer networks of one sequence.
# Run from the repository root. Input: the edgelists written by network/run_sequence.sh.
# Output: OUT/{monomer,dimer}/<S_E_Q>_nhm_parameters.csv (the final row holds the selected model).
#
#   nhm/run_sequence.sh --seq CAS                                      # runs/CAS/network/edgelists -> runs/CAS/nhm
#   nhm/run_sequence.sh --seq CAS --edgelist-dir results/CAS/edgelists --out results/CAS/nhm --submit
#
# --seq SEQ            sequence (required)
# --edgelist-dir DIR   folder with monomer/<S_E_Q>.rda and dimer/<S_E_Q>_single_node.rda   [runs/SEQ/network/edgelists]
# --out DIR            output folder                                                          [runs/SEQ/nhm]
# --state S            monomer | dimer | both                                                 [both]
# --submit             one Slurm job per state (--cpus 8, --mem 32G, --time 48:00:00, --partition, --account)
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"
SEQ=""; ED=""; OUT=""; STATE=both; SUBMIT=0; CPUS=8; MEM=32G; TIME=48:00:00; PART=standard; ACCOUNT=${CYS_SLURM_ACCOUNT}; DEP=""
while [ $# -gt 0 ]; do case $1 in
  --seq) SEQ=$2; shift;; --edgelist-dir) ED=$2; shift;; --out) OUT=$2; shift;; --state) STATE=$2; shift;;
  --submit) SUBMIT=1;; --cpus) CPUS=$2; shift;; --mem) MEM=$2; shift;; --time) TIME=$2; shift;;
  --partition) PART=$2; shift;; --account) ACCOUNT=$2; shift;; --dependency) DEP=$2; shift;;
  -h|--help) sed -n '2,14p' "$0"; exit 0;; *) echo "unknown option $1"; exit 1;; esac; shift; done
SEQ=$(echo "${SEQ}" | tr '[:lower:]' '[:upper:]' | tr -d '_ '); U=$(echo "${SEQ}" | sed 's/./&_/g; s/_$//')
ED=${ED:-runs/${SEQ}/network/edgelists}; OUT=${OUT:-runs/${SEQ}/nhm}
mkdir -p "${OUT}"; OUT=$(cd "${OUT}" && pwd); ED=$(cd "${ED}" && pwd)
STATES=${STATE}; [ "${STATE}" = both ] && STATES="monomer dimer"
for S in ${STATES}; do
  CMD="NHM_EDGELIST_DIR=${ED} NHM_OUT_DIR=${OUT} Rscript ${CYS_REPO}/nhm/fit/sequence_nhm_analysis.R ${U} ${S}"
  if [ ${SUBMIT} -eq 0 ]; then
    if [ -n "${CYS_R_MODULE}" ]; then module load ${CYS_R_MODULE}; fi
    env NHM_EDGELIST_DIR=${ED} NHM_OUT_DIR=${OUT} Rscript ${CYS_REPO}/nhm/fit/sequence_nhm_analysis.R ${U} ${S}; continue
  fi
  JOB=${OUT}/run_nhm_${S}.slurm
  cat > ${JOB} <<EOF
#!/bin/bash
#SBATCH --job-name=nhm_${SEQ}_${S}
#SBATCH --partition=${PART}
#SBATCH --account=${ACCOUNT}
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --output=${OUT}/run_nhm_${S}_%j.out
export CYS_REPO=${CYS_REPO}
source ${CYS_REPO}/config/paths.sh
if [ -n "\${CYS_R_MODULE}" ]; then module load \${CYS_R_MODULE}; fi
export NHM_EDGELIST_DIR=${ED} NHM_OUT_DIR=${OUT}
Rscript ${CYS_REPO}/nhm/fit/sequence_nhm_analysis.R ${U} ${S}
EOF
  J=$(sbatch --parsable ${DEP:+--dependency=${DEP}} ${JOB}); echo "${SEQ} NHM ${S}: job ${J}"
done
