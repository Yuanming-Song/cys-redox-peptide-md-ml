#!/bin/bash
# Contact edgelists, network statistics and Delta Edge for one sequence from finished monomer and dimer runs.
# Run from the repository root. Writes OUT/SEQ_network.csv (one row) and OUT/edgelists/{monomer,dimer}/*.rda.
#
#   network/run_sequence.sh --seq CAS                                 # runs/CAS/{monomer,dimer} -> runs/CAS/network
#   network/run_sequence.sh --seq CAS --monomer-dir /path/mon --dimer-dir /path/dim --out results/CAS --submit
#   network/run_sequence.sh --seq CAS --monomer-gro external/MD/final_frames/Tripeptide/monomer/CAS.gro \
#                           --dimer-gro external/MD/final_frames/Tripeptide/dimer/CAS.gro --out results/CAS   # final frame only
#
# --seq SEQ           sequence (required)
# --rundir DIR        MD run folder holding monomer/ and dimer/          [runs/SEQ]
# --monomer-dir DIR   folder with the monomer *_CG_md.gro and .xtc      [RUNDIR/monomer]
# --dimer-dir DIR     folder with the dimer *_CG_md.gro and .xtc        [RUNDIR/dimer]
# --monomer-gro FILE  single-frame .gro (for example a released final frame) in place of the monomer trajectory
# --dimer-gro FILE    single-frame .gro in place of the dimer trajectory; with both, ΔEdge is the final-frame value
# --out DIR           output folder                                     [RUNDIR/network]
# --first-frame N     first trajectory frame analysed                   [half of the frames; 200 for a 50 ns paper run]
# --cpus N            parallel workers                                  [8]
# --submit            submit as a Slurm job (--time, --mem, --partition, --account) instead of running here
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"
SEQ=""; RUNDIR=""; MON=""; DIM=""; MGRO=""; DGRO=""; OUT=""; FF=""; CPUS=8; SUBMIT=0; TIME=12:00:00; MEM=32G; PART=standard; ACCOUNT=${CYS_SLURM_ACCOUNT}; DEP=""
while [ $# -gt 0 ]; do case $1 in
  --seq) SEQ=$2; shift;; --rundir) RUNDIR=$2; shift;; --monomer-dir) MON=$2; shift;; --dimer-dir) DIM=$2; shift;; --monomer-gro) MGRO=$2; shift;; --dimer-gro) DGRO=$2; shift;;
  --out) OUT=$2; shift;; --first-frame) FF=$2; shift;; --cpus) CPUS=$2; shift;; --submit) SUBMIT=1;;
  --time) TIME=$2; shift;; --mem) MEM=$2; shift;; --partition) PART=$2; shift;; --account) ACCOUNT=$2; shift;;
  --dependency) DEP=$2; shift;; -h|--help) sed -n '2,22p' "$0"; exit 0;; *) echo "unknown option $1"; exit 1;; esac; shift; done
SEQ=$(echo "${SEQ}" | tr '[:lower:]' '[:upper:]' | tr -d '_ ')
RUNDIR=${RUNDIR:-runs/${SEQ}}; MON=${MON:-${RUNDIR}/monomer}; DIM=${DIM:-${RUNDIR}/dimer}; OUT=${OUT:-${RUNDIR}/network}
mkdir -p "${OUT}"; OUT=$(cd "${OUT}" && pwd)
CMD="Rscript ${CYS_REPO}/network/sequence_network.R --seq ${SEQ} --monomer-dir $(cd "$(dirname "${MON}")" 2>/dev/null && pwd)/$(basename "${MON}") --dimer-dir $(cd "$(dirname "${DIM}")" 2>/dev/null && pwd)/$(basename "${DIM}") --out ${OUT} --cores ${CPUS}${FF:+ --first-frame ${FF}}"
abspath() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
[ -n "${MGRO}" ] && CMD="${CMD} --monomer-gro $(abspath "${MGRO}")"
[ -n "${DGRO}" ] && CMD="${CMD} --dimer-gro $(abspath "${DGRO}")"
if [ ${SUBMIT} -eq 0 ]; then
  if [ -n "${CYS_R_MODULE}" ]; then module load ${CYS_R_MODULE}; fi
  eval ${CMD}; exit
fi
JOB=${OUT}/run_network.slurm
cat > ${JOB} <<EOF
#!/bin/bash
#SBATCH --job-name=net_${SEQ}
#SBATCH --partition=${PART}
#SBATCH --account=${ACCOUNT}
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --output=${OUT}/run_network_%j.out
export CYS_REPO=${CYS_REPO}
source ${CYS_REPO}/config/paths.sh
if [ -n "\${CYS_R_MODULE}" ]; then module load \${CYS_R_MODULE}; fi
${CMD}
EOF
J=$(sbatch --parsable ${DEP:+--dependency=${DEP}} ${JOB}); echo "${SEQ} network: job ${J}"
