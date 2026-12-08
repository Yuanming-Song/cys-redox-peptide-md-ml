#!/bin/bash
# Build and run the MARTINI 2.2 simulations of one Cys peptide: monomer (unstapled) and disulfide-linked dimer (stapled).
# Run from the repository root. Each state gets its own Slurm job (or runs here with --local).
#
#   md/run_sequence.sh --seq CAS                       # paper settings, submit monomer and dimer jobs
#   md/run_sequence.sh --seq CAS --ns 2 --cpus 16     # short test run
#   md/run_sequence.sh --seq KLVCFF --state dimer --box 16 --local
#
# Options (defaults = paper settings):
#   --seq SEQ          one-letter sequence, length 2-10, containing Cys (required)
#   --state S          monomer | dimer | both                       [both]
#   --outdir DIR       runs are written to DIR/SEQ/{monomer,dimer}  [runs]
#   --nchains N        peptide chains per box (dimer: N/2 molecules) [300]
#   --box NM           cubic box edge in nm   [2-mer 11, 3-mer 13, 4-mer 14.3, longer: same volume per residue as 3/4-mers]
#   --insert-box NM    box used to insert the peptides              [3-mer 12.5, otherwise = --box]
#   --ns NS            production length in ns                       [50]
#   --dt PS            time step in ps                               [0.025]
#   --nstxout N        frame interval in steps                       [5000, i.e. 125 ps]
#   --temp K           temperature in K                              [300]
#   --ff FF            martini22 | martini21                         [martini22]
#   --cys-pos I        Cys position used for the disulfide           [first Cys]
#   --gmx BIN          GROMACS binary                                [config gmx]
#   --cpus N  --time HH:MM:SS  --partition P  --account A  --mem M  Slurm settings [40, 24:00:00, standard, config, 16G]
#   --local            run in this shell instead of submitting
#   --dry-run          write the job scripts only
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"
SEQ=""; STATE=both; OUTDIR=runs; NCHAINS=300; BOX=""; INSERT_BOX=""; NS=50; DT=0.025; NSTXOUT=5000; TEMP=300; FF=martini22
CYS_POS=0; CPUS=40; TIME=24:00:00; PART=standard; ACCOUNT=${CYS_SLURM_ACCOUNT}; MEM=16G; MODE=submit
while [ $# -gt 0 ]; do case $1 in
  --seq) SEQ=$2; shift;; --state) STATE=$2; shift;; --outdir) OUTDIR=$2; shift;; --nchains) NCHAINS=$2; shift;;
  --box) BOX=$2; shift;; --insert-box) INSERT_BOX=$2; shift;; --ns) NS=$2; shift;; --dt) DT=$2; shift;;
  --nstxout) NSTXOUT=$2; shift;; --temp) TEMP=$2; shift;; --ff) FF=$2; shift;; --cys-pos) CYS_POS=$2; shift;;
  --gmx) export CYS_GMX=$2; shift;; --cpus) CPUS=$2; shift;; --time) TIME=$2; shift;; --partition) PART=$2; shift;;
  --account) ACCOUNT=$2; shift;; --mem) MEM=$2; shift;; --local) MODE=local;; --dry-run) MODE=dry;;
  -h|--help) sed -n '2,27p' "$0"; exit 0;; *) echo "unknown option $1"; exit 1;; esac; shift; done
SEQ=$(echo "${SEQ}" | tr '[:lower:]' '[:upper:]' | tr -d '_ ')
[[ "${SEQ}" =~ ^[ACDEFGHIKLMNPQRSTVWY]{2,10}$ ]] || { echo "--seq must be 2-10 standard residues"; exit 1; }
[[ "${SEQ}" == *C* ]] || { echo "--seq must contain C"; exit 1; }
L=${#SEQ}
if [ -z "${BOX}" ]; then case ${L} in 2) BOX=11;; 3) BOX=13;; 4) BOX=14.3;;
  *) BOX=$(python3 -c "print(round((731.0 * ${L}) ** (1 / 3), 1))");; esac; fi
if [ -z "${INSERT_BOX}" ]; then if [ ${L} -eq 3 ] && [ "${BOX}" = "13" ]; then INSERT_BOX=12.5; else INSERT_BOX=${BOX}; fi; fi
STATES=${STATE}; [ "${STATE}" = both ] && STATES="monomer dimer"
OUTDIR=$(mkdir -p "${OUTDIR}" && cd "${OUTDIR}" && pwd)
for S in ${STATES}; do
  W=${OUTDIR}/${SEQ}/${S}; mkdir -p "${W}"
  VARS="SEQ=${SEQ} STATE=${S} WORKDIR=${W} BOX=${BOX} INSERT_BOX=${INSERT_BOX} NCHAINS=${NCHAINS} NS=${NS} DT=${DT} TEMP=${TEMP} NSTXOUT=${NSTXOUT} FF=${FF} CYS_POS=${CYS_POS} CYS_GMX=${CYS_GMX:-gmx}"
  if [ "${MODE}" = local ]; then
    env ${VARS} CPUS=${CPUS} CYS_REPO=${CYS_REPO} bash ${CYS_REPO}/md/lib/setup_and_run.sh; continue; fi
  JOB=${W}/run_md.slurm
  cat > ${JOB} <<EOF
#!/bin/bash
#SBATCH --job-name=md_${SEQ}_${S}
#SBATCH --partition=${PART}
#SBATCH --account=${ACCOUNT}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --output=${W}/run_md_%j.out
export CYS_REPO=${CYS_REPO}
env ${VARS} CPUS=\${SLURM_CPUS_PER_TASK} bash ${CYS_REPO}/md/lib/setup_and_run.sh
EOF
  if [ "${MODE}" = dry ]; then echo "wrote ${JOB}"; else J=$(sbatch --parsable ${JOB}); echo "${SEQ} ${S}: job ${J}"; fi
done
