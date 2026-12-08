#!/bin/bash
# Run the MARTINI simulations of a list of sequences as one Slurm array (one task per sequence and state).
# Run from the repository root.
#
#   md/run_list.sh --list examples/sequences.txt                   # paper settings
#   md/run_list.sh --list my_peptides.txt --ns 10 --max-parallel 20
#
# --list FILE         one sequence per line (lines starting with # are skipped)       (required)
# --max-parallel N    tasks running at the same time                                   [50]
# All other options (--state, --outdir, --nchains, --box, --ns, --temp, --cpus, --time, --partition, --account, ...)
# are passed to md/run_sequence.sh; see its header for defaults.
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"
LIST=""; MAXP=50; STATE=both; OUTDIR=runs; CPUS=40; TIME=24:00:00; PART=standard; ACCOUNT=${CYS_SLURM_ACCOUNT}; MEM=16G; PASS=()
while [ $# -gt 0 ]; do case $1 in
  --list) LIST=$2; shift;; --max-parallel) MAXP=$2; shift;; --state) STATE=$2; shift;; --outdir) OUTDIR=$2; shift;;
  --cpus) CPUS=$2; shift;; --time) TIME=$2; shift;; --partition) PART=$2; shift;; --account) ACCOUNT=$2; shift;; --mem) MEM=$2; shift;;
  -h|--help) sed -n '2,12p' "$0"; exit 0;; *) PASS+=("$1" "$2"); shift;; esac; shift; done
[ -f "${LIST}" ] || { echo "--list FILE is required"; exit 1; }
OUTDIR=$(mkdir -p "${OUTDIR}" && cd "${OUTDIR}" && pwd)
STATES=${STATE}; [ "${STATE}" = both ] && STATES="monomer dimer"
TASKS=${OUTDIR}/md_tasks_$(date +%Y%m%d_%H%M%S).txt; : > ${TASKS}
grep -v '^\s*#' "${LIST}" | grep -v '^\s*$' | while read -r s; do for st in ${STATES}; do echo "${s} ${st}" >> ${TASKS}; done; done
N=$(wc -l < ${TASKS})
mkdir -p ${OUTDIR}/logs
JOB=${TASKS%.txt}.slurm
cat > ${JOB} <<EOF
#!/bin/bash
#SBATCH --job-name=md_list
#SBATCH --partition=${PART}
#SBATCH --account=${ACCOUNT}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --array=1-${N}%${MAXP}
#SBATCH --output=${OUTDIR}/logs/md_%A_%a.out
export CYS_REPO=${CYS_REPO}
read -r SEQ ST <<< "\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" ${TASKS})"
cd ${CYS_REPO}
bash md/run_sequence.sh --seq \${SEQ} --state \${ST} --outdir ${OUTDIR} --cpus \${SLURM_CPUS_PER_TASK} --local ${PASS[*]:-}
EOF
J=$(sbatch --parsable ${JOB}); echo "array job ${J}: ${N} tasks (${TASKS})"
