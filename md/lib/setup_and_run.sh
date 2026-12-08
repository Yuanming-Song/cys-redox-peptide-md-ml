#!/bin/bash
# Build and run one MARTINI system (one sequence, one state). md/run_sequence.sh sets the variables below.
#   SEQ STATE WORKDIR BOX INSERT_BOX NCHAINS NS DT TEMP NSTXOUT FF CPUS CYS_POS
set -euo pipefail
source "${CYS_REPO}/config/paths.sh"
if [ -n "${CYS_MD_MODULES}" ]; then module load ${CYS_MD_MODULES}; fi
GMX=${CYS_GMX:-gmx}
L=${#SEQ}
U=$(echo "${SEQ}" | sed 's/./&_/g; s/_$//')            # C_A_S
LETTERS=$(echo "${SEQ}" | sed 's/./& /g; s/ $//')       # "C A S"
SS=$(printf 'E%.0s' $(seq 1 ${L}))
FFDIR=${CYS_REPO}/md/forcefield
case ${FF} in martini21) FFITP=martini_v2.1.itp ;; *) FFITP=martini_v2.2.itp ;; esac
mkdir -p "${WORKDIR}"; cd "${WORKDIR}"
echo "== ${SEQ} ${STATE}: ${NCHAINS} peptide chains, box ${BOX} nm, ${NS} ns at ${TEMP} K, ${FF}"

# 1. all-atom peptide (CHARMM36) on an extended backbone
python3 ${CYS_REPO}/md/lib/build_backbone.py --length ${L} --out backbone.pdb
${CYS_VMD} -dispdev none -e ${CYS_REPO}/md/lib/build_aa.tcl -args backbone.pdb ${U} ${LETTERS} > build_aa.log 2>&1
sed -i 's/HSD/HIS/g' ${U}.pdb

# 2. coarse-grained monomer (martinize, beta-strand backbone as in the paper)
${CYS_MARTINIZE_PYTHON:-python2.7} ${CYS_MARTINIZE} -f ${U}.pdb -o ${U}_CG_monomer.top -x ${U}_CG_monomer.pdb \
    -ff ${FF} -v -name ${U} -ss ${SS} > martinize.log 2>&1
if [ "${STATE}" = "dimer" ]; then
  MOL="${U}_A+${U}_B"; NMOL=$((NCHAINS / 2))
  python3 ${CYS_REPO}/md/lib/make_dimer.py --itp ${U}_A.itp --pdb ${U}_CG_monomer.pdb --name ${U} --cys ${CYS_POS} \
      --out-itp "${MOL}.itp" --out-pdb ${U}_CG.pdb
else
  MOL="${U}_A"; NMOL=${NCHAINS}; cp ${U}_CG_monomer.pdb ${U}_CG.pdb
fi

# 3. box: insert peptides, solvate, topology
${GMX} insert-molecules -box ${INSERT_BOX} ${INSERT_BOX} ${INSERT_BOX} -nmol ${NMOL} -ci ${U}_CG.pdb -radius 0.3 \
    -o ${U}_CG_Lattice.gro > insert.log 2>&1
NADD=$(grep -oE 'Added [0-9]+ molecules' insert.log | awk '{print $2}' | tail -1); NADD=${NADD:-${NMOL}}
[ "${NADD}" = "${NMOL}" ] || echo "WARNING: inserted ${NADD} of ${NMOL} molecules; increase --box"
${GMX} solvate -cp ${U}_CG_Lattice.gro -cs ${FFDIR}/water.gro -radius 0.21 -o ${U}_CG_solvated.gro \
    -box ${BOX} ${BOX} ${BOX} > solvate.log 2>&1
NW=$(grep 'Number of solvent molecules:' solvate.log | awk '{print $5}')
cat > ${U}_CG.top <<EOF
#include "${FFDIR}/${FFITP}"
#include "${FFDIR}/martini_v2.0_ions.itp"
#include "${MOL}.itp"

[ system ]
${U} ${STATE}

[ molecules ]
; name        number
${MOL} ${NADD}
W ${NW}
EOF

# 4. run parameters (paper values; run length, time step, output interval and temperature from the arguments)
NSTEPS=$(python3 -c "print(int(round(${NS} * 1000 / ${DT})))")
sed -e "s/@TEMP@/${TEMP}/g" ${CYS_REPO}/md/mdp/equilibration.mdp > equilibration.mdp
sed -e "s/@TEMP@/${TEMP}/g; s/@DT@/${DT}/; s/@NSTEPS@/${NSTEPS}/; s/@NSTXOUT@/${NSTXOUT}/" ${CYS_REPO}/md/mdp/production.mdp > production.mdp
cp ${CYS_REPO}/md/mdp/minimization.mdp minimization.mdp

# 5. minimize, neutralize, minimize, equilibrate, production
${GMX} grompp -p ${U}_CG.top -c ${U}_CG_solvated.gro -f minimization.mdp -o minimization.tpr -maxwarn 1 > gromppMin.log 2>&1
echo W | ${GMX} genion -s minimization.tpr -o ${U}_CG_solvated_ions.gro -neutral -rmin 0.5 -p ${U}_CG.top -nname CL- -pname NA+ > genion.log 2>&1
${GMX} grompp -p ${U}_CG.top -c ${U}_CG_solvated_ions.gro -f minimization.mdp -o minimization.tpr -maxwarn 1 > gromppMinIon.log 2>&1
${GMX} mdrun -nt ${CPUS} -deffnm minimization > minimization.log 2>&1
${GMX} grompp -p ${U}_CG.top -c minimization.gro -f equilibration.mdp -o equilibration.tpr -maxwarn 2 > gromppEqu.log 2>&1
${GMX} mdrun -nt ${CPUS} -deffnm equilibration > equilibration.log 2>&1
${GMX} grompp -p ${U}_CG.top -c equilibration.gro -f production.mdp -o ${U}_CG_md.tpr -maxwarn 1 > gromppMD.log 2>&1
${GMX} mdrun -nt ${CPUS} -deffnm ${U}_CG_md > ${U}_CG_md.screen.log 2>&1
echo "== done: ${WORKDIR}/${U}_CG_md.xtc"
