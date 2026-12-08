source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
#Generate pdb and psf file of stapled peptide

${CYS_VMD} -dispdev none -e pfsgen_GCG.tcl -args G C G AA_template_dimer_C3 > psfgen_GCG.log 2>&1

#go to minimization dir, and run it
cd minimization
#load namd
module load namd/2.14b2/gcc.8.4.0
#run min
namd2 min.namd.tcl > min.GCG.log 2>&1 

#go back 
cd ../

#write template pdb
${CYS_VMD} -dispdev none G_C_G.psf minimization/G_C_G_min.coor -e getPDBtemplate.tcl
