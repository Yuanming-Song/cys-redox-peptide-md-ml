# All-atom (CHARMM36) peptide for one sequence: place the side chains on the backbone from build_backbone.py.
# vmd -dispdev none -e build_aa.tcl -args <backbone.pdb> <output prefix> <residue 1> <residue 2> ...   (one-letter codes)
package require psfgen
set bb  [lindex $argv 0]
set out [lindex $argv 1]
set seq [lrange $argv 2 end]
set aa_map {A ALA R ARG N ASN D ASP C CYS E GLU Q GLN G GLY H HSD I ILE L LEU K LYS M MET F PHE P PRO S SER T THR W TRP Y TYR V VAL}
topology $env(CYS_CHARMM_TOPPAR)/top_all36_prot.rtf
pdbalias residue HIS HSD
segment A {
    pdb $bb
    set i 1
    foreach aa $seq {
        mutate $i [dict get $aa_map $aa]
        incr i
    }
}
coordpdb $bb A
regenerate angles dihedrals
guesscoord
writepdb ${out}.pdb
writepsf ${out}.psf
exit
