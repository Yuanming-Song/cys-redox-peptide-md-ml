# Usage: vmd -dispdev text -e extract_frames.tcl -args sample.tsv outdir
# Writes full-system frames fa and fb (0-based xtc indices) of each row as <id>_a.gro / <id>_b.gro
lassign $argv listfile outdir
set fp [open $listfile r]
gets $fp header
set cols [split $header "\t"]
while {[gets $fp line] >= 0} {
  set vals [split $line "\t"]
  foreach c $cols v $vals { set r($c) $v }
  if {[file exists $outdir/$r(id)_b.gro]} { puts "SKIP $r(id)"; continue }
  set m [mol new $r(gro) type gro waitfor all]
  animate delete all $m
  set step [expr {max(1, $r(fb) - $r(fa))}]
  mol addfile $r(xtc) type xtc first $r(fa) last $r(fb) step $step waitfor all molid $m
  set n [molinfo $m get numframes]
  set sel [atomselect $m all]
  if {$n == 2} {
    animate write gro $outdir/$r(id)_a.gro beg 0 end 0 waitfor all sel $sel $m
    animate write gro $outdir/$r(id)_b.gro beg 1 end 1 waitfor all sel $sel $m
  }
  puts "DONE $r(id) frames_loaded=$n"
  $sel delete
  mol delete $m
}
close $fp
quit
