#!/bin/bash
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
Cindex=2
rm */*mon*
#load file
module load gromacs/2022.1/gcc.8.4.0-cuda.11.7.1
# Define the list of natural amino acids excluding C
amino_acids=("A" "D" "E" "F" "G" "H" "I" "K" "L" "M" "N" "P" "Q" "R" "S" "T" "V" "W" "Y" "C")
${CYS_REPO}/md/aggregation_propensity/vdwradiigenerator.sh
for Cindex in 1 2; do
    outfile="SASA_result_Dipeptide_C${Cindex}_mon.dat"
    missing_vdw_log="missing_vdw.log"
    rm $outfile
    # Set main directory for all files
    maindir="${CYS_REPO}/external/md/Dipeptide/MARTINI21/Dipeptide_mon_C${Cindex}/"

    # Initialize the log file to record missing VDW radii
    echo "Missing VDW Radii Log" >$missing_vdw_log
    echo "=====================" >>$missing_vdw_log
    #run vdwradii.dat file generator

    # Loop through each amino acid for amino1
    for amino1 in "${amino_acids[@]}"; do
        # Loop through each amino acid for amino2
        for amino2 in "${amino_acids[@]}"; do
            if [[ "$Cindex" -eq 1 && "$amino1" != "C" ]]; then
                continue
            elif [[ "$Cindex" -eq 2 && "$amino2" != "C" ]]; then
                continue
            fi
            # Set the working directory
            workdir="${maindir}/${amino1}_${amino2}"

            # Check if the directory exists
            if [ ! -d "$workdir" ]; then
                echo "no dir $workdir"
                continue
            fi

            # Check if the .xtc file exists
            xtc_file="${workdir}/${amino1}_${amino2}_CG_md.xtc"
            if [ ! -f "$xtc_file" ]; then
                echo "no xtc ${amino1}_${amino2}"
                continue
            fi

            # Check if the .log file exists
            log_file="${workdir}/${amino1}_${amino2}_CG_md.log"
            if [ ! -f "$log_file" ]; then
                echo "no log file ${amino1}_${amino2}"
                continue
            fi

            # Check if the log file contains "Finished mdrun" in the last 10 lines
            if ! tail -n 10 "$log_file" | grep -q "^Finished mdrun"; then
                echo "job not finished ${amino1}_${amino2}"
                continue
            fi

            # Run gmx sasa
            gro_file="${workdir}/${amino1}_${amino2}_CG_solvated_ions.gro"
            output_xvg="out/${amino1}_${amino2}_mon.xvg"
            echo 1 | gmx sasa -f "$xtc_file" -s "$gro_file" -o "$output_xvg" >log/SASA_${amino1}_${amino2}_mon.log 2>&1

            output_xvgi="out/${amino1}_${amino2}_mon_ini.xvg"
            echo 1 | gmx sasa -f "$gro_file" -s "$gro_file" -o "$output_xvgi" >log/SASA_${amino1}_${amino2}_mon_ini.log 2>&1

            # Check if the log file contains the warning
            if grep -q "WARNING: could not" "log/SASA_${amino1}_${amino2}_mon_ini.log"; then
                echo "Missing VDW radii in ${amino1}_${amino2}: Skipping this loop." >>$missing_vdw_log
                continue
            fi

            # Extract the first row, second column, and the last row, second column, and calculate the ratio
            first_value=$(awk '/^[^@#]/ {print $2; exit}' "$output_xvgi")
            last_value=$(awk 'END {print $2}' "$output_xvg")

            if [ -n "$first_value" ] && [ -n "$last_value" ]; then
                ratio=$(echo "scale=2; $first_value / $last_value" | bc)
                echo "${amino1} ${amino2} $ratio" >>$outfile
            fi
        done
    done
done
