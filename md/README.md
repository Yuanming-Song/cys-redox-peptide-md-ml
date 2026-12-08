# md/ — MARTINI simulations of a Cys peptide

`run_sequence.sh` builds and runs the two systems of the paper for any sequence of 2–10 residues with Cys at any
position: the monomer (300 free chains) and the disulfide-linked dimer (150 dimers, 300 chains).

```
md/run_sequence.sh --seq CAS                         # paper settings; one Slurm job per state
md/run_sequence.sh --seq KLVCF --ns 10 --cpus 16     # 10 ns run
md/run_list.sh --list examples/sequences.txt         # a list of sequences as one Slurm array
```

Outputs go to `runs/<SEQ>/{monomer,dimer}/`; the trajectory is `<S_E_Q>_CG_md.xtc` with `<S_E_Q>_CG_md.gro`.

## Steps (md/lib/setup_and_run.sh)

1. `lib/build_backbone.py` writes an extended backbone (beta-strand torsions) of the right length.
2. `lib/build_aa.tcl` (VMD psfgen, CHARMM36) places the side chains of the sequence.
3. martinize.py (MARTINI 2.2, secondary structure E for every residue) gives the coarse-grained monomer.
4. `lib/make_dimer.py` writes the dimer topology exactly as martinize does for two chains linked through Cys
   (0.24 nm constraint between the Cys side-chain beads) and places the second chain.
5. GROMACS: insert the peptides, solvate with MARTINI water, neutralize with Na+/Cl−, minimize, equilibrate
   (Berendsen, 20 fs) and run the production (`mdp/production.mdp`).

## Options and paper defaults

| Option | Default (paper) |
|---|---|
| `--nchains` | 300 peptide chains (dimer: 150 molecules) |
| `--box` | 11 nm (2-mer), 13 nm (3-mer), 14.3 nm (4-mer); longer peptides: (731 nm³ × length)^(1/3), the volume per residue of the 3- and 4-mer boxes |
| `--insert-box` | 12.5 nm for 3-mers, otherwise equal to `--box` |
| `--ns`, `--dt`, `--nstxout` | 50 ns, 0.025 ps, 5000 steps (125 ps per frame, 401 frames) |
| `--temp` | 300 K (v-rescale, τ = 1 ps; Parrinello–Rahman 1 bar, τ = 12 ps) |
| `--ff` | martini22 |
| `--gmx`, `--cpus`, `--time`, `--partition`, `--account`, `--mem` | config `gmx`, 40, 24:00:00, standard, config `slurm_account`, 16G |
| `--local`, `--dry-run` | run in the current shell / write the job scripts only |

Set the tool paths (`vmd`, `martinize`, `martinize_python`, `charmm_toppar`, `gmx`, `md_modules`) in
`config/paths.local.yml`. Edit `mdp/*.mdp` to change any other run parameter; `@TEMP@`, `@DT@`, `@NSTEPS@` and
`@NSTXOUT@` are filled from the options.

The folders `setup/`, `templates/` and `aggregation_propensity/` hold the per-length scripts used to produce the
paper's simulations and aggregation propensities.
