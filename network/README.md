# network/ — contact networks and ΔEdge of a sequence

`run_sequence.sh` turns the monomer and dimer trajectories of one sequence into contact edgelists, the paper's
network statistics and ΔEdge.

```
network/run_sequence.sh --seq CAS                     # runs/CAS/{monomer,dimer} -> runs/CAS/network
network/run_sequence.sh --seq CAS --submit            # as a Slurm job
network/run_sequence.sh --seq CAS --monomer-dir /data/CAS_mon --dimer-dir /data/CAS_dim --out results/CAS
```

## Final frames from Zenodo

The released final frames (`external/MD/final_frames/<Length>/<monomer|dimer>/<SEQ>.gro`) give the final-frame ΔEdge
of any simulated sequence without the trajectories:

```
network/run_sequence.sh --seq CAS --out results/CAS \
    --monomer-gro external/MD/final_frames/Tripeptide/monomer/CAS.gro --dimer-gro external/MD/final_frames/Tripeptide/dimer/CAS.gro
```

`--monomer-gro` and `--dimer-gro` take any single-frame `.gro` that lists the peptide beads in topology order with the
box on its last line, for example the last frame of a user trajectory written with `gmx trjconv -dump`. The output row
has `n_frames` = 1 and the `*_last50` columns equal the final-frame values.

## Definitions (paper)

- One node per peptide chain (300 per box). Two chains are in contact when any two of their beads are within
  0.55 nm (`lib/MARTINIcutoff.R`, minimum-image convention).
- The dimer network also holds the S–S edge of each dimer. The monomer network holds intermolecular contacts only.
- Frames: every saved frame from `--first-frame` to the end. The default is half of the frames, which for the paper's
  50 ns runs (401 frames) is frames 200–401.
- ΔEdge = (dimer edges − monomer edges) / number of chains, in the final frame. The `*_last50` columns use the mean
  over the final 50% of the analysed frames.

## Output

- `<out>/<SEQ>_network.csv`: one row with `seqname, peptide_length, C_position, n_chains, n_frames, monomer_edges,
  dimer_edges, dEdge, monomer_edges_last50, dimer_edges_last50, dEdge_last50` and the final-frame sufficient
  statistics (`kstar2, nsp1, nsp2, esp0, esp1, cycle4`) of both states.
- `<out>/edgelists/monomer/<S_E_Q>.rda` and `<out>/edgelists/dimer/<S_E_Q>_single_node.rda`: one edge matrix per
  frame (object `edgelist`), the input of `nhm/run_sequence.sh`.

Rows from several sequences combine with `head -1` of one file plus `tail -n +2` of all of them.

The folders `edgelist/`, `pair_edge_correction/` and `analysis/` hold the population-wide scripts used for the paper.
