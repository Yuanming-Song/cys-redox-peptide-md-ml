# Worked example: CAS (Cys-Ala-Ser)

CAS is one of the four tripeptides shown in Figure 3 of the paper (strong redox response, ΔEdge = 3.28).

## One command

```
./run_pipeline.sh --seq CAS --cpus 16 --time 4:00:00
```

This submits the monomer and dimer MD (50 ns each, about 15 min on 16 CPUs), then the network job, then the two NHM
fits, and writes the transformer prediction right away. Results appear in `runs/CAS/`.

## Step by step

```
md/run_sequence.sh --seq CAS --cpus 16 --time 4:00:00     # runs/CAS/{monomer,dimer}/C_A_S_CG_md.xtc
network/run_sequence.sh --seq CAS --submit                 # runs/CAS/network/CAS_network.csv
nhm/run_sequence.sh --seq CAS --submit                     # runs/CAS/nhm/{monomer,dimer}/C_A_S_nhm_parameters.csv
python ml/predict.py --seqs CAS --attribution --out runs/CAS/ml_prediction.csv
```

For a quick check of the tools, add `--ns 2 --nstxout 1000` to the MD step (about 1 min per state).

## Expected output

`runs/CAS/network/CAS_network.csv` (first columns), from a new 50 ns run with these scripts:

| seqname | n_frames | monomer_edges | dimer_edges | dEdge | dEdge_last50 |
|---|---|---|---|---|---|
| CAS | 202 | 304 | 1262 | 3.19 | 3.27 |

The paper's value from its own trajectories is ΔEdge = 3.28 (296 monomer and 1281 dimer edges). The new run differs
by 0.09, the size of the frame-to-frame spread of ΔEdge (median 0.10) in the SI noise-floor figure.

`runs/CAS/ml_prediction.csv`: predicted ΔEdge 2.37 with integrated-gradient and attention-rollout columns for the
N, N+1 and C positions.

`examples/sequences.txt` lists CAS and the three other Figure 3 cases (CPL, ASC, VVC) for `md/run_list.sh`.
