# external/

Holds the data released on Zenodo: DOI [10.5281/zenodo.25088727](https://doi.org/10.5281/zenodo.25088727) (https://zenodo.org/records/25088727).
Download the files and unpack every archive here, or make `external` a symbolic link to the folder that holds them.

| Zenodo file | Unpacks to | Read by |
|---|---|---|
| `00_README.txt`, `00_MANIFEST.csv` | (description; file sizes and SHA-256 checksums) | |
| `01_MD_final_frames_{Dipeptide,Tripeptide,Tetrapeptide}.tar.xz` | `MD/final_frames/<Length>/<monomer\|dimer>/<SEQ>.gro` | `network/run_sequence.sh --monomer-gro/--dimer-gro` (final-frame ΔEdge) |
| `02_network_statistics.tar.gz` | `network/statistics/<Length>/*_network_stats*.rda` | `figures/fig3_stats_networks.R`, `figures/figS_edge_comparison_single_vs_non.R`, `network/analysis/` |
| `03_dEdge_per_sequence.csv` | `03_dEdge_per_sequence.csv` | reference ΔEdge of all 28,557 sequences |
| `04_NHM.tar.gz` | `NHM/parameters/<monomer\|dimer>/<S_E_Q>_nhm_parameters.csv`, `NHM/nhm_analysis.db` | `figures/fig2_nhm.R`, `nhm/analysis/`, `network/analysis/generate_candidate_tables.py` |
| `05_transformer.tar.gz` | `transformer/iteration1/Transformer_lr_0.2_bs_1024.pt`, `transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt` | `ml/predict.py` (iteration 2, default), `ml/retrain.py --mode curriculum` (iteration 1) |

Each `.gro` final frame holds the peptide beads (positions in nm) and the box vectors on its last line.

When the population-wide pipeline is rerun, it writes MARTINI trajectories to `external/md/`, per-frame edgelists and
network statistics to `external/edgelist/`, NHM fits to `external/nhm/NHM_out/` and cluster sizes to
`external/csizedist/`. Copy statistics and fits into `network/statistics/` and `NHM/parameters/` to analyse them with
the scripts above. The per-sequence workflow (`run_pipeline.sh`) writes everything under `runs/`.
