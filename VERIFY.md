# Verification

## Workflow on a sequence (entry points)

All tests ran through Slurm on UCI HPC3 (GROMACS 2022.1 CPU build, R 4.4.2, Python 3.9 environment from `env/`).
Test sequence: CAS (Cys-Ala-Ser), one of the paper's tripeptides.

| Test | Command | Result |
|---|---|---|
| Edge extraction on the paper's CAS trajectories (frames 200–401) | `network/run_sequence.sh --seq CAS --monomer-dir <paper mon run> --dimer-dir <paper dis run> --first-frame 200` | monomer and dimer edgelists identical to the paper's stored edgelists in all 202 frames (the monomer file is the pair-edge-corrected one); monomer edges 296, dimer edges 1281, ΔEdge 3.2833, equal to the paper's `dedge_source.csv` row |
| Dimer topology | `md/lib/make_dimer.py` on a freshly built CAS monomer | every topology line identical to the paper's martinize dimer topology (`C_A_S_A+C_A_S_B.itp`); monomer topology identical to the paper's `C_A_S_A.itp` |
| Short MD, monomer and dimer | `md/run_sequence.sh --seq CAS --ns 2 --nstxout 1000 --cpus 16` | both runs finished (34 s each; 81 frames) |
| Network step on the short runs | `network/run_sequence.sh --seq CAS --submit` | `CAS_network.csv`: frames 40–81, monomer edges 233, dimer edges 475, ΔEdge 0.81 (aggregation still forming after 2 ns) |
| Full pipeline at paper settings | `./run_pipeline.sh --seq CAS --cpus 16` | MD 50 ns per state in 14 min; ΔEdge 3.19 (304 monomer, 1262 dimer edges; final-50% mean 3.27), paper 3.28; NHM fits submitted after the network job |
| Other lengths and the array runner | `md/run_list.sh --list CY,KLVCF --ns 1`, then `network/run_sequence.sh` | 2-mer CY (box 11 nm) and 5-mer KLVCF (box 15.4 nm, 300 Cl⁻ added for the Lys charges) built, ran and gave ΔEdge rows |
| NHM fit | `nhm/run_sequence.sh --seq CAS --submit` | short-run monomer fit: 17 min, 9 selected terms, parameter CSV written. Refit of the paper's own CAS dimer edgelists: 22 min, 9 selected terms; the paper's stored fit of the same edgelists has 8, and 6 terms are common to both (edges, k-star(2), degree(1), NSP(1), GWESP(0.05), GWESP(0.25)). The fit uses MCMC maximum-likelihood estimation and held-out deviance for term selection, so repeated fits of one network select similar but not identical term sets |
| ML prediction | `python ml/predict.py --seqs DCMF SQTC WACY RNRC PASC CAS --attribution` | predictions for the five Iteration 2 test sequences equal the paper's test predictions (largest difference 1.2×10⁻⁷); IG and rollout columns written for all six |
| ML retraining | `python ml/retrain.py --labels <2000 paper labels> --out model --epochs 2`, then `ml/predict.py --weights ... --label-range-json ...` | split 1,400/300/300, trained 2 epochs on CPU, wrote the weights and `label_range.json`; `ml/predict.py` loaded them and predicted CAS and KLVCF |

## Released data layout (Zenodo 10.5281/zenodo.25088727)

Run with `external/` in the Zenodo layout (`external/README.md`).

| Test | Command | Result |
|---|---|---|
| ML prediction from `external/transformer/` | `python ml/predict.py --seqs DCMF SQTC WACY --attribution` | equal to the paper's test predictions (largest difference 1.2×10⁻⁷) |
| Final-frame ΔEdge from `external/MD/final_frames/` | `network/run_sequence.sh --seq <S> --monomer-gro ... --dimer-gro ...` for CAS, CPL, VVC | ΔEdge 3.277, 0.780, −2.023; `03_dEdge_per_sequence.csv`: 3.283, 0.780, −2.007 (edge counts within 4 of the trajectory-based values; the released frames carry 0.001 nm coordinates and the exact box) |
| fig2 from `external/NHM/parameters/` | `Rscript figures/fig2_nhm.R` | `fig2_nhm_ab.png` and `figS_nhm_pca.png` identical (SHA-256) to the earlier runs |
| fig3 from `external/network/statistics/` | `Rscript figures/fig3_stats_networks.R` | `fig3_stats_networks.pdf` written, same size (1,912,243 bytes) as the manuscript figure |

## Figure reproduction

Each figure script was run from this repository (`figures/run_figures.sh`, Slurm, R 4.5.2, Python 3.9 environment from
`env/environment.yml`) and its output compared with the figure file in the submitted manuscript: SHA-256 first, then,
for PDFs (which embed a creation date), page rendering at 150 dpi and pixel comparison.

| Output | Result |
|---|---|
| fig1_network_metrics.png | identical file (SHA-256 match) |
| toc_graphic.png | identical file (SHA-256 match) |
| fig3_stats_networks.pdf | identical rendering (0 of 965,250 pixels differ) |
| fig5_edges_mutation.pdf | identical rendering (0 of 1,008,150 pixels differ) |
| fig6_af_validation.pdf | identical rendering (0 pixels differ) |
| figS3_topology.pdf | identical rendering (0 pixels differ) |
| figS_noise.pdf | identical rendering (0 pixels differ) |
| figS_aggregates.pdf | identical rendering (0 pixels differ) |
| ml/effective_dim_overlay_logx.pdf | identical rendering (0 pixels differ) |
| fig6g_pc1_chemistry.pdf | same content; the tight bounding box is 1 px taller (330 vs 329 px at 150 dpi) |
| fig2_nhm_ab.png, figS_nhm_pca.png | identical files (SHA-256 match) to the 2026-10-21 versions in the analysis figure folder; the PDFs in the manuscript folder are dated 2026-10-19 and show slightly different term-selection percentages and PCA loadings |
| Edge_comparison_single_vs_non.png | same data points, colours and layout; the axis-title font differs (system font of the machine that draws it) |
| Edge_definition_comparison.png | same two schematic networks; node positions come from a force-directed layout (igraph `layout_with_fr`), so they change from run to run |

Inputs from `external/` were read from the same files that are deposited on Zenodo (checksums in the Zenodo manifest).
