# Redox-responsive assembly of cysteine peptides: simulation, network and machine-learning code

This repository holds the code and processed data behind the paper on how disulfide dimerization changes the
aggregation of short cysteine-containing peptides. Coarse-grained MARTINI simulations (2.1 for dipeptides, 2.2 for
tri- and tetrapeptides) of every di- and
tripeptide and of the tetrapeptides, as monomers and as disulfide-linked dimers, give contact networks of the
aggregates. ΔEdge, the change in intermolecular contacts on dimerization, ranks the redox response of each sequence.
Network Hamiltonian models (NHMs; exponential-family random graph models) describe how dimerization changes the
network structure, and a transformer encoder predicts ΔEdge from sequence and extends the screen beyond the
simulated set.

Zenodo data record: DOI [10.5281/zenodo.25088727](https://doi.org/10.5281/zenodo.25088727) (final MD frames, network statistics, ΔEdge per sequence,
NHM fits and database, trained transformer; file list in `external/README.md`).

## Run the workflow on your own peptides

Every step takes a sequence (one-letter code, 2–10 residues, containing Cys) and uses the paper's settings by default.
Run all commands from the repository root after the setup below.

```
./run_pipeline.sh --seq CAS                     # 1 MD -> 2 networks and ΔEdge -> 3 NHM, chained as Slurm jobs; 4 ML prediction
```

| Step | Command | Output |
|---|---|---|
| 1 MD, monomer and disulfide-linked dimer | `md/run_sequence.sh --seq CAS` (one sequence) or `md/run_list.sh --list examples/sequences.txt` (Slurm array) | `runs/CAS/{monomer,dimer}/C_A_S_CG_md.xtc` |
| 2 contact networks, statistics, ΔEdge | `network/run_sequence.sh --seq CAS` | `runs/CAS/network/CAS_network.csv`, edgelists |
| 3 NHM fits | `nhm/run_sequence.sh --seq CAS` | `runs/CAS/nhm/{monomer,dimer}/C_A_S_nhm_parameters.csv` |
| 4 ΔEdge prediction and attribution | `python ml/predict.py --seqs CAS KLVCF --attribution` | `predictions.csv` |
| 4b retraining on your labels | `python ml/retrain.py --labels my_labels.csv --out my_model` | weights, `label_range.json` |

Each folder README (`md/`, `network/`, `nhm/`, `ml/`) lists the options and their paper defaults. `examples/CAS/`
shows a complete worked example with the expected output.

## Layout

| Folder | Contents |
|---|---|
| `md/` | `run_sequence.sh`, `run_list.sh` and their helpers (`lib/`, `mdp/`, `forcefield/`); per-length scripts of the paper's simulations (`setup/`, `templates/`) and aggregation propensity from SASA (`aggregation_propensity/`) |
| `network/` | `run_sequence.sh` and `sequence_network.R`; contact functions (`lib/`); population-wide edgelists and statistics (`edgelist/`), monomer pair-edge correction (`pair_edge_correction/`), ΔEdge, mutation, topology and network-metric analyses (`analysis/`) |
| `nhm/` | `run_sequence.sh`; NHM fit (`fit/`) and population-wide NHM summaries (`analysis/`) |
| `ml/` | `predict.py`, `retrain.py`; transformer model code (`lib/`); the paper's training and interpretability runs (`scripts/`, `analysis/`) |
| `review_tests/` | ΔEdge noise floor (`noise_floor/`) and aggregate-level changes on dimerization (`aggregates/`) |
| `run_pipeline.sh`, `examples/` | one-command workflow for a sequence; example inputs and a worked example |
| `figures/` | one script per paper figure; `run_figures.sh` makes all of them in `figures/out/` |
| `data/` | processed inputs of the figures (CSV, RDS, RDA) |
| `external/` | Zenodo data, unpacked here (see `external/README.md`) |
| `config/` | machine settings (`paths.yml`) read by `paths.sh`, `paths.R` and `paths.py` |
| `env/` | Python environment (`environment.yml`) and R package list (`r_packages.txt`) |

## Setup

1. Clone the repository: `git clone https://github.com/Yuanming-Song/cys-redox-peptide-md-ml.git`.
1. Create the Python environment: `conda env create -f env/environment.yml`.
2. Install the R packages in `env/r_packages.txt` (R 4.5).
3. Copy `config/paths.yml` to `config/paths.local.yml` and fill in the Slurm account, R library and module, conda
   environment, GROMACS binary and modules, VMD, martinize.py with its Python 2 interpreter, and the CHARMM36 topology folder.
4. Download the Zenodo files and unpack the archives under `external/` (layout in `external/README.md`).
5. Run every script from the repository root. Shell and Slurm scripts read `config/paths.sh`; R scripts read
   `config/paths.R`, which defines `REPO`. Submit Slurm scripts from the root with `sbatch -A <account> <script>`.

## Paper figures

`bash figures/run_figures.sh` (or `sbatch -A <account> figures/run_figures.sh`) writes all figures to `figures/out/`.

| Output (figures/out/) | Script | Inputs |
|---|---|---|
| `fig1_network_metrics` | `figures/fig1_network_metrics.R` | `data/network/additional_states_last50/additional_states_last50_combined.csv` |
| `fig2_nhm_ab`, `figS_nhm_pca` | `figures/fig2_nhm.R` | `external/NHM/parameters/{monomer,dimer}/` |
| `fig3_stats_networks` | `figures/fig3_stats_networks.R` | `data/graphs/cases/`, `external/network/statistics/Tripeptide/tripeptide_network_stats_single_node.rda` |
| `fig5_edges_mutation` | `figures/fig5_edges_mutation.R` | `data/network/candidate_table_data/dedge_source.csv`, `data/network/mutation_analysis_analyzed_data.rda` |
| `fig6_af_validation` | `figures/fig6_af_validation.R` | `data/ml/iteration{1,2}/training/Sequential_Peptides_edges/` |
| `fig6g_pc1_chemistry` | `figures/fig6g_pc1_chemistry.py` | `data/ml/results/pc1_chemistry/per_residue_pc.csv` |
| `toc_graphic` | `figures/toc_graphic.R` | `data/graphs/representative_graphs.rds`, `data/graphs/realspace/frames/` |
| `figS3_topology` | `figures/figS3_topology.R` | `data/network/topology_last50/topology_fractions_last50.csv` |
| `figS_noise`, `figS_aggregates` | `figures/figS_noise_aggregates.R` | `data/review_tests/noise_floor/noise_per_sequence.csv`, `data/review_tests/aggregates/c3_tiers.csv` |
| `ml/effective_dim_overlay_logx` | `figures/figS_effective_dim.py` | `data/ml/results/effective_dimensionality/effective_dim_curves.csv` |
| `Edge_comparison_single_vs_non` | `figures/figS_edge_comparison_single_vs_non.R` | `external/network/statistics/Tripeptide/tripeptide_network_stats{,_single_node}.rda` |
| `Edge_definition_comparison` | `figures/figS_edge_definition_comparison.R` | (schematic) |

## Reproduce the paper's population-wide analyses

The population-wide scripts that produced the paper's data run in this order; each step reads the outputs of the steps before it.

1. **Simulations** (`md/setup/<length>/`): `submitjob_C*.sh` builds each sequence with VMD and martinize.py, solvates it,
   minimizes, equilibrates and runs the production MD with GROMACS (`Cys_stapled_*` for disulfide-linked dimers,
   `Cys_unstapled_*` for monomers). Trajectories go to `external/md/`.
2. **Aggregation propensity** (`md/aggregation_propensity/`): SASA of the initial and final frames gives AP for each
   sequence; results go to `data/ap/`.
3. **Contact networks** (`network/edgelist/`): `getEdge_<length>_martini.R` writes per-sequence edgelists for every frame
   (one node per peptide chain), `combine_edge_*.R` combines them, `network_stats_*.R` computes the sufficient statistics
   (job scripts in `network/edgelist/jobs/`). The ΔEdge and mutation analyses read the network statistics from
   `external/network/statistics/<Length>/`; copy newly computed statistics there to use them.
4. **Monomer pair-edge correction** (`network/pair_edge_correction/`): `make_manifest.R` lists the monomer edgelists,
   `clean_array_job.sh` runs `clean_monomer_pair_edges.R`, `compile_records.R` collects the records,
   `final_edges_job.sh` counts final-frame monomer edges, `submit_sufficient_stats.sh` recomputes the network statistics,
   and `patch_dedge.R` writes ΔEdge with the corrected monomer edge counts.
5. **ΔEdge and network analyses** (`network/analysis/`): `Edge_correlation_analyze_data.R` builds the ΔEdge table,
   `generate_candidate_tables.py` exports `dedge_source.csv` and the candidate tables, `Mutation_analysis_analyze_data.R`
   computes single-substitution changes, and the `topology_last50_*` and `additional_states_last50_*` scripts compute
   topology classes and network metrics over the final 50% of each trajectory.
6. **NHMs** (`nhm/fit/`): `batch_random_analysis.sh` submits `sequence_nhm_analysis.R` for each sequence and state; fits go
   to `external/nhm/NHM_out/`. `nhm/analysis/` and the figures read the fits from `external/NHM/parameters/`; place new
   fits there to use them.
7. **Transformer** (`ml/scripts/run_all.slurm`, GPU): builds the 70/15/15 splits, trains Iteration 1 and the Iteration 2
   curriculum model, then runs integrated gradients, PC1 residue chemistry, effective dimensionality and the embedding
   probe. The final model is `external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt`.
8. **Robustness tests** (`review_tests/`): ΔEdge noise floor (`noise_floor/`) and aggregate tiers (`aggregates/`).
9. **Figures**: `figures/run_figures.sh`.

## Definitions

- ΔEdge = (dimer edges − monomer edges) / 300 in the final frame, with one node per peptide chain (300 chains per box).
- Topology classes and network metrics use the mean over the final 50% of frames of each trajectory.

## Citation

Cite the paper and the Zenodo record (DOI above) when using this code or data.
