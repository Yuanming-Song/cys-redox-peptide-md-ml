---
name: cys-peptide-paper
description: Repository guide for the cysteine-peptide redox-assembly paper (MARTINI MD, contact networks, ΔEdge, NHMs, transformer). Use before running the workflow on new peptide sequences, before changing or extending any analysis, figure or text in this repository, and before answering questions about how a result in the paper was produced.
---

# Cysteine-peptide paper: how to work in this repository

## Run the workflow on new sequences (main use)

Use these entry points, from the repository root, with the paper's settings as defaults:

| Step | Entry point | One-line usage |
|---|---|---|
| all steps | `run_pipeline.sh` | `./run_pipeline.sh --seq CAS` (MD → networks/ΔEdge → NHM as chained Slurm jobs, plus ML prediction) |
| 1 MD | `md/run_sequence.sh` | `md/run_sequence.sh --seq CAS [--ns 50 --nchains 300 --box auto --temp 300 --cpus 40]` |
| 1 MD, many | `md/run_list.sh` | `md/run_list.sh --list examples/sequences.txt` (Slurm array, one task per sequence and state) |
| 2 networks, ΔEdge | `network/run_sequence.sh` | `network/run_sequence.sh --seq CAS [--submit]` → `runs/CAS/network/CAS_network.csv` |
| 2 final-frame ΔEdge from released frames | `network/run_sequence.sh` | `network/run_sequence.sh --seq CAS --monomer-gro external/MD/final_frames/Tripeptide/monomer/CAS.gro --dimer-gro external/MD/final_frames/Tripeptide/dimer/CAS.gro` |
| 3 NHM | `nhm/run_sequence.sh` | `nhm/run_sequence.sh --seq CAS [--submit]` → `runs/CAS/nhm/{monomer,dimer}/` |
| 4 ML prediction | `ml/predict.py` | `python ml/predict.py --seqs CAS KLVCF --attribution --out predictions.csv` |
| 4b ML retraining | `ml/retrain.py` | `python ml/retrain.py --labels labels.csv --out my_model [--mode curriculum]` |

- Sequences: one-letter codes, 2–10 residues, containing Cys at any position.
- Paper MD settings: MARTINI 2.2, 300 chains (150 disulfide-linked dimers), box 11/13/14.3 nm for 2/3/4-mers,
  50 ns at 25 fs, frames every 125 ps, 300 K. Longer peptides get the same box volume per residue.
- Set tools and accounts in `config/paths.local.yml` (Slurm account, R module and library, conda environment, GROMACS
  binary and modules, VMD, martinize.py, CHARMM36 topology).
- The entry points reproduce the paper: network/run_sequence.sh gives edgelists identical to the paper's and the paper's
  ΔEdge for CAS from its trajectories; ml/predict.py gives the paper's test-set predictions (see VERIFY.md).
- Check a short run first (`--ns 2 --nstxout 1000`), then run the paper length.

## Repository map and pipeline order of the paper's population-wide analyses

1. `md/setup/<length>/` — build and run MARTINI 2.2 systems (300 peptide chains per box; dimers as 150 disulfide-linked pairs).
2. `md/aggregation_propensity/` — aggregation propensity (AP) from SASA of the initial and final frames → `data/ap/`.
3. `network/edgelist/` — per-frame contact edgelists (one node per peptide chain), combined files, sufficient statistics.
4. `network/pair_edge_correction/` — remove the pair edges appended to monomer edgelists, recount final-frame monomer edges, write ΔEdge.
5. `network/analysis/` — ΔEdge table (`Edge_correlation_analyze_data.R`), `dedge_source.csv` and candidate tables (`generate_candidate_tables.py`), mutation analysis, topology classes and network metrics (final 50% window).
6. `nhm/fit/` — one NHM fit per sequence and state → `external/nhm/NHM_out/`; summaries in `nhm/analysis/` read the released fits in `external/NHM/parameters/`.
7. `ml/scripts/run_all.slurm` — splits → Iteration 1 → Iteration 2 curriculum → attribution and embedding analyses → `data/ml/results/`.
8. `review_tests/` — ΔEdge noise floor and aggregate tiers.
9. `figures/` — one script per figure; `figures/run_figures.sh` writes all of them to `figures/out/`.

Small processed inputs live in `data/`. Zenodo data (DOI 10.5281/zenodo.25088727: final MD frames, network statistics, ΔEdge per sequence, NHM fits and database, transformer weights) live in `external/` in the layout of `external/README.md`.

## Figure → script → inputs

| Output (figures/out/) | Script | Inputs |
|---|---|---|
| fig1_network_metrics | figures/fig1_network_metrics.R | data/network/additional_states_last50/additional_states_last50_combined.csv |
| fig2_nhm_ab, figS_nhm_pca | figures/fig2_nhm.R | external/NHM/parameters/ |
| fig3_stats_networks | figures/fig3_stats_networks.R | data/graphs/cases/, external/network/statistics/Tripeptide/tripeptide_network_stats_single_node.rda |
| fig5_edges_mutation | figures/fig5_edges_mutation.R | data/network/candidate_table_data/dedge_source.csv, data/network/mutation_analysis_analyzed_data.rda |
| fig6_af_validation | figures/fig6_af_validation.R | data/ml/iteration{1,2}/training/Sequential_Peptides_edges/ |
| fig6g_pc1_chemistry | figures/fig6g_pc1_chemistry.py | data/ml/results/pc1_chemistry/per_residue_pc.csv |
| toc_graphic | figures/toc_graphic.R | data/graphs/ |
| figS3_topology | figures/figS3_topology.R | data/network/topology_last50/topology_fractions_last50.csv |
| figS_noise, figS_aggregates | figures/figS_noise_aggregates.R | data/review_tests/ |
| ml/effective_dim_overlay_logx | figures/figS_effective_dim.py | data/ml/results/effective_dimensionality/ |
| Edge_comparison_single_vs_non | figures/figS_edge_comparison_single_vs_non.R | external/network/statistics/Tripeptide/ |
| Edge_definition_comparison | figures/figS_edge_definition_comparison.R | (schematic) |

## Settled conventions

- ΔEdge = (dimer edges − monomer edges) / 300 in the final frame (frame 202), one node per peptide chain. Take ΔEdge from `data/network/candidate_table_data/dedge_source.csv`.
- Use monomer edgelists after the pair-edge correction (`network/pair_edge_correction/`); `network/run_sequence.sh` writes corrected monomer edgelists directly.
- Compute topology classes and network metrics as the mean over the final 50% of frames (frames floor(n/2)+1..n).
- Take NHM parameters from `external/NHM/parameters/{monomer,dimer}/<sequence>_nhm_parameters.csv` (final row of each file).
- Take the final transformer from `external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt` (Iteration 2 curriculum, learning rate 0.2, batch 1024), warm-started from `external/transformer/iteration1/Transformer_lr_0.2_bs_1024.pt`. Use the splits in `data/ml/iteration{1,2}/training/Sequential_Peptides_edges/`.
- Reuse the numbers already in `data/`; recompute a quantity only with the script listed for it above.

## Figure style

- Draw at the printed size (text width 6.5 in) with `theme_pub()` and save with `save_pub()` from `figures/common.R` (PNG 600 dpi via ragg, PDF via cairo).
- Use 7 pt text, panel letters as bold tags (a, b, c), compact legends placed in empty space, and axis titles in paper vocabulary.
- Keep titles out of the plot area; the caption carries the description.
- Write new figures to `figures/out/` and add a row to the table above and to `README.md`.

## Writing for readers (captions, README, comments, text)

- Use the paper's vocabulary (ΔEdge, aggregation propensity, NHM, sufficient statistics, Iteration 1/2); define each new term at first use.
- Write captions that say what is plotted, then end with the conclusion the panel supports.
- Phrase every statement positively, as what the data show or what to do.
- State each number with its unit and the quantity it measures.

## Running

- Run every script from the repository root; R scripts source `config/paths.R`, shell scripts source `config/paths.sh`.
- Put machine settings in `config/paths.local.yml`.
- Run heavy work (edgelists, NHM fits, network metrics, training) through Slurm: `sbatch -A <account> <script>`. Run model training on a GPU partition.
- Check a figure change by rerunning `figures/run_figures.sh` and comparing the new file with the previous one.
