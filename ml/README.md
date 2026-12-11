# ml/ — ΔEdge transformer: prediction, attribution, retraining

## Predict ΔEdge for any sequences

```
python ml/predict.py --seqs CAS DCMF KLVCF --out predictions.csv
python ml/predict.py --input my_sequences.txt --attribution --out predictions.csv
```

- Weights: `external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt` (Zenodo `05_transformer.tar.gz`); pass `--weights` for others.
- Output range: the model maps its sigmoid output onto the label range of its training set
  (`--label-range-csv`, default the Iteration 2 training labels; `--label-range-json` for models from `retrain.py`).
- `--attribution` adds integrated gradients (zero-embedding baseline, 50 steps; `IG_<pos>` signed, `IGmag_<pos>`
  magnitude) and attention rollout (`Rollout_<pos>`) per position, labelled from the termini (N, N+1, …, C).
- Sequences: 2–10 standard residues. The model was trained on di-, tri- and tetrapeptides; treat predictions for
  longer peptides as extrapolation and check them with `run_pipeline.sh`.

## Retrain on your own labels

```
python ml/retrain.py --labels my_labels.csv --out my_model                     # paper Iteration 1 settings
python ml/retrain.py --labels my_labels.csv --out my_model --mode curriculum   # paper Iteration 2 settings
python ml/predict.py --seqs CAS --weights my_model/Transformer_lr_0.2_bs_1024.pt --label-range-json my_model/label_range.json
```

`my_labels.csv` has columns `seq` and `dEdge` (for example the `seqname` and `dEdge` columns of
`network/run_sequence.sh` outputs). `retrain.py` makes a 70/15/15 split stratified by length and Cys position
(seed 42) and trains with the paper's settings: 6 encoder layers, 8 heads, d_model 512, SGD with learning rate 0.2,
batch 1024, 100 epochs, the weights with the lowest validation MSE kept. `--mode curriculum` starts from the released
Iteration 1 model and mixes the paper's Iteration 1 data with yours in 3 stages after a 10-epoch warm-up. Run
training on a GPU node, for example:

```
sbatch -A <account> -p gpu --gres=gpu:1 -c 4 --mem 32G -t 12:00:00 --wrap \
  "source config/paths.sh; source \$CYS_CONDA_SH; conda activate \$CYS_CONDA_ENV; python ml/retrain.py --labels my_labels.csv --out my_model"
```

`scripts/` (`run_all.slurm`) and `analysis/` reproduce the paper's training and interpretability analyses.
