#!/bin/bash
#SBATCH --job-name=ml_transformer
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:A30:1
#SBATCH --time=12:00:00
#SBATCH --output=logs/ml/run_all_%j.out
#SBATCH --error=logs/ml/run_all_%j.err
# Transformer pipeline: 70/15/15 splits -> Iteration 1 -> Iteration 2 curriculum -> interpretability -> figure inputs.
# Submit from the repository root:  sbatch -A <account> ml/scripts/run_all.slurm
set -euo pipefail
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
cd ${CYS_REPO}
module load anaconda/2024.06; module load gcc/11.2.0
source ${CYS_CONDA_SH}
conda activate ${CYS_CONDA_ENV}
export PYTHONNOUSERSITE=1
export PYTHONPATH=${CYS_REPO}/ml/lib:${PYTHONPATH:-}
python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())"
D1=data/ml/iteration1/training/Sequential_Peptides_edges; D2=data/ml/iteration2/training/Sequential_Peptides_edges
M=external/ml/models; mkdir -p $M/iteration1 $M/iteration2

echo "== splits (70/15/15, stratified by length and Cys position; seed 42)"
python ml/scripts/build_splits.py

echo "== Iteration 1 (seed 5, 100 epochs, SGD lr 0.2, batch 1024)"
(cd data/ml/iteration1/training && python ${CYS_REPO}/ml/scripts/main_seq_OG.py)
mv data/ml/iteration1/training/Transformer_lr_0.2_bs_1024.pt $M/iteration1/

echo "== Iteration 2 curriculum (seed 42, warm-up 10, 3 stages)"
python ml/scripts/main_seq_curriculum.py --task_type Regression --seed 42 --epochs 100 --lr 0.2 --src_vocab_size 21 --src_len 10 \
  --batch_size 1024 --model Transformer --prev_model $M/iteration1/Transformer_lr_0.2_bs_1024.pt \
  --old_data_dir $D1 --new_data_dir $D2 --curriculum_steps 3 --warmup_epochs 10

CKPT=$M/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt
ARGS="--ckpt $CKPT --iter1-train $D1/ddedge_train_seqs.csv --iter1-val $D1/ddedge_valid_seqs.csv --iter1-test $D1/ddedge_test_seqs.csv --iter2-train $D2/dedge_train_seqs.csv --iter2-val $D2/dedge_valid_seqs.csv --iter2-test $D2/dedge_test_seqs.csv"
R=data/ml/results
echo "== integrated gradients"; python ml/analysis/ig_and_rollout.py $ARGS --ig-steps 50 --batch-size 32 --output-dir $R/ig_analysis
echo "== PC1 chemistry"; python ml/analysis/pc1_residue_chemistry.py $ARGS --batch-size 64 --output-dir $R/pc1_chemistry
echo "== effective dimensionality"; python ml/analysis/effective_dimensionality.py $ARGS --batch-size 64 --max-k 100000 --output-dir $R/effective_dimensionality
echo "== embedding probe"; python ml/analysis/embedding_probe.py --ckpt $CKPT --test-results $D2/curriculum_test_results_Transformer_lr_0.2_bs_1024.csv --output-dir $R/embedding_probe
echo "== done"
