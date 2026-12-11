#!/bin/bash
#SBATCH --job-name=ig_trainrange
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:A30:1
#SBATCH --time=02:00:00
#SBATCH --output=logs/ml/ig_trainrange_%j.out
#SBATCH --error=logs/ml/ig_trainrange_%j.err
source "${CYS_REPO:-.}/config/paths.sh"   # defines CYS_REPO, tool paths and the Slurm account
# IG rerun with the model's training label range for output scaling (ig_and_rollout_trainrange.py).
set -euo pipefail
module load anaconda/2024.06; module load gcc/11.2.0
source ${CYS_CONDA_SH}
conda activate ${CYS_CONDA_ENV}
export PYTHONNOUSERSITE=1
cd ${CYS_REPO}; D1=data/ml/iteration1/training/Sequential_Peptides_edges; D2=data/ml/iteration2/training/Sequential_Peptides_edges
python ml/scripts/ig_and_rollout_trainrange.py --ckpt external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt \
  --iter1-train $D1/ddedge_train_seqs.csv --iter1-val $D1/ddedge_valid_seqs.csv --iter1-test $D1/ddedge_test_seqs.csv \
  --iter2-train $D2/dedge_train_seqs.csv --iter2-val $D2/dedge_valid_seqs.csv --iter2-test $D2/dedge_test_seqs.csv \
  --ig-steps 50 --batch-size 32 --output-dir data/ml/results/ig_analysis_trainrange
