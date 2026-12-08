#!/usr/bin/env python3
"""Residue embedding space analysis for the iteration2 Transformer.

Extracts the 20 amino acid embedding vectors (512-d) from the checkpoint,
reduces to 2D via PCA, and correlates embedding geometry with per-residue
mean dEdge (predicted and true) from the test results CSV.

Outputs -> data/ml/results/embedding_probe/
  residue_embedding_pca.csv      : residue, PC1, PC2, EmbNorm, MeanPredDEdge,
                                   MeanTrueDEdge, Count
  embedding_probe_summary.json   : PCA variance explained + norm/dEdge correlations
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[2]   # repository root
sys.path.insert(0, str(ROOT / 'ml' / 'lib'))

from utils_seq import src_vocab

AA_ORDER = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
            'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ckpt', required=True, help='Path to iteration2 .pt checkpoint')
    ap.add_argument('--test-results', required=True,
                    help='CSV with Feature, Prediction, Label columns')
    ap.add_argument('--output-dir', required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── Load embedding matrix from checkpoint ───────────────────────────────
    state = torch.load(args.ckpt, map_location='cpu')
    W = state['encoder.src_emb.weight'].float().numpy()   # [21, 512]
    aa_embs = np.array([W[src_vocab[aa]] for aa in AA_ORDER])  # [20, 512]
    aa_norms = np.linalg.norm(aa_embs, axis=1)             # [20]

    # ── Per-residue dEdge statistics from test results ───────────────────────
    df = pd.read_csv(args.test_results).dropna(subset=['Feature'])
    has_pred  = 'Prediction' in df.columns
    has_label = 'Label' in df.columns

    pred_by_aa  = {aa: [] for aa in AA_ORDER}
    true_by_aa  = {aa: [] for aa in AA_ORDER}

    for _, row in df.iterrows():
        for aa in str(row['Feature']):
            if aa not in pred_by_aa:
                continue
            if has_pred:
                pred_by_aa[aa].append(float(row['Prediction']))
            if has_label:
                true_by_aa[aa].append(float(row['Label']))

    # ── PCA on embedding vectors ─────────────────────────────────────────────
    pca = PCA(n_components=2)
    coords = pca.fit_transform(aa_embs)
    explained = pca.explained_variance_ratio_

    # ── Build result table ───────────────────────────────────────────────────
    rows = []
    for i, aa in enumerate(AA_ORDER):
        mean_pred = float(np.mean(pred_by_aa[aa])) if pred_by_aa[aa] else float('nan')
        mean_true = float(np.mean(true_by_aa[aa])) if true_by_aa[aa] else float('nan')
        rows.append({
            'Residue':       aa,
            'EmbNorm':       float(aa_norms[i]),
            'PC1':           float(coords[i, 0]),
            'PC2':           float(coords[i, 1]),
            'MeanPredDEdge': mean_pred,
            'MeanTrueDEdge': mean_true,
            'Count':         len(true_by_aa[aa]),
        })

    result_df = pd.DataFrame(rows)
    result_df.to_csv(out_dir / 'residue_embedding_pca.csv', index=False)

    # Correlations (norm vs mean dEdge)
    norms      = result_df['EmbNorm'].values
    mean_pred_arr = result_df['MeanPredDEdge'].values
    mean_true_arr = result_df['MeanTrueDEdge'].values

    corr_pred = float(np.corrcoef(norms, mean_pred_arr)[0, 1])
    corr_true = float(np.corrcoef(norms, mean_true_arr)[0, 1])

    summary = {
        'pca_explained_variance_ratio': [float(e) for e in explained],
        'corr_norm_vs_mean_pred_dedge': corr_pred,
        'corr_norm_vs_mean_true_dedge': corr_true,
        'residues': rows,
    }
    (out_dir / 'embedding_probe_summary.json').write_text(json.dumps(summary, indent=2))

    print(f"PCA variance explained: PC1={explained[0]:.3f}, PC2={explained[1]:.3f}")
    print(f"Corr(emb norm, mean pred dEdge): {corr_pred:.3f}")
    print(f"Corr(emb norm, mean true dEdge): {corr_true:.3f}")
    print("\nResidues sorted by mean true dEdge:")
    print(result_df.sort_values('MeanTrueDEdge', ascending=False).to_string(index=False))
    print(f"\nOutputs written to {out_dir}")


if __name__ == '__main__':
    main()
