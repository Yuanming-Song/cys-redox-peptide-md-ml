#!/usr/bin/env python3
"""Identify the chemical meaning of PC1 of the iter2 prediction representation.

Setup
-----
The previous analysis (effective_dimensionality.py) showed that the first
principal component of the 5 120-d flattened pre-head representation alone
explains R² = 0.51 of test-set ΔEdge under linear regression.  This script
asks: **which chemical axis does PC1 correspond to?**

Method
------
1. Forward iter1+iter2 test sequences through the encoder; collect the
   flattened pre-head vector  X ∈ ℝ^{N × 5120}  and PC1, PC2 scores per
   sequence (PCA is recomputed locally — no dependency on prior outputs).
2. For each amino acid r ∈ {A..Y}:
     - mean_PC1(r) = mean over test sequences containing r of PC1 score
     - mean_PC2(r) = analogous
     - mean_DEdge(r) = mean true ΔEdge over the same sequences
   This mirrors the per-residue averaging in embedding_probe.py for
   continuity with that earlier analysis.
3. Report correlations:
     - across the 20 residues: mean_PC1 ↔ mean_DEdge
     - across all sequences: PC1 score ↔ true ΔEdge
4. Plot residues in (mean_PC1, mean_DEdge) space, color-coded by chemistry
   class (aromatic / acidic / amide / basic / hydrophobic).

Outputs → <output-dir>/
  per_sequence_pc.csv          PC1, PC2, TrueDEdge, Sequence per test seq
  per_residue_pc.csv           Residue, MeanPC1, MeanPC2, MeanTrueDEdge,
                               Count, ChemClass
  pc1_chemistry_summary.json   correlations + sign convention notes
  pc1_residue_chemistry.png    residue-level scatter (the figure)
  pc1_per_sequence.png         per-sequence PC1 vs ΔEdge (sanity check)
"""

import argparse
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]   # repository root
sys.path.insert(0, str(ROOT / 'ml' / 'lib'))

from models_seq_OG import Transformer
from utils_seq import make_data

AA_ORDER = list('ACDEFGHIKLMNPQRSTVWY')

# Chemistry grouping for color coding the residue scatter.
CHEM_CLASS = {
    'F': 'aromatic',  'W': 'aromatic',  'Y': 'aromatic',  'H': 'aromatic',
    'D': 'acidic',    'E': 'acidic',
    'N': 'amide',     'Q': 'amide',     'S': 'amide',     'T': 'amide',
    'K': 'basic',     'R': 'basic',
    'A': 'hydrophobic', 'V': 'hydrophobic', 'L': 'hydrophobic',
    'I': 'hydrophobic', 'M': 'hydrophobic', 'P': 'hydrophobic',
    'G': 'hydrophobic', 'C': 'hydrophobic',
}

CLASS_COLOR = {
    'aromatic':    '#d62728',
    'acidic':      '#1f77b4',
    'amide':       '#2ca02c',
    'basic':       '#ff7f0e',
    'hydrophobic': '#7f7f7f',
}


def build_args(label_min, label_max):
    args = SimpleNamespace()
    args.src_len        = 10
    args.src_vocab_size = 21
    args.d_model        = 512
    args.d_ff           = 2048
    args.d_k = args.d_v = 64
    args.n_heads        = 8
    args.n_layers       = 6
    args.task_type      = 'Regression'
    args.min            = label_min
    args.max            = label_max
    return args


def load_split(path):
    df = pd.read_csv(path).dropna(subset=['Feature', 'Label'])
    df['Label'] = df['Label'].astype(float)
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ckpt',        required=True)
    ap.add_argument('--iter1-train', required=True)
    ap.add_argument('--iter1-val',   required=True)
    ap.add_argument('--iter1-test',  required=True)
    ap.add_argument('--iter2-train', required=True)
    ap.add_argument('--iter2-val',   required=True)
    ap.add_argument('--iter2-test',  required=True)
    ap.add_argument('--batch-size',  type=int, default=64)
    ap.add_argument('--output-dir',  required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── Pool labels for sigmoid scaling (matches training) ─────────────────────
    all_labels = np.concatenate([
        load_split(args.iter1_train)['Label'].values,
        load_split(args.iter1_val)['Label'].values,
        load_split(args.iter1_test)['Label'].values,
        load_split(args.iter2_train)['Label'].values,
        load_split(args.iter2_val)['Label'].values,
        load_split(args.iter2_test)['Label'].values,
    ])
    label_min = float(np.min(all_labels))
    label_max = float(np.max(all_labels))

    # ── Test set ───────────────────────────────────────────────────────────────
    iter1_df = load_split(args.iter1_test)
    iter2_df = load_split(args.iter2_test)
    test_df  = pd.concat([iter1_df, iter2_df], ignore_index=True)
    features = test_df['Feature'].astype(str).tolist()
    y        = test_df['Label'].values
    print(f"Test sequences: iter1={len(iter1_df)}  iter2={len(iter2_df)}  total={len(test_df)}")

    # ── Load model ─────────────────────────────────────────────────────────────
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Device: {device}")
    model_args = build_args(label_min, label_max)
    model = Transformer(model_args).to(device)
    state = torch.load(args.ckpt, map_location=device)
    model.load_state_dict(state)
    model.eval()

    enc_inputs = make_data(features, model_args.src_len)

    # ── Extract pre-head representations ───────────────────────────────────────
    feats = []
    with torch.no_grad():
        for b_idx, start in enumerate(range(0, len(features), args.batch_size)):
            end       = min(start + args.batch_size, len(features))
            batch_ids = enc_inputs[start:end].to(device)
            enc_out, _ = model.encoder(batch_ids)
            flat       = enc_out.reshape(enc_out.shape[0], -1)
            feats.append(flat.cpu().numpy())
            if b_idx % 10 == 0:
                print(f"  Extracted {end}/{len(features)} representations", flush=True)
    X = np.vstack(feats)
    print(f"X shape: {X.shape}")

    # ── PCA, take first two PCs ────────────────────────────────────────────────
    pca = PCA(n_components=2)
    X_pca = pca.fit_transform(X)
    print(f"PC1 var ratio = {pca.explained_variance_ratio_[0]:.3f}, "
          f"PC2 var ratio = {pca.explained_variance_ratio_[1]:.3f}")

    # ── Per-sequence table ─────────────────────────────────────────────────────
    seq_df = pd.DataFrame({
        'Sequence':  features,
        'TrueDEdge': y,
        'PC1':       X_pca[:, 0],
        'PC2':       X_pca[:, 1],
    })
    seq_df.to_csv(out_dir / 'per_sequence_pc.csv', index=False)

    # Sign convention: flip PC1 so that positive PC1 = positive ΔEdge (promoter).
    # PCA sign is arbitrary; this makes the chemistry label intuitive.
    seq_corr = float(np.corrcoef(seq_df['PC1'], seq_df['TrueDEdge'])[0, 1])
    flip = 1 if seq_corr >= 0 else -1
    if flip == -1:
        seq_df['PC1'] = -seq_df['PC1']
        X_pca[:, 0]   = -X_pca[:, 0]
        seq_corr      = float(np.corrcoef(seq_df['PC1'], seq_df['TrueDEdge'])[0, 1])
        print("PC1 sign flipped so that positive PC1 ↔ positive ΔEdge")
    print(f"Per-sequence corr(PC1, TrueDEdge) = {seq_corr:.3f}  (R² = {seq_corr**2:.3f})")

    # ── Per-residue aggregation ────────────────────────────────────────────────
    rows = []
    for aa in AA_ORDER:
        mask = seq_df['Sequence'].str.contains(aa, regex=False)
        sub  = seq_df[mask]
        if len(sub) == 0:
            continue
        rows.append({
            'Residue':       aa,
            'ChemClass':     CHEM_CLASS[aa],
            'MeanPC1':       float(sub['PC1'].mean()),
            'MeanPC2':       float(sub['PC2'].mean()),
            'MeanTrueDEdge': float(sub['TrueDEdge'].mean()),
            'Count':         int(len(sub)),
        })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_dir / 'per_residue_pc.csv', index=False)

    res_corr = float(np.corrcoef(res_df['MeanPC1'], res_df['MeanTrueDEdge'])[0, 1])
    print(f"Per-residue corr(MeanPC1, MeanTrueDEdge) = {res_corr:.3f}  "
          f"(R² = {res_corr**2:.3f})")

    # ── Summary JSON ───────────────────────────────────────────────────────────
    summary = {
        'pc1_explained_variance_ratio':  float(pca.explained_variance_ratio_[0]),
        'pc2_explained_variance_ratio':  float(pca.explained_variance_ratio_[1]),
        'pc1_sign_flipped':              flip == -1,
        'sign_convention':               'positive PC1 = ΔEdge-promoting',
        'corr_PC1_TrueDEdge_per_seq':    seq_corr,
        'r2_PC1_TrueDEdge_per_seq':      seq_corr ** 2,
        'corr_meanPC1_meanDEdge_residues': res_corr,
        'r2_meanPC1_meanDEdge_residues':   res_corr ** 2,
        'n_test':                        int(len(seq_df)),
        'residues_sorted_by_PC1':        res_df.sort_values('MeanPC1')['Residue'].tolist(),
    }
    (out_dir / 'pc1_chemistry_summary.json').write_text(json.dumps(summary, indent=2))

    # ── Plot 1: per-residue scatter (the figure) ───────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 5))
    for _, row in res_df.iterrows():
        ax.scatter(row['MeanPC1'], row['MeanTrueDEdge'],
                   color=CLASS_COLOR[row['ChemClass']], s=140, alpha=0.85,
                   edgecolor='k', lw=0.5, zorder=3)
        ax.annotate(row['Residue'],
                    (row['MeanPC1'], row['MeanTrueDEdge']),
                    textcoords='offset points', xytext=(6, 4),
                    fontsize=11, fontweight='bold', zorder=4)
    # OLS line
    reg = LinearRegression().fit(res_df[['MeanPC1']], res_df['MeanTrueDEdge'])
    xs = np.array([res_df['MeanPC1'].min(), res_df['MeanPC1'].max()])
    ax.plot(xs, reg.predict(xs.reshape(-1, 1)), color='gray', lw=1, ls='--', zorder=2)

    ax.axhline(0, color='gray', lw=0.5, alpha=0.5, zorder=1)
    ax.set_xlabel('Mean PC1 score (per residue)')
    ax.set_ylabel(r'Mean true $\Delta$Edge (per residue)')
    ax.set_title(f'PC1 chemistry: per-residue means  '
                 f'(r = {res_corr:.2f}, R² = {res_corr**2:.2f}, n=20)')

    # legend
    handles = [plt.Line2D([0], [0], marker='o', linestyle='None',
                          markerfacecolor=c, markeredgecolor='k',
                          markersize=10, label=cls)
               for cls, c in CLASS_COLOR.items()]
    ax.legend(handles=handles, loc='best', frameon=False, fontsize=9)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / 'pc1_residue_chemistry.png', dpi=200)
    fig.savefig(out_dir / 'pc1_residue_chemistry.pdf')
    plt.close(fig)

    # ── Plot 2: per-sequence sanity check ──────────────────────────────────────
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.scatter(seq_df['PC1'], seq_df['TrueDEdge'], s=6, alpha=0.35, color='steelblue')
    reg = LinearRegression().fit(seq_df[['PC1']], seq_df['TrueDEdge'])
    xs = np.array([seq_df['PC1'].min(), seq_df['PC1'].max()])
    ax.plot(xs, reg.predict(xs.reshape(-1, 1)), color='crimson', lw=1.5)
    ax.axhline(0, color='gray', lw=0.5)
    ax.set_xlabel('PC1 score (per sequence)')
    ax.set_ylabel(r'True $\Delta$Edge')
    ax.set_title(f'Per-sequence PC1 vs $\\Delta$Edge  '
                 f'(r = {seq_corr:.2f}, R² = {seq_corr**2:.2f}, n={len(seq_df)})')
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / 'pc1_per_sequence.png', dpi=200)
    plt.close(fig)

    # ── Print residue ordering for the report ──────────────────────────────────
    print("\nResidues sorted by MeanPC1 (most suppressing → most promoting):")
    print(res_df.sort_values('MeanPC1')[
        ['Residue', 'ChemClass', 'MeanPC1', 'MeanTrueDEdge', 'Count']
    ].to_string(index=False))
    print(f"\nAll outputs written to {out_dir}")


if __name__ == '__main__':
    main()
