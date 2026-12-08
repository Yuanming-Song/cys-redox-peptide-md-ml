#!/usr/bin/env python3
"""Effective dimensionality of the iter2 Transformer's prediction representation.

Question
--------
The encoder produces enc_outputs of shape [B, src_len=10, d_model=512]; the
regression head consumes the flattened vector of shape [B, 5120].  How many
PCA components of that 5120-d representation are needed to capture
  (a) the variance across test sequences (representational dimensionality)
  (b) the predictive signal for ΔEdge   (effective prediction dimensionality)
and how do those two curves compare?

Method
------
1. Forward the iter1+iter2 test sets through the encoder; collect the
   flattened pre-head vector per sequence.
2. PCA on the [N, 5120] matrix (N ≈ 2.5 k → at most ~N-1 nonzero PCs).
3. For each k = 1..max_k:
     cum_var(k) = Σ explained_variance_ratio_[1..k]
     cum_R²(k)  = R² of OLS  TrueDEdge ~ PC1 + … + PCk    (in-sample)
4. Single-number summary: participation ratio  (Σλ)² / Σλ²  — the standard
   "effective rank" of an eigenvalue spectrum.

Outputs → <output-dir>/
  effective_dim_summary.json   participation ratio, cutoffs, label range
  effective_dim_curves.csv     per-k cumulative variance + cumulative R²
  effective_dim_overlay.png    recommended figure (linear x)
  effective_dim_overlay_logx.png   same with log-x for early-k detail
  effective_dim_overlay.pdf    vector copy of the linear-x figure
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


def first_k_above(arr, threshold):
    above = np.where(arr >= threshold)[0]
    return int(above[0] + 1) if len(above) > 0 else None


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
    ap.add_argument('--max-k',       type=int, default=512,
                    help='Largest k for the per-k cumulative-R² sweep')
    ap.add_argument('--output-dir',  required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── Pool labels across all splits to set sigmoid scaling (matches training) ──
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
    print(f"Label range for scaling: [{label_min:.3f}, {label_max:.3f}]")

    # ── Test set (iter1 + iter2) ───────────────────────────────────────────────
    iter1_df = load_split(args.iter1_test)
    iter2_df = load_split(args.iter2_test)
    test_df  = pd.concat([iter1_df, iter2_df], ignore_index=True)
    features = test_df['Feature'].tolist()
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

    # ── Extract pre-head flattened representations ─────────────────────────────
    feats = []
    with torch.no_grad():
        for b_idx, start in enumerate(range(0, len(features), args.batch_size)):
            end       = min(start + args.batch_size, len(features))
            batch_ids = enc_inputs[start:end].to(device)
            enc_out, _ = model.encoder(batch_ids)                    # [B, 10, 512]
            flat       = enc_out.reshape(enc_out.shape[0], -1)        # [B, 5120]
            feats.append(flat.cpu().numpy())
            if b_idx % 10 == 0:
                print(f"  Extracted {end}/{len(features)} representations", flush=True)

    X = np.vstack(feats)
    print(f"Representation matrix X: {X.shape}")

    # ── PCA ────────────────────────────────────────────────────────────────────
    n_comp = min(X.shape[0] - 1, X.shape[1])
    print(f"Running PCA with n_components={n_comp} ...")
    pca = PCA(n_components=n_comp)
    X_pca   = pca.fit_transform(X)
    eigvals = pca.explained_variance_
    var_ratio = pca.explained_variance_ratio_
    cum_var   = np.cumsum(var_ratio)
    print(f"  Cum var at k=10:  {cum_var[min(9, n_comp-1)]:.3f}")
    print(f"  Cum var at k=50:  {cum_var[min(49, n_comp-1)]:.3f}")
    print(f"  Cum var at k=100: {cum_var[min(99, n_comp-1)]:.3f}")

    participation_ratio = float((eigvals.sum() ** 2) / (eigvals ** 2).sum())
    print(f"  Participation ratio (effective rank): {participation_ratio:.1f}  "
          f"(out of {X.shape[1]} ambient dims)")

    # ── Per-k cumulative regression R² ─────────────────────────────────────────
    # PCA columns are orthogonal, so cum R²(k) = Σ_{i=1..k} corr(y, PC_i)².
    # This avoids refitting OLS at every k and runs in O(N · k_max) instead
    # of O(N · k_max²).
    max_k = min(args.max_k, n_comp)
    ks = np.arange(1, max_k + 1)
    y_centered    = y - y.mean()
    y_var         = float((y_centered ** 2).sum())
    pcs           = X_pca[:, :max_k]
    pcs_centered  = pcs - pcs.mean(axis=0, keepdims=True)
    cov_y_pcs     = (y_centered[:, None] * pcs_centered).sum(axis=0)
    pc_var        = (pcs_centered ** 2).sum(axis=0)
    r2_per_pc     = (cov_y_pcs ** 2) / (pc_var * y_var)
    cum_r2        = np.cumsum(r2_per_pc)
    print(f"  Cum R² at k=10:   {cum_r2[min(9, max_k-1)]:.3f}")
    print(f"  Cum R² at k=50:   {cum_r2[min(49, max_k-1)]:.3f}")
    print(f"  Cum R² at k=100:  {cum_r2[min(99, max_k-1)]:.3f}")
    print(f"  Cum R² at k=500:  {cum_r2[min(499, max_k-1)]:.3f}")
    print(f"  Cum R² at k=N-1:  {cum_r2[-1]:.3f}")

    # ── Save curves ────────────────────────────────────────────────────────────
    curves_df = pd.DataFrame({
        'k':              ks,
        'eigenvalue':     eigvals[:max_k],
        'var_ratio':      var_ratio[:max_k],
        'cumulative_var': cum_var[:max_k],
        'cumulative_r2':  cum_r2,
    })
    curves_df.to_csv(out_dir / 'effective_dim_curves.csv', index=False)

    cutoffs = {
        'k_var50':  first_k_above(cum_var[:max_k], 0.50),
        'k_var90':  first_k_above(cum_var[:max_k], 0.90),
        'k_var95':  first_k_above(cum_var[:max_k], 0.95),
        'k_var99':  first_k_above(cum_var[:max_k], 0.99),
        'k_r2_50':  first_k_above(cum_r2,          0.50),
        'k_r2_75':  first_k_above(cum_r2,          0.75),
        'k_r2_90':  first_k_above(cum_r2,          0.90),
        'k_r2_95':  first_k_above(cum_r2,          0.95),
        'k_r2_99':  first_k_above(cum_r2,          0.99),
    }

    summary = {
        'representation_shape':    list(X.shape),
        'n_components':            int(n_comp),
        'max_k_swept':             int(max_k),
        'participation_ratio':     participation_ratio,
        'label_range_for_scaling': [label_min, label_max],
        'test_sequences':          {'iter1': int(len(iter1_df)),
                                    'iter2': int(len(iter2_df)),
                                    'total': int(len(test_df))},
        'cutoffs':                 cutoffs,
        'cum_var_at': {str(k): float(cum_var[min(k-1, n_comp-1)])
                       for k in [1, 5, 10, 25, 50, 100, 200, 500]},
        'cum_r2_at':  {str(k): float(cum_r2[min(k-1, max_k-1)])
                       for k in [1, 5, 10, 25, 50, 100, 200, 500] if k <= max_k},
    }
    (out_dir / 'effective_dim_summary.json').write_text(json.dumps(summary, indent=2))

    # ── Plot: variance vs prediction overlay ───────────────────────────────────
    def make_plot(log_x: bool, fname: str):
        fig, ax = plt.subplots(figsize=(7.5, 4.8))
        ax.plot(ks, cum_var[:max_k], color='steelblue', lw=2.2,
                label='Cumulative explained variance')
        ax.plot(ks, cum_r2,           color='crimson',   lw=2.2,
                label=r'Cumulative $R^2$ ($\Delta$Edge $\sim$ PC$_{1..k}$)')
        for thr, ls in [(0.5, ':'), (0.9, ':'), (0.95, ':')]:
            ax.axhline(thr, color='gray', lw=0.7, ls=ls, alpha=0.6)
        # annotate cutoffs
        if cutoffs['k_var90']:
            ax.axvline(cutoffs['k_var90'], color='steelblue', lw=0.7, ls='--', alpha=0.6)
        if cutoffs['k_r2_90']:
            ax.axvline(cutoffs['k_r2_90'], color='crimson',   lw=0.7, ls='--', alpha=0.6)
        ax.set_xlabel('Number of principal components, $k$')
        ax.set_ylabel('Cumulative fraction')
        ax.set_xlim(1, max_k)
        ax.set_ylim(0, 1.02)
        if log_x:
            ax.set_xscale('log')
        ax.set_title(f'Effective dimensionality of iter2 prediction representation '
                     f'(test n={len(test_df)})')
        ax.legend(loc='lower right', frameon=False)
        ax.grid(alpha=0.3, which='both')
        fig.tight_layout()
        fig.savefig(out_dir / fname, dpi=200)
        if fname.endswith('.png') and not log_x:
            fig.savefig(out_dir / fname.replace('.png', '.pdf'))
        plt.close(fig)

    make_plot(log_x=False, fname='effective_dim_overlay.png')
    make_plot(log_x=True,  fname='effective_dim_overlay_logx.png')

    print(f"\nCutoffs: {cutoffs}")
    print(f"All outputs written to {out_dir}")


if __name__ == '__main__':
    main()
