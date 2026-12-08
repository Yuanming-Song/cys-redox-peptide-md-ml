#!/usr/bin/env python3
"""Integrated Gradients + Attention Rollout for the iteration2 Transformer.

Grouping scheme
---------------
Quantile thresholds are derived from the |dEdge| distribution across ALL
sequences (iter1 train+val+test + iter2 train+val+test).  dEdge = 0 is the
physical reference: it means dimer and monomer assemble equally.  Any deviation
from zero — in either direction — signals differential behaviour.

Three analysis groups are defined:
  Q1  : |dEdge| ≤ q25  — near-zero differential, both signs consolidated
  Q4+ : |dEdge| ≥ q75 AND dEdge > 0  — strongly dimer-favoring
  Q4- : |dEdge| ≥ q75 AND dEdge < 0  — strongly monomer-favoring
  (sequences in the middle two quartiles are excluded from IG analysis)

Position labeling
-----------------
Positions are terminus-anchored so that comparisons are meaningful across
sequences of different lengths (iter1 contains 3-mers; iter2 contains 4-mers):
  position 0        → 'N'
  position L-1      → 'C'
  position k (else) → 'N+k'
For a 3-mer: N, N+1, C.  For a 4-mer: N, N+1, N+2, C.

Methods
-------
1. Integrated Gradients (Sundararajan et al., 2017) — zero-embedding baseline;
   50-step Riemann approximation; satisfies completeness axiom.
2. Attention Rollout (Abnar & Zuidema, 2020) — propagates attention through
   all 6 encoder layers with residual-connection correction.

Outputs → <output-dir>/
  per_sequence_ig.csv          : one row per test sequence; group, dEdge,
                                 terminus-anchored IG + rollout columns
  ig_by_group_termpos.csv      : mean IG/rollout per (group, terminus_pos)
  ig_res_termpos_by_group.csv  : mean IG per (group, residue, terminus_pos)
  ig_summary.json              : thresholds, group counts, top-line results
"""

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]   # repository root
sys.path.insert(0, str(ROOT / 'ml' / 'lib'))

from models_seq_OG import Transformer, get_attn_pad_mask
from utils_seq import src_vocab, make_data

AA_LIST = [aa for aa in src_vocab if aa != 'Empty']

# All possible terminus-position labels (superset across 3- and 4-mers)
TERM_POSITIONS = ['N', 'N+1', 'N+2', 'C']


# ── Model helpers ──────────────────────────────────────────────────────────────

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


def forward_from_embeddings(model, emb, token_ids):
    """Forward pass using pre-computed embeddings (enables IG differentiation).

    emb       : [batch, src_len, d_model]  — differentiable input
    token_ids : [batch, src_len]            — used only for padding-mask
    """
    enc = model.encoder
    x = enc.pos_emb(emb.transpose(0, 1)).transpose(0, 1)
    mask = get_attn_pad_mask(token_ids, token_ids)
    for layer in enc.layers:
        x, _ = layer(x, mask)
    x = x.reshape(x.shape[0], -1)
    return model.decoder(x)


# ── Integrated Gradients ───────────────────────────────────────────────────────

def compute_ig(model, token_ids, n_steps=50):
    """Return signed IG and L2-magnitude per position, both [batch, src_len].

    Baseline: zero-embedding vector.
    Approximation: Riemann sum over n_steps interior interpolation points.
    """
    with torch.no_grad():
        actual_emb = model.encoder.src_emb(token_ids).float()   # [B, L, D]

    baseline_emb     = torch.zeros_like(actual_emb)
    accumulated_grad = torch.zeros_like(actual_emb)

    alphas = torch.linspace(0.0, 1.0, n_steps + 2)[1:-1]   # interior points

    for alpha in alphas:
        interp = (baseline_emb + alpha * (actual_emb - baseline_emb)).detach().requires_grad_(True)
        pred = forward_from_embeddings(model, interp, token_ids)
        pred.sum().backward()
        accumulated_grad += interp.grad.detach()

    avg_grad  = accumulated_grad / n_steps
    ig        = (actual_emb - baseline_emb) * avg_grad   # [B, L, D]

    ig_signed = ig.sum(dim=-1).cpu().numpy()    # [B, L]
    ig_mag    = ig.norm(dim=-1).cpu().numpy()   # [B, L]
    return ig_signed, ig_mag


# ── Attention Rollout ──────────────────────────────────────────────────────────

def compute_rollout(attns_per_layer):
    """Abnar & Zuidema (2020) attention rollout.

    attns_per_layer : list of [batch, n_heads, src_len, src_len]
    Returns         : [batch, src_len, src_len]
    """
    eye = torch.eye(attns_per_layer[0].shape[-1],
                    device=attns_per_layer[0].device).unsqueeze(0)
    rollout = None
    for layer_attn in attns_per_layer:
        A = layer_attn.mean(dim=1)                    # avg heads → [B, L, L]
        A = A + eye                                   # residual connection
        A = A / A.sum(dim=-1, keepdim=True)           # row-normalise
        rollout = A if rollout is None else torch.bmm(A, rollout)
    return rollout   # [B, L, L]


# ── Grouping and position utilities ───────────────────────────────────────────

def terminus_label(pos_idx, seq_len):
    """Return terminus-anchored label for 0-based pos_idx in sequence of seq_len."""
    if pos_idx == 0:
        return 'N'
    elif pos_idx == seq_len - 1:
        return 'C'
    else:
        return f'N+{pos_idx}'


def assign_group(dedge, q25, q75):
    abs_d = abs(dedge)
    if abs_d <= q25:
        return 'Q1'
    elif abs_d >= q75:
        return 'Q4+' if dedge > 0 else 'Q4-'
    else:
        return 'middle'


def residue_at_termpos(seq, term_label, aa):
    """True if residue aa occupies terminus position term_label in seq."""
    L = len(seq)
    if term_label == 'N':
        pos_idx = 0
    elif term_label == 'C':
        pos_idx = L - 1
    elif term_label.startswith('N+'):
        pos_idx = int(term_label[2:])
    else:
        return False
    return pos_idx < L and seq[pos_idx] == aa


def load_labels(csv_path):
    df = pd.read_csv(csv_path).dropna(subset=['Feature', 'Label'])
    return df['Label'].astype(float).values


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--ckpt',        required=True, help='Path to .pt checkpoint')
    ap.add_argument('--iter1-train', required=True)
    ap.add_argument('--iter1-val',   required=True)
    ap.add_argument('--iter1-test',  required=True)
    ap.add_argument('--iter2-train', required=True)
    ap.add_argument('--iter2-val',   required=True)
    ap.add_argument('--iter2-test',  required=True)
    ap.add_argument('--ig-steps',    type=int, default=50)
    ap.add_argument('--batch-size',  type=int, default=32)
    ap.add_argument('--output-dir',  required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── 1. Compute global |dEdge| quantile thresholds ─────────────────────────
    print("Loading all splits to compute global |dEdge| quantile thresholds...")
    all_labels = np.concatenate([
        load_labels(args.iter1_train),
        load_labels(args.iter1_val),
        load_labels(args.iter1_test),
        load_labels(args.iter2_train),
        load_labels(args.iter2_val),
        load_labels(args.iter2_test),
    ])
    abs_labels = np.abs(all_labels)
    q25 = float(np.percentile(abs_labels, 25))
    q75 = float(np.percentile(abs_labels, 75))
    print(f"  Total sequences pooled : {len(all_labels)}")
    print(f"  |dEdge| Q25 = {q25:.4f}   |dEdge| Q75 = {q75:.4f}")

    # ── 2. Load both test sets ─────────────────────────────────────────────────
    def load_test(path, source_tag):
        df = pd.read_csv(path).dropna(subset=['Feature', 'Label'])
        df['Label']  = df['Label'].astype(float)
        df['Source'] = source_tag
        return df

    iter1_df = load_test(args.iter1_test, 'iter1')
    iter2_df = load_test(args.iter2_test, 'iter2')
    test_df  = pd.concat([iter1_df, iter2_df], ignore_index=True)

    features = test_df['Feature'].tolist()
    labels   = test_df['Label'].values
    sources  = test_df['Source'].tolist()
    print(f"\nTest sequences: iter1={len(iter1_df)}, iter2={len(iter2_df)}, total={len(test_df)}")

    # ── 3. Assign groups ───────────────────────────────────────────────────────
    groups = [assign_group(d, q25, q75) for d in labels]
    group_counts = {g: sum(1 for x in groups if x == g)
                    for g in ['Q1', 'Q4+', 'Q4-', 'middle']}
    print(f"\nGroup assignments: {group_counts}")

    # ── 4. Load model ──────────────────────────────────────────────────────────
    # The model maps sigmoid output onto the label range of the data it was last trained on (main_seq_curriculum.py sets
    # args.min/max from the Iteration-2 training labels), so use that range; the pooled range mis-scales predictions and IG.
    _tr = pd.read_csv(args.iter2_train)['Label'].values
    label_min = float(np.min(_tr))
    label_max = float(np.max(_tr))
    print(f"\nLabel range for model scaling: [{label_min:.3f}, {label_max:.3f}]")

    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"Device: {device}")

    model_args = build_args(label_min, label_max)
    model = Transformer(model_args).to(device)
    state = torch.load(args.ckpt, map_location=device)
    model.load_state_dict(state)
    model.eval()

    enc_inputs = make_data(features, model_args.src_len)   # [N, src_len]

    # ── 5. Run IG + rollout across all test sequences ─────────────────────────
    all_ig_signed = []
    all_ig_mag    = []
    all_rollout   = []
    all_preds     = []

    batch_size = args.batch_size
    n_batches  = (len(features) + batch_size - 1) // batch_size

    for b_idx, start in enumerate(range(0, len(features), batch_size)):
        end       = min(start + batch_size, len(features))
        batch_ids = enc_inputs[start:end].to(device)
        batch_seqs = features[start:end]

        # Forward pass — predictions + raw attention maps
        with torch.no_grad():
            _, attns = model.encoder(batch_ids)
            preds    = model(batch_ids).cpu().numpy().flatten()
        all_preds.extend(preds.tolist())

        # Attention rollout — per-input-position importance
        rollout = compute_rollout(attns)   # [B, src_len, src_len]
        for i, seq in enumerate(batch_seqs):
            L   = len(seq)
            imp = rollout[i, :L, :L].mean(dim=0).cpu().numpy()   # mean over output positions
            buf = np.full(model_args.src_len, np.nan)
            buf[:L] = imp
            all_rollout.append(buf)

        # Integrated Gradients
        ig_signed, ig_mag = compute_ig(model, batch_ids, n_steps=args.ig_steps)
        all_ig_signed.append(ig_signed)
        all_ig_mag.append(ig_mag)

        print(f"  Batch {b_idx+1}/{n_batches}  ({end}/{len(features)} seqs)", flush=True)

    all_ig_signed = np.vstack(all_ig_signed)   # [N, src_len]
    all_ig_mag    = np.vstack(all_ig_mag)       # [N, src_len]
    all_rollout   = np.array(all_rollout)       # [N, src_len]
    all_preds     = np.array(all_preds)

    # ── 6. Build per-sequence table with terminus-anchored position columns ────
    seq_rows = []
    for i, (seq, lbl, pred, group, src) in enumerate(
            zip(features, labels, all_preds, groups, sources)):
        L = len(seq)
        row = {
            'Sequence':   seq,
            'TrueDEdge':  float(lbl),
            'Prediction': float(pred),
            'Group':      group,
            'Source':     src,
        }
        for pos_idx in range(L):
            tl = terminus_label(pos_idx, L)
            row[f'IG_{tl}']      = float(all_ig_signed[i, pos_idx])
            row[f'IGmag_{tl}']   = float(all_ig_mag[i, pos_idx])
            row[f'Rollout_{tl}'] = float(all_rollout[i, pos_idx])
        seq_rows.append(row)

    seq_df = pd.DataFrame(seq_rows)
    seq_df.to_csv(out_dir / 'per_sequence_ig.csv', index=False)
    print(f"\nPer-sequence table saved  ({len(seq_df)} rows)")

    # ── 7. Aggregate by group × terminus_position ──────────────────────────────
    group_rows = []
    for group in ['Q1', 'Q4+', 'Q4-']:
        sub = seq_df[seq_df['Group'] == group]
        row = {
            'Group':        group,
            'N_sequences':  len(sub),
            'MeanTrueDEdge': float(sub['TrueDEdge'].mean()),
        }
        for tl in TERM_POSITIONS:
            ig_col  = f'IG_{tl}'
            ro_col  = f'Rollout_{tl}'
            if ig_col in sub.columns:
                ig_vals = sub[ig_col].dropna()
                ro_vals = sub[ro_col].dropna() if ro_col in sub.columns else pd.Series(dtype=float)
                row[f'MeanIG_{tl}']      = float(ig_vals.mean()) if len(ig_vals) > 0 else float('nan')
                row[f'MeanRollout_{tl}'] = float(ro_vals.mean()) if len(ro_vals) > 0 else float('nan')
        group_rows.append(row)

    group_df = pd.DataFrame(group_rows)
    group_df.to_csv(out_dir / 'ig_by_group_termpos.csv', index=False)

    # ── 8. Cross-tab: (group, residue, terminus_position) ─────────────────────
    crosstab_rows = []
    for group in ['Q1', 'Q4+', 'Q4-']:
        sub = seq_df[seq_df['Group'] == group].reset_index(drop=True)
        for tl in TERM_POSITIONS:
            ig_col  = f'IG_{tl}'
            if ig_col not in sub.columns:
                continue
            for aa in AA_LIST:
                mask = sub['Sequence'].apply(lambda s, t=tl, a=aa: residue_at_termpos(s, t, a))
                sub2 = sub[mask]
                if len(sub2) == 0:
                    continue
                ig_vals  = sub2[ig_col].dropna()
                mag_col  = f'IGmag_{tl}'
                ro_col   = f'Rollout_{tl}'
                crosstab_rows.append({
                    'Group':         group,
                    'Residue':       aa,
                    'TermPos':       tl,
                    'Count':         len(sub2),
                    'MeanIG':        float(ig_vals.mean()),
                    'MeanIGmag':     float(sub2[mag_col].dropna().mean()) if mag_col in sub2.columns else float('nan'),
                    'MeanRollout':   float(sub2[ro_col].dropna().mean())  if ro_col  in sub2.columns else float('nan'),
                    'MeanTrueDEdge': float(sub2['TrueDEdge'].mean()),
                })

    pd.DataFrame(crosstab_rows).to_csv(out_dir / 'ig_res_termpos_by_group.csv', index=False)

    # ── 9. Summary JSON ────────────────────────────────────────────────────────
    summary = {
        'global_quantile_thresholds': {
            'q25_abs_dedge': q25,
            'q75_abs_dedge': q75,
            'n_sequences_pooled': int(len(all_labels)),
        },
        'test_sequences': {
            'iter1': int(len(iter1_df)),
            'iter2': int(len(iter2_df)),
            'total': int(len(test_df)),
        },
        'group_counts': {k: int(v) for k, v in group_counts.items()},
        'ig_steps': args.ig_steps,
        'label_range_for_scaling': [label_min, label_max],
    }
    (out_dir / 'ig_summary.json').write_text(json.dumps(summary, indent=2))

    # ── 10. Print summary ──────────────────────────────────────────────────────
    print("\n=== Global thresholds ===")
    print(f"  |dEdge| Q25 = {q25:.4f}  (below this → Q1)")
    print(f"  |dEdge| Q75 = {q75:.4f}  (above this → Q4± depending on sign)")
    print(f"\n=== Group sizes ===")
    for g, n in group_counts.items():
        print(f"  {g:8s}: {n}")
    print("\n=== Mean IG by group × terminus-position ===")
    ig_cols = [f'MeanIG_{tl}' for tl in TERM_POSITIONS if f'MeanIG_{tl}' in group_df.columns]
    print(group_df[['Group', 'N_sequences', 'MeanTrueDEdge'] + ig_cols].to_string(index=False))
    print(f"\nAll outputs written to {out_dir}")


if __name__ == '__main__':
    main()
