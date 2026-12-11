#!/usr/bin/env python3
"""Predict Delta Edge for any peptide sequences with the trained transformer, with optional per-residue attribution.

Run from the repository root:

    python ml/predict.py --seqs CAS DCMF KLVCF --out predictions.csv
    python ml/predict.py --input my_sequences.txt --attribution --out predictions.csv
    python ml/predict.py --seqs CAS --weights my_model/Transformer_lr_0.2_bs_1024.pt --label-range-json my_model/label_range.json

Inputs
  --seqs / --input    sequences of 2-10 standard residues (one-letter codes); --input is a text file with one
                      sequence per line or a CSV with a column "seq", "Sequence" or "Feature"
  --weights           model weights                       [external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt]
  --label-range-csv   training labels that set the output range of the model (the model maps its sigmoid output
                      onto [min, max] of its training labels)  [data/ml/iteration2/training/Sequential_Peptides_edges/dedge_train_seqs.csv]
  --label-range-json  {"min": ..., "max": ...} written by ml/retrain.py (overrides --label-range-csv)
  --attribution       add integrated gradients (zero-embedding baseline, 50 steps) and attention rollout per position
Output: one row per sequence with the predicted Delta Edge; with --attribution, IG_<pos>, IGmag_<pos>, Rollout_<pos>
columns, where positions are labelled from the termini (N, N+1, ..., C).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ml" / "lib"))
sys.path.insert(0, str(ROOT / "ml" / "analysis"))
from models_seq_OG import Transformer          # noqa: E402
from utils_seq import make_data, src_vocab     # noqa: E402
from ig_and_rollout import build_args, compute_ig, compute_rollout, terminus_label  # noqa: E402

DEFAULT_WEIGHTS = ROOT / "external/transformer/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt"
DEFAULT_RANGE = ROOT / "data/ml/iteration2/training/Sequential_Peptides_edges/dedge_train_seqs.csv"


def read_sequences(a):
    seqs = list(a.seqs or [])
    if a.input:
        p = Path(a.input)
        if p.suffix == ".csv":
            df = pd.read_csv(p); col = next(c for c in ("seq", "Sequence", "Feature", "seqname") if c in df.columns)
            seqs += df[col].astype(str).tolist()
        else:
            seqs += [l.strip() for l in p.read_text().splitlines() if l.strip() and not l.startswith("#")]
    seqs = [s.upper().replace("_", "").replace(" ", "") for s in seqs]
    bad = [s for s in seqs if not (2 <= len(s) <= 10 and all(c in src_vocab and c != "Empty" for c in s))]
    if bad: raise SystemExit(f"sequences must be 2-10 standard residues: {bad}")
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seqs", nargs="*"); ap.add_argument("--input")
    ap.add_argument("--weights", default=str(DEFAULT_WEIGHTS))
    ap.add_argument("--label-range-csv", default=str(DEFAULT_RANGE)); ap.add_argument("--label-range-json")
    ap.add_argument("--attribution", action="store_true"); ap.add_argument("--ig-steps", type=int, default=50)
    ap.add_argument("--batch-size", type=int, default=64); ap.add_argument("--out", default="predictions.csv")
    a = ap.parse_args()
    seqs = read_sequences(a)
    if a.label_range_json:
        r = json.loads(Path(a.label_range_json).read_text()); lo, hi = float(r["min"]), float(r["max"])
    else:
        lab = pd.read_csv(a.label_range_csv)["Label"].values; lo, hi = float(lab.min()), float(lab.max())
    device = "cuda" if torch.cuda.is_available() else "cpu"
    margs = build_args(lo, hi)
    model = Transformer(margs).to(device)
    model.load_state_dict(torch.load(a.weights, map_location=device)); model.eval()
    ids = make_data(np.array(seqs), margs.src_len)
    rows = []
    for start in range(0, len(seqs), a.batch_size):
        b = ids[start:start + a.batch_size].to(device); bs = seqs[start:start + a.batch_size]
        with torch.no_grad():
            pred = model(b).cpu().numpy().flatten()
            if a.attribution:
                _, attns = model.encoder(b); roll = compute_rollout(attns)
        if a.attribution:
            ig_s, ig_m = compute_ig(model, b, n_steps=a.ig_steps)
        for i, s in enumerate(bs):
            row = {"seq": s, "length": len(s), "C_position": s.find("C") + 1 if "C" in s else 0, "predicted_dEdge": float(pred[i])}
            if a.attribution:
                imp = roll[i, :len(s), :len(s)].mean(dim=0).cpu().numpy()
                for p in range(len(s)):
                    t = terminus_label(p, len(s))
                    row[f"IG_{t}"] = float(ig_s[i, p]); row[f"IGmag_{t}"] = float(ig_m[i, p]); row[f"Rollout_{t}"] = float(imp[p])
            rows.append(row)
    out = pd.DataFrame(rows); out.to_csv(a.out, index=False)
    print(f"label range for output scaling: [{lo:.4f}, {hi:.4f}]; wrote {len(out)} rows to {a.out}")
    print(out[["seq", "predicted_dEdge"]].to_string(index=False))


if __name__ == "__main__":
    main()
