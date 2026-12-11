#!/usr/bin/env python3
"""Train the Delta Edge transformer on your own labels with the paper's settings.

Run from the repository root (a GPU node is recommended; see ml/README.md for a Slurm example):

    python ml/retrain.py --labels my_labels.csv --out my_model                 # from scratch (Iteration 1 settings)
    python ml/retrain.py --labels my_labels.csv --out my_model --mode curriculum   # continue from the released
                                                                                   # Iteration 1 model (Iteration 2 settings)

--labels CSV   columns "seq" (one-letter sequence, 2-10 residues) and "dEdge" (Delta Edge from network/run_sequence.sh)
--mode         scratch: transformer (6 layers, 8 heads, d_model 512), SGD lr 0.2, batch 1024, 100 epochs, seed 5;
               the weights with the lowest validation MSE are kept
               curriculum: start from --prev-model, warm-up 10 epochs on --old-data, then 3 curriculum stages mixing
               --old-data with your data; seed 42, lr 0.2, batch 1024, 100 epochs
--split        70/15/15 train/validation/test split, stratified by length and Cys position, seed 42
Outputs in --out: splits (Sequential_Peptides_edges/), weights (*.pt), test predictions, label_range.json
(pass it to ml/predict.py --label-range-json).
"""
import argparse
import collections
import csv
import json
import os
import random
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def split(rows, d, prefix, seed=42):
    rng = random.Random(seed); out = {"train": [], "valid": [], "test": []}
    strata = collections.defaultdict(list)
    for s in sorted(rows): strata[(len(s), s.find("C") + 1)].append(s)
    for key in sorted(strata):
        v = strata[key]; rng.shuffle(v); n = len(v); nv = round(0.15 * n); nt = round(0.15 * n)
        out["test"] += v[:nt]; out["valid"] += v[nt:nt + nv]; out["train"] += v[nt + nv:]
    d.mkdir(parents=True, exist_ok=True)
    for k, v in out.items():
        rng.shuffle(v)
        with open(d / f"{prefix}{k}_seqs.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(["Index", "Feature", "Label"])
            for i, s in enumerate(v): w.writerow([i, s, rows[s]])
    return {k: len(v) for k, v in out.items()}, [rows[s] for s in out["train"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labels", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=["scratch", "curriculum"], default="scratch")
    ap.add_argument("--epochs", type=int, default=100)
    ap.add_argument("--prev-model", default=str(ROOT / "external/transformer/iteration1/Transformer_lr_0.2_bs_1024.pt"))
    ap.add_argument("--old-data", default=str(ROOT / "data/ml/iteration1/training/Sequential_Peptides_edges"))
    a = ap.parse_args()
    out = Path(a.out).resolve(); out.mkdir(parents=True, exist_ok=True)
    rows = {}
    for r in csv.DictReader(open(a.labels)):
        s = (r.get("seq") or r.get("Sequence") or r.get("Feature") or r.get("seqname")).upper().replace("_", "")
        rows[s] = float(r.get("dEdge") or r.get("Label"))
    data = out / "Sequential_Peptides_edges"
    prefix = "ddedge_" if a.mode == "scratch" else "dedge_"
    counts, train_labels = split(rows, data, prefix)
    rng = {"min": min(train_labels), "max": max(train_labels)}
    (out / "label_range.json").write_text(json.dumps(rng))
    print(f"splits {counts}; label range {rng}")
    env = dict(os.environ, CYS_REPO=str(ROOT), PYTHONPATH=str(ROOT / "ml" / "lib"))
    if a.mode == "scratch":
        cmd = [sys.executable, str(ROOT / "ml/scripts/main_seq_OG.py"), "--epochs", str(a.epochs)]
        subprocess.run(cmd, cwd=out, env=env, check=True)
    else:
        env.update(CYS_ML_MODEL_DIR=str(out), CYS_ML_RESULTS_DIR=str(out))
        cmd = [sys.executable, str(ROOT / "ml/scripts/main_seq_curriculum.py"), "--task_type", "Regression", "--seed", "42",
               "--epochs", str(a.epochs), "--lr", "0.2", "--src_vocab_size", "21", "--src_len", "10", "--batch_size", "1024",
               "--model", "Transformer", "--prev_model", a.prev_model, "--old_data_dir", a.old_data,
               "--new_data_dir", str(data), "--curriculum_steps", "3", "--warmup_epochs", "10"]
        subprocess.run(cmd, cwd=out, env=env, check=True)
    print("weights and test predictions in", out)


if __name__ == "__main__":
    main()
