#!/usr/bin/env python3
"""SI interpretability figures (effective dimensionality of the embedding; PC1 residue chemistry).

Inputs (pre-computed CSVs, no model forward pass):
  data/ml/results/effective_dimensionality/effective_dim_curves.csv
  data/ml/results/pc1_chemistry/per_residue_pc.csv
Outputs: figures/out/ml/effective_dim_overlay_logx.{png,pdf}, pc1_residue_chemistry.{png,pdf}
Run from the repository root: python figures/figS_effective_dim.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression


HERE       = Path('figures/out/ml'); HERE.mkdir(parents=True, exist_ok=True)
RESULTS    = Path('data/ml/results')
CURVES_CSV = RESULTS / 'effective_dimensionality' / 'effective_dim_curves.csv'
RESIDUE_CSV = RESULTS / 'pc1_chemistry' / 'per_residue_pc.csv'


# ── Global publication style ───────────────────────────────────────────────
plt.rcParams.update({
    'font.family':       'serif',
    'font.size':         9,
    'axes.titlesize':    10,
    'axes.labelsize':    10,
    'xtick.labelsize':   8.5,
    'ytick.labelsize':   8.5,
    'legend.fontsize':   8.5,
    'axes.linewidth':    0.8,
    'xtick.major.width': 0.7,
    'ytick.major.width': 0.7,
    'xtick.minor.width': 0.5,
    'ytick.minor.width': 0.5,
    'lines.linewidth':   1.6,
    'pdf.fonttype':      42,
    'ps.fonttype':       42,
    'savefig.dpi':       400,
    'savefig.bbox':      'tight',
})

WIDTH_15COL = 4.65   # 1.5-column JACS
HEIGHT_RECT = 3.30


# ── 1. Effective dimensionality overlay (log-x) ────────────────────────────
def make_effective_dim():
    df  = pd.read_csv(CURVES_CSV)
    ks  = df['k'].values
    cv  = df['cumulative_var'].values
    cr2 = df['cumulative_r2'].values

    fig, ax = plt.subplots(figsize=(WIDTH_15COL, HEIGHT_RECT))
    ax.plot(ks, cv,  color='#1f77b4', lw=1.8,
            label='Cumulative explained variance')
    ax.plot(ks, cr2, color='#d62728', lw=1.8,
            label=r'Cumulative $R^{2}_{\mathrm{seq}}$ for '
                  r'$\Delta$Edge $\sim$ PC$_{1..k}$')
    ax.set_xscale('log')
    ax.set_xlabel(r'Number of principal components, $k$')
    ax.set_ylabel('Cumulative fraction')
    ax.set_xlim(1, ks.max())
    ax.set_ylim(0, 1.04)
    ax.legend(loc='lower right', frameon=False, handlelength=1.6)
    ax.grid(which='major', alpha=0.25, lw=0.4)
    ax.grid(which='minor', alpha=0.15, lw=0.3)
    ax.tick_params(direction='in', which='both', top=True, right=True)
    fig.tight_layout()
    fig.savefig(HERE / 'effective_dim_overlay_logx.pdf')
    fig.savefig(HERE / 'effective_dim_overlay_logx.png')
    plt.close(fig)
    print(f'effective_dim_overlay_logx written  '
          f'(k range 1..{ks.max()}, PC1 R^2={cr2[0]:.3f}, '
          f'cum_var endpoint={cv[-1]:.4f}, cum_R2 endpoint={cr2[-1]:.4f})')


# ── 2. PC1 chemistry per-residue scatter ───────────────────────────────────
# Classes match the manuscript SI ("Amino Acid Classification") with one
# explicit override: H is kept with the aromatic class because it
# behaves as a suppressor on this plot and shares the imidazole ring
# with the other aromatics, even though the SI lists it under basic.
# C is dropped from the plot: every test sequence in the single-cysteine
# library contains exactly one C, so its per-residue mean is by
# construction the global test-set mean and carries no chemistry signal.
RECLASSIFY = {
    'F': 'aromatic',  'W': 'aromatic',  'Y': 'aromatic',  'H': 'aromatic',
    'D': 'acidic',    'E': 'acidic',
    'S': 'polar',     'T': 'polar',
    'N': 'polar',     'Q': 'polar',     'G': 'polar',
    'K': 'basic',     'R': 'basic',
    'A': 'hydrophobic', 'V': 'hydrophobic', 'L': 'hydrophobic',
    'I': 'hydrophobic', 'M': 'hydrophobic', 'P': 'hydrophobic',
}

CLASS_COLOR = {
    'aromatic':    '#d62728',
    'acidic':      '#1f77b4',
    'polar':       '#2ca02c',
    'basic':       '#ff7f0e',
    'hydrophobic': '#7f7f7f',
}
CLASS_ORDER = ['aromatic', 'acidic', 'polar', 'basic', 'hydrophobic']
CLASS_LABEL = {
    'aromatic':    'Aromatic',
    'acidic':      'Acidic',
    'polar':       'Polar uncharged',
    'basic':       'Basic',
    'hydrophobic': 'Hydrophobic',
}

# Hand-tuned label offsets (in points) for the 20 residues; entries
# flagged with leader=True draw a faint line from the marker to the
# label, which keeps crowded clusters legible without resorting to a
# repulsion library.  Marker coordinates were inspected directly from
# per_residue_pc.csv.
# (dx, dy in points, leader)
# Label placement strategy: 'inside' draws the residue letter centered on
# the marker in white (used when the marker is well-separated or only
# barely touches a neighbour); 'outside' draws the letter offset from
# the marker in the marker's class color, with a faint leader line where
# the offset would be ambiguous otherwise.
LABEL_LAYOUT = {
    # well-separated → letter inside marker (white)
    'Y': ('inside',),
    'W': ('inside',),
    'F': ('inside',),
    'H': ('inside',),
    'M': ('inside',),
    'V': ('inside',),
    'R': ('inside',),
    'K': ('inside',),
    'P': ('inside',),
    'A': ('inside',),
    'N': ('inside',),
    'Q': ('inside',),
    'D': ('inside',),
    'E': ('inside',),
    # crowded clusters → letter outside in class color, with leader line
    'L': ('outside', -15,  -1),
    'I': ('outside', -15,   9),
    'T': ('outside',  -3,  14),
    'S': ('outside',  16,  -8),
    'G': ('outside', -15,  -1),
}

MARKER_SIZE = 190   # consistent across all points


def make_pc1_chemistry():
    df = pd.read_csv(RESIDUE_CSV)
    df = df[df['Residue'] != 'C'].copy()
    df['ChemClass'] = df['Residue'].map(RECLASSIFY)

    reg = LinearRegression().fit(df[['MeanPC1']], df['MeanTrueDEdge'])
    xs = np.linspace(df['MeanPC1'].min() - 1.5,
                     df['MeanPC1'].max() + 1.5, 100)
    ys = reg.predict(xs.reshape(-1, 1))
    r  = float(np.corrcoef(df['MeanPC1'], df['MeanTrueDEdge'])[0, 1])

    fig, ax = plt.subplots(figsize=(WIDTH_15COL, HEIGHT_RECT))
    ax.plot(xs, ys, color='black', lw=1.0, alpha=0.6, zorder=2)

    # First pass: draw all markers at uniform size.
    for _, row in df.iterrows():
        ax.scatter(row['MeanPC1'], row['MeanTrueDEdge'],
                   s=MARKER_SIZE,
                   color=CLASS_COLOR[row['ChemClass']],
                   edgecolor='black', linewidth=0.6, zorder=3)

    # Second pass: place each label either inside the marker (white text)
    # or outside it (black text, optionally with a leader line).
    for _, row in df.iterrows():
        layout = LABEL_LAYOUT[row['Residue']]
        if layout[0] == 'inside':
            ax.annotate(
                row['Residue'],
                (row['MeanPC1'], row['MeanTrueDEdge']),
                ha='center', va='center',
                fontsize=8.5, fontweight='bold',
                color='white', zorder=4,
            )
        else:
            _, dx, dy = layout
            class_color = CLASS_COLOR[row['ChemClass']]
            ax.annotate(
                row['Residue'],
                (row['MeanPC1'], row['MeanTrueDEdge']),
                textcoords='offset points', xytext=(dx, dy),
                ha='center', va='center',
                fontsize=9, fontweight='bold',
                color=class_color, zorder=5,
                arrowprops=dict(arrowstyle='-', color=class_color,
                                lw=0.5, alpha=0.75,
                                shrinkA=6, shrinkB=4),
            )

    ax.axhline(0, color='gray', lw=0.5, alpha=0.6, zorder=1)
    ax.set_xlabel(r'$\overline{\mathrm{PC}_{1}}$')
    ax.set_ylabel(r'$\overline{\Delta\mathrm{Edge}}$')
    ax.tick_params(direction='in', which='both', top=True, right=True)
    ax.grid(alpha=0.20, lw=0.4)

    handles = [plt.Line2D([0], [0], marker='o', linestyle='',
                          markerfacecolor=CLASS_COLOR[c],
                          markeredgecolor='black', markeredgewidth=0.6,
                          markersize=7, label=CLASS_LABEL[c])
               for c in CLASS_ORDER]
    ax.legend(handles=handles, loc='lower right', bbox_to_anchor=(1.0, 0.1), frameon=False,
              handlelength=1.0, borderpad=0.3, labelspacing=0.3)

    txt = (rf'$r = {r:.2f}$,  '
           rf'$R^{{2}}_{{\mathrm{{aa}}}} = {r**2:.2f}$')
    ax.text(0.97, 0.05, txt, transform=ax.transAxes, ha='right', va='bottom',
            fontsize=8.5)

    fig.tight_layout()
    fig.savefig(HERE / 'pc1_residue_chemistry.pdf')
    fig.savefig(HERE / 'pc1_residue_chemistry.png')
    plt.close(fig)
    print(f'pc1_residue_chemistry written  (r={r:.3f}, R^2={r**2:.3f})')


if __name__ == '__main__':
    make_effective_dim()
    make_pc1_chemistry()
