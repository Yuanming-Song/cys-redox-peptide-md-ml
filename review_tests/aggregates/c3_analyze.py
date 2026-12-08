"""c3: merge cluster statistics, recruitment/densification decomposition along the master curve, cluster shape (c1 set)."""
import sys, glob; sys.path.insert(0, 'review_tests/aggregates')
from chemlib import *
plt = mpl_setup()
OUT = CHEM + 'c3/'
X = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(OUT + 'parts/c3_part_*.csv'))])
src = load_all()[['seqname', 'monomer_edges', 'dimer_edges', 'dEdge', 'mon', 'dim', 'dE_res']]
X = X.merge(src, on='seqname', how='left')
print('n', len(X), X.L.value_counts().to_dict())
print('final-frame edge check: |mon diff| max', (X.last_mon_edges - X.monomer_edges).abs().max(), ' |dim diff| max', (X.last_dim_edges - X.dimer_edges).abs().max(),
      ' n mismatched(>1):', int(((X.last_mon_edges - X.monomer_edges).abs() > 1).sum()), int(((X.last_dim_edges - X.dimer_edges).abs() > 1).sum()))
print('n_pair per frame (should be 150): min', X.dim_n_pair.min(), 'max', X.dim_n_pair.max())
# decomposition of the non-covalent change (last 50%): E = f * e
X['dE50'] = X.dim_E - X.mon_E; X['dNC50'] = X.dim_E_inter - X.mon_E
em = np.where(X.mon_fc > 0, X.mon_E / X.mon_fc.where(X.mon_fc > 0), np.nan); ed = X.dim_E_inter / X.dim_fc
em = np.where(np.isnan(em), ed, em)
X['e_mon'] = em; X['e_dim'] = ed
X['recruit'] = (X.dim_fc - X.mon_fc) * (X.e_mon + X.e_dim) / 2
X['densify'] = (X.e_dim - X.e_mon) * (X.mon_fc + X.dim_fc) / 2
print('decomposition closure max err', np.nanmax(np.abs(X.recruit + X.densify - X.dNC50)))
print('Spearman(dEdge_final, dEdge_last50) by L:', {L: round(stats.spearmanr(g.dEdge, g.dE50)[0], 3) for L, g in X.groupby('L')})
X.to_csv(OUT + 'c3_cluster_stats_per_sequence.csv', index=False)

# along master curve: bins of Edge_mon (last 50%)
rows = []
for L, g in X.groupby('L'):
    g = g.copy(); g['bin'] = pd.qcut(g.mon_E, 10, labels=False, duplicates='drop')
    for b, gb in g.groupby('bin'):
        rows.append(dict(L=L, bin=b, n=len(gb), Edge_mon_mean=gb.mon_E.mean(), dEdge50=gb.dE50.mean(), dNC50=gb.dNC50.mean(),
                         recruit=gb.recruit.mean(), densify=gb.densify.mean(), mon_free=gb.mon_free.mean(), dim_free=gb.dim_free.mean(),
                         dim_unit_free=gb.dim_unit_free.mean(), mon_fc=gb.mon_fc.mean(), dim_fc=gb.dim_fc.mean(), e_mon=gb.e_mon.mean(), e_dim=gb.e_dim.mean(),
                         mon_Nw=gb.mon_Nw.mean(), dim_Nw=gb.dim_Nw.mean(), dim_unit_Nw=gb.dim_unit_Nw.mean(), mon_LCF=gb.mon_LCF.mean(), dim_LCF=gb.dim_LCF.mean()))
B = pd.DataFrame(rows); B.to_csv(OUT + 'c3_decomposition_by_Edge_mon_decile.csv', index=False)
pd.set_option('display.width', 250); print(B.round(3).to_string(index=False))
# tiers by dEdge (final frame, as published)
tr = []
for L, g in X.groupby('L'):
    q = g.dEdge.rank(pct=True)
    for lab, m in [('top1%', q > 0.99), ('top5%', q > 0.95), ('middle 45-55%', (q > 0.45) & (q < 0.55)), ('bottom5%', q < 0.05), ('all', q >= 0)]:
        gb = g[m]
        tr.append(dict(L=L, tier=lab, n=len(gb), dEdge=gb.dEdge.mean(), dNC50=gb.dNC50.mean(), recruit=gb.recruit.mean(), densify=gb.densify.mean(),
                       share_recruit=(gb.recruit.mean() / (gb.recruit.abs().mean() + gb.densify.abs().mean())),
                       mon_free=gb.mon_free.mean(), dim_free=gb.dim_free.mean(), dim_unit_free=gb.dim_unit_free.mean(),
                       e_mon=gb.e_mon.mean(), e_dim=gb.e_dim.mean(), mon_Nw=gb.mon_Nw.mean(), dim_Nw=gb.dim_Nw.mean(), dim_unit_Nw=gb.dim_unit_Nw.mean(),
                       mon_LCF=gb.mon_LCF.mean(), dim_LCF=gb.dim_LCF.mean(), inter_per_unit_contact=gb.dim_inter_per_unit_contact.mean()))
T = pd.DataFrame(tr); T.to_csv(OUT + 'c3_tiers.csv', index=False); print(T.round(3).to_string(index=False))
cr = []
for L, g in X.groupby('L'):
    for k in ['recruit', 'densify', 'dim_fc', 'e_dim']:
        cr.append(dict(L=L, var=k, rho_dEdge=stats.spearmanr(g[k], g.dEdge, nan_policy='omit')[0], rho_residual=stats.spearmanr(g[k], g.dE_res, nan_policy='omit')[0],
                       pr_residual_ctrl_mon=partial_spearman(g[k].values, g.dE_res.values, g.mon.values)[0]))
C = pd.DataFrame(cr); C.to_csv(OUT + 'c3_correlations.csv', index=False); print(C.round(3).to_string(index=False))
# variance decomposition across sequences: share of var(dNC50) from recruit vs densify
for L, g in X.groupby('L'):
    v = g.dNC50.var(); print(f'L{L}: cov(recruit,dNC)/var = {np.cov(g.recruit, g.dNC50)[0, 1] / v:.3f}; cov(densify,dNC)/var = {np.cov(g.densify, g.dNC50)[0, 1] / v:.3f}')

# figure: decomposition along master curve + cluster size metrics
fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.2))
for r, L in enumerate([3, 4]):
    b = B[B.L == L]; ax = axs[r, 0]
    ax.plot(b.Edge_mon_mean, b.dNC50, 'k-o', ms=2.5, lw=0.9, label='ΔEdge − 0.5 (non-cov.)')
    ax.plot(b.Edge_mon_mean, b.recruit, '-s', color='#e6550d', ms=2.5, lw=0.9, label='recruitment')
    ax.plot(b.Edge_mon_mean, b.densify, '-^', color='#3182bd', ms=2.5, lw=0.9, label='densification')
    ax.axhline(0, color='grey', lw=0.5, ls='--'); ax.set_ylabel(f'{"Tri" if L == 3 else "Tetra"}: edges / peptide')
    if r == 0: ax.legend(frameon=False, fontsize=5.5)
    ax = axs[r, 1]
    ax.plot(b.Edge_mon_mean, b.mon_free, '-o', color='#756bb1', ms=2.5, lw=0.9, label='free, monomer')
    ax.plot(b.Edge_mon_mean, b.dim_free, '--o', color='#756bb1', ms=2.5, lw=0.9, mfc='none', label='free, dimer (chain)')
    ax.plot(b.Edge_mon_mean, b.mon_LCF, '-s', color='#31a354', ms=2.5, lw=0.9, label='largest cluster, mon.')
    ax.plot(b.Edge_mon_mean, b.dim_LCF, '--s', color='#31a354', ms=2.5, lw=0.9, mfc='none', label='largest cluster, dim.')
    ax.set_ylabel('fraction of peptides'); ax.set_ylim(0, 1)
    if r == 0: ax.legend(frameon=False, fontsize=5.5)
    ax = axs[r, 2]
    ax.plot(b.Edge_mon_mean, b.e_mon, '-o', color='#636363', ms=2.5, lw=0.9, label='edges / clustered pep., mon.')
    ax.plot(b.Edge_mon_mean, b.e_dim, '--o', color='#636363', ms=2.5, lw=0.9, mfc='none', label='inter-dimer edges / clustered pep.')
    ax2 = ax.twinx(); ax2.plot(b.Edge_mon_mean, b.mon_Nw, '-', color='#d95f02', lw=0.8); ax2.plot(b.Edge_mon_mean, b.dim_Nw, '--', color='#d95f02', lw=0.8)
    ax2.set_ylabel('N$_w$ (peptides)', color='#d95f02'); ax2.tick_params(labelsize=6, colors='#d95f02')
    ax.set_ylabel('edges / clustered peptide')
    if r == 0: ax.legend(frameon=False, fontsize=5.5, loc='lower right')
    for a in axs[r]: a.set_xlabel('Edge$_{mon}$ (last 50%, edges/peptide)' if r == 1 else '')
fig.tight_layout(); fig.savefig(OUT + 'c3_recruitment_densification.png'); plt.close(fig)

# shape (from c1 trajectories)
sf = sorted(glob.glob(CHEM + 'c1/parts/summary_*.csv'))
if sf:
    Sh = pd.concat([pd.read_csv(f) for f in sf]); Sh.to_csv(OUT + 'c3_cluster_shape_c1set.csv', index=False)
    agg = Sh.groupby(['tier', 'state'])[['LCF_shape_frames', 'Rg_largest', 'kappa2_largest', 'frac_frames_percolating', 'Edge_bead_recomputed']].agg(['mean', 'median'])
    print(agg.round(3).to_string()); agg.to_csv(OUT + 'c3_cluster_shape_by_tier.csv')
    order = ['tri_top', 'tetra_top', 'tetra_median', 'tetra_bottom', 'tetra_arom_ctrl']
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.2))
    for ax, k, yl in zip(axs, ['LCF_shape_frames', 'Rg_largest', 'kappa2_largest'], ['largest-cluster fraction', 'R$_g$ largest cluster (nm)', 'κ$^2$ largest cluster']):
        for j, tname in enumerate(order):
            for s, off, col in (('mon', -0.17, '#3182bd'), ('dim', 0.17, '#e6550d')):
                v = Sh[(Sh.tier == tname) & (Sh.state == s)][k].values
                ax.scatter(j + off + np.random.default_rng(j).uniform(-0.06, 0.06, len(v)), v, s=3, color=col, lw=0, alpha=0.7)
                ax.plot([j + off - 0.12, j + off + 0.12], [np.median(v)] * 2, color='k', lw=0.8)
        ax.set_xticks(range(len(order))); ax.set_xticklabels([o.replace('tetra_', 'T-').replace('tri_', 'Tri-') for o in order], rotation=35, ha='right'); ax.set_ylabel(yl)
    axs[0].scatter([], [], color='#3182bd', s=6, label='monomer'); axs[0].scatter([], [], color='#e6550d', s=6, label='dimer'); axs[0].legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUT + 'c3_cluster_shape.png'); plt.close(fig)
print('done')
