import sys; sys.path.insert(0,'review_tests/noise_floor')
from common import *
import glob
from scipy.stats import spearmanr, pearsonr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'axes.titlesize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6})
rng=np.random.default_rng(1)
s=pd.read_csv('sample.csv').set_index('seqname'); src=load_src().set_index('seqname')
F=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('parts/part_*.csv'))])
print('rows',len(F),'seqs',F.seqname.nunique(),'NA frames',F.n_edges.isna().sum(), 'frames per seq/state', F.groupby(['seqname','state']).size().value_counts().to_dict())
F['e']=F.n_edges/300
W=F.pivot_table(index=['seqname','frame'],columns='state',values='e').reset_index()
# check final frame vs dedge_source
f202=W[W.frame==202].set_index('seqname'); chk=(f202.dimer-f202.monomer)-src.loc[f202.index].dEdge
print('final-frame dEdge from per-frame lists vs dedge_source: max|diff| = %.2e'%chk.abs().max())
win=W[(W.frame>=102)&(W.frame<=202)]
rows=[]; boot={}
top=set(s.index[s.table1])
for q,g in win.groupby('seqname'):
    g=g.sort_values('frame'); m=g.monomer.values; d=g.dimer.values
    bm=m[:100].reshape(10,10).mean(1); bd=d[:100].reshape(10,10).mean(1)
    se_m=bm.std(ddof=1)/np.sqrt(10); se_d=bd.std(ddof=1)/np.sqrt(10)
    r=dict(seqname=q,L=len(q),sd_mon=m.std(ddof=1),sd_dim=d.std(ddof=1),se_mon_block=se_m,se_dim_block=se_d,
           se_dEdge_block=np.sqrt(se_m**2+se_d**2),sd_dEdge_singleframe=np.sqrt(m.var(ddof=1)+d.var(ddof=1)),
           dEdge_final=d[-1]-m[-1],dEdge_mean=d.mean()-m.mean(),
           drift=(d[50:100].mean()-m[50:100].mean())-(d[:50].mean()-m[:50].mean()))
    # bootstrap: (a) block bootstrap of the last-50% mean; (b) single-frame draw (what a final-frame label could have been)
    B=2000; ib=rng.integers(0,10,(B,10)); jb=rng.integers(0,10,(B,10))
    r['P_mean_gt1']=np.mean(bd[jb].mean(1)-bm[ib].mean(1)>1)
    r['P_single_gt1']=np.mean(d[rng.integers(0,101,B)]-m[rng.integers(0,101,B)]>1)
    rows.append(r)
T=pd.DataFrame(rows).set_index('seqname'); T['table1']=T.index.isin(top); T.to_csv('noise_per_sequence.csv')
print('n sequences',len(T))
for key,g in [('ALL',T)]+[(f'L{L}',g) for L,g in T.groupby('L')]:
    print(f'{key} n={len(g)}: median SD(Edge_mon)={g.sd_mon.median():.4f} SD(Edge_dim)={g.sd_dim.median():.4f} | median block-SE(dEdge, last-50% mean)={g.se_dEdge_block.median():.4f} '
          f'(90th pct {g.se_dEdge_block.quantile(.9):.4f}) | median single-frame SD(dEdge)={g.sd_dEdge_singleframe.median():.4f} (90th {g.sd_dEdge_singleframe.quantile(.9):.4f}) | '
          f'median |final - mean| = {(g.dEdge_final-g.dEdge_mean).abs().median():.4f} | median |drift 2nd-1st half| = {g.drift.abs().median():.4f}')
print('Transformer MAE 0.145 (iter-2 test) / 0.172 (iter-1 test) vs median single-frame SD(dEdge) %.3f and block-SE %.3f'%(T.sd_dEdge_singleframe.median(),T.se_dEdge_block.median()))
w=T.L==4
print('tetra only: median single-frame SD %.3f; RMS single-frame SD %.3f -> noise-floor R2 ceiling for final-frame labels ~ 1 - mean(var_noise)/var(dEdge_tetra) = %.3f'%(
    T[w].sd_dEdge_singleframe.median(),np.sqrt((T[w].sd_dEdge_singleframe**2).mean()),1-(T[w].sd_dEdge_singleframe**2).mean()/src[src.L==4].dEdge.var()))
print('irreducible MSE floor (mean single-frame var, tetra) = %.4f vs transformer test MSE 0.034'%(T[w].sd_dEdge_singleframe**2).mean())
print('Spearman(final, last-50%% mean) = %.4f, Pearson = %.4f (n=%d)'%(spearmanr(T.dEdge_final,T.dEdge_mean)[0],pearsonr(T.dEdge_final,T.dEdge_mean)[0],len(T)))
for L,g in T.groupby('L'): print(f'   L{L}: Spearman {spearmanr(g.dEdge_final,g.dEdge_mean)[0]:.4f}')
print('\nTable-1 sequences:'); print(T[T.table1].sort_values(['L','dEdge_final'],ascending=[True,False])[['L','dEdge_final','dEdge_mean','se_dEdge_block','sd_dEdge_singleframe','P_mean_gt1','P_single_gt1']].round(3).to_string())
fig,ax=plt.subplots(1,3,figsize=(6.5,2.1))
ax[0].hist(T.se_dEdge_block,bins=40,color='#6A9BC3',alpha=0.8,label='block SE (last-50% mean)'); ax[0].hist(T.sd_dEdge_singleframe,bins=40,color='#E07B54',alpha=0.6,label='single-frame SD')
ax[0].axvline(0.145,color='k',ls='--',lw=0.7); ax[0].text(0.15,ax[0].get_ylim()[1]*0.55,'transformer\nMAE 0.145',fontsize=6); ax[0].set_xlabel('$\\Delta$Edge uncertainty'); ax[0].legend(frameon=False,loc='upper right',fontsize=5); ax[0].set_title('a  Noise floor (n=%d)'%len(T))
ax[1].scatter(T.dEdge_mean,T.dEdge_final,s=2,lw=0,c=T.L,cmap='viridis'); l=[T.dEdge_mean.min(),T.dEdge_mean.max()]; ax[1].plot(l,l,'k--',lw=0.6)
ax[1].set_xlabel('$\\Delta$Edge, mean frames 102-202'); ax[1].set_ylabel('$\\Delta$Edge, final frame'); ax[1].set_title('b  $\\rho$ = %.3f'%spearmanr(T.dEdge_final,T.dEdge_mean)[0])
t1=T[T.table1].sort_values('dEdge_final'); ax[2].errorbar(t1.dEdge_mean,range(len(t1)),xerr=1.96*t1.sd_dEdge_singleframe,fmt='o',ms=2,lw=0.6,color='#3B6EA8',label='mean ± 1.96 single-frame SD')
ax[2].plot(t1.dEdge_final,range(len(t1)),'x',ms=3,color='#E07B54',label='final frame'); ax[2].axvline(1,color='k',ls=':',lw=0.6)
ax[2].set_yticks(range(len(t1))); ax[2].set_yticklabels(t1.index,fontsize=5); ax[2].set_xlabel('$\\Delta$Edge'); ax[2].set_title('c  Table-1 sequences'); ax[2].legend(frameon=False,fontsize=5,loc='lower right')
fig.tight_layout(); fig.savefig('noise_floor.png',dpi=300); print('done')
