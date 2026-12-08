import pandas as pd, numpy as np
d=pd.read_csv('data/network/candidate_table_data/dedge_source.csv')
rng=np.random.default_rng(1)
top=['CAS','CAT','SAC','TAC','GAC','CAV','CAI','CGP','CAP','CGQ','AAAC','INAC','QAGC','NGAC','AAGC','QGAC','MNAC','CAAA','CGAG','CAGN','CH','YC','HC','CY','SC']
# stratified: all 38 dipeptides, 300 tripeptides (100 per C pos), 640 tetrapeptides (160 per C pos), plus forced Table-1 seqs
parts=[d[d.peptide_length=='Dipeptide']]
for L,n in [('Tripeptide',100),('Tetrapeptide',160)]:
    for c in sorted(d[d.peptide_length==L].C_position.unique()):
        g=d[(d.peptide_length==L)&(d.C_position==c)]
        parts.append(g.iloc[rng.choice(len(g),n,replace=False)])
s=pd.concat(parts+[d[d.seqname.isin(top)]]).drop_duplicates('seqname')
s['table1']=s.seqname.isin(top)
s[['seqname','peptide_length','C_position','dEdge','table1']].to_csv('sample.csv',index=False)
print(len(s), s.peptide_length.value_counts().to_dict(), s.table1.sum())
