import pandas as pd, numpy as np
R=''
AA='ACDEFGHIKLMNPQRSTVWY'
LENS={'Dipeptide':2,'Tripeptide':3,'Tetrapeptide':4}
def load_src():
    d=pd.read_csv(R+'data/network/candidate_table_data/dedge_source.csv')
    d['L']=d.seqname.str.len(); d['mon']=d.monomer_edges/300; d['dim']=d.dimer_edges/300
    return d
def termpos(L):
    # terminus-anchored position labels for sequence index 0..L-1
    return {2:['N','C'],3:['N','N+1','C'],4:['N','N+1','N+2','C']}[L]
POS=['N','N+1','N+2','C']
