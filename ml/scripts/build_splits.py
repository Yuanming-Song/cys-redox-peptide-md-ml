"""Build 70/15/15 train/valid/test splits for both iterations from the dEdge labels in dedge_source.csv.
Iteration 1: all di-, tri-, and Cys-position-1 tetrapeptides. Iteration 2: the tetrapeptide (Cys 2-4) sequence set listed in
data/ml/iteration2_sequence_set/. Stratified by (peptide length, C position); seed 42. Run from the repository root."""
import csv, random, collections
SRC = 'data/network/candidate_table_data/dedge_source.csv'
SEQSET2 = 'data/ml/iteration2_sequence_set/dedge_'
OUT = 'data/ml'
src = {r['seqname']: r for r in csv.DictReader(open(SRC))}
seqset2 = collections.defaultdict(set)
for s in ('train', 'valid', 'test'):
    for r in csv.DictReader(open(SEQSET2 + s + '_seqs.csv')): seqset2[r['Feature']].add(float(r['Label']))
assert all(len(v) == 1 for v in seqset2.values()), 'duplicate rows with different labels'
assert all(abs(next(iter(v)) - float(src[k]['dEdge'])) < 1e-9 for k, v in seqset2.items())
it1 = [k for k, r in src.items() if r['peptide_length'] in ('Dipeptide', 'Tripeptide') or (r['peptide_length'] == 'Tetrapeptide' and r['C_position'] == '1')]
it2 = sorted(seqset2)
def split(seqs, prefix, d):
    rng = random.Random(42); out = {'train': [], 'valid': [], 'test': []}
    strata = collections.defaultdict(list)
    for k in sorted(seqs): strata[(src[k]['peptide_length'], src[k]['C_position'])].append(k)
    for key in sorted(strata):
        v = strata[key]; rng.shuffle(v); n = len(v)
        nv = round(0.15 * n); nt = round(0.15 * n)
        out['test'] += v[:nt]; out['valid'] += v[nt:nt + nv]; out['train'] += v[nt + nv:]
    for s, v in out.items():
        rng.shuffle(v)
        with open(f'{OUT}/{d}/training/Sequential_Peptides_edges/{prefix}{s}_seqs.csv', 'w', newline='') as f:
            w = csv.writer(f); w.writerow(['Index', 'Feature', 'Label'])
            for i, k in enumerate(v): w.writerow([i, k, src[k]['dEdge']])
    allv = sum(out.values(), []); assert len(allv) == len(set(allv)) == len(seqs)
    print(d, {s: len(v) for s, v in out.items()}, 'total', len(allv),
          dict(collections.Counter((src[k]['peptide_length'][:5], src[k]['C_position']) for k in out['test'])))
split(it1, 'ddedge_', 'iteration1')
split(it2, 'dedge_', 'iteration2')
