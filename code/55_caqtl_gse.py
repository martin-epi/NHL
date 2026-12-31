"""GSE118189 enrichment: leads+proxies versus the earlier 1000 MAF-matched background SNPs, same proxy-count strata as 27b."""
import pandas as pd, numpy as np, re, glob, json
from config import *
from scipy.stats import norm
T = f'{RES}/interim/clump'; A = pd.read_csv(f'{RES}/annotation/regulatory_overlap.tsv', sep='\t'); A = A[A.set.str.startswith('NHL_ALL')]; import duckdb; con = duckdb.connect(); con.execute('set threads=2')
P = pd.concat(pd.read_csv(f, sep=r'\s+')[['SNP_A', 'SNP_B']] for f in glob.glob(f'{T}/bg[0-9]*.ld')); P['grp'] = 'bg'; Q = []
for r in A.itertuples():
    try: d = pd.read_csv(f'{T}/reg_{r.chr}_{r.pos}.ld', sep=r'\s+')[['SNP_B']]; 
    except FileNotFoundError: d = pd.DataFrame({'SNP_B': [r.rsid]})
    d['SNP_A'] = f'{r.chr}:{r.pos}'; Q.append(d)
Q = pd.concat(Q).assign(grp='nhl'); X = pd.concat([P, Q]); ids = X[['SNP_B']].drop_duplicates(); m = con.execute(f"select distinct i.SNP_B, r.chr, r.pos from ids i join '{RES}/ref/ref1kg.parquet' r on r.rsid=i.SNP_B").df(); X = X.merge(m, on='SNP_B'); print('bg', X[X.grp == 'bg'].SNP_A.nunique(), 'nhl', X[X.grp == 'nhl'].SNP_A.nunique())
K = pd.read_csv(f'{RES}/annotation/GSE118189_open_peaks_GRCh38.tsv.gz', sep='\t'); cells = {'naive B': 'Naive_B', 'memory B': 'Mem_B', 'plasmablast': 'Plasmablasts', 'bulk B': 'Bulk_B', 'CD4 Teff': 'Effector_CD4pos_T', 'Tfh': 'Follicular_T_Helper', 'NK': 'Mature_NK', 'monocyte': 'Monocytes'}; G = {}
for n, c in cells.items():
    cc = [x for x in K.columns if re.fullmatch(c + '-[SU]', x)]; k = K[K[cc].max(axis=1) > 0]; v = np.zeros(len(X), bool)
    for ch, g in k.groupby('chr'):
        i = np.where('chr' + X.chr.astype(str).values == ch)[0]; s = np.sort(g.start.values); e = g.set_index('start').end[s].values if g.start.is_unique else g.sort_values('start').end.values; j = np.searchsorted(s, X.pos.values[i], 'left') - 1; v[i] = (j >= 0) & (X.pos.values[i] <= e[np.maximum(j, 0)])
    X[n] = v
g = X.groupby(['grp', 'SNP_A']).agg(n=('SNP_B', 'size'), **{c: (c, 'any') for c in cells}).reset_index(); b, h = g[g.grp == 'bg'], g[g.grp == 'nhl']; q = pd.qcut(h.n, 3, labels=False, retbins=True)[1]; q[0], q[-1] = 0, 1e9; gb, gh = pd.cut(b.n, q, labels=False), pd.cut(h.n, q, labels=False); rng = np.random.default_rng(1); R = []
for c in cells:
    p = np.array([b[c][gb == t].mean() for t in gh]); sim = (rng.random((200000, len(p))) < p).sum(1); R.append(dict(cell=c, loci=len(h), observed=int(h[c].sum()), expected=round(p.sum(), 1), P_one_sided=(1 + (sim >= h[c].sum()).sum()) / 200001))
R = pd.DataFrame(R); R.to_csv(f'{RES}/annotation/GSE118189_background.tsv', sep='\t', index=False); print(R.to_string()); h.to_csv(f'{RES}/annotation/GSE118189_loci.tsv', sep='\t', index=False)
