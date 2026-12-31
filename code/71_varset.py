"""Rule 41 variant set: CS95 variants, NHL_ALL and fine-mapping leads, and their EUR r2>=0.8 proxies (GRCh38 plus hg19)."""
import pandas as pd, numpy as np, glob, os, duckdb
from config import *
V = pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{RES}/interim/finemap/variants_*.tsv.gz'))); V = V[V.cs95.astype(bool) | V.is_lead | (V.r2_lead >= .8)]
V = V[['set', 'locus', 'chr', 'pos', 'a', 'b', 'rsid', 'is_lead', 'r2_lead', 'abf_pip', 'cs95']]
S = pd.read_csv(f'{RES}/finemap/locus_summary.tsv', sep='\t'); L = pd.read_csv(f'{RES}/geneprio/gene_priority_master.tsv', sep='\t')[['locus', 'lead_rsID']]; L[['chr', 'pos']] = L.locus.str.split(':', expand=True).astype(int)
R = []; con = duckdb.connect(); K = con.execute(f"select rsid,chr,pos,a,b from '{RES}/ref/ref1kg.parquet'").df()
for r in L.itertuples():
    s = S[S.chr == r.chr]; loc = s.iloc[(s.lead_pos - r.pos).abs().argmin()]; assert abs(loc.lead_pos - r.pos) < 6e5, r
    d = pd.read_csv(f'{RES}/interim/clump/reg_{r.chr}_{r.pos}.ld', sep=r'\s+')[['SNP_B', 'R2']].rename(columns={'SNP_B': 'rsid', 'R2': 'r2_all_lead'}); q = K[K.chr == r.chr].merge(d, on='rsid'); assert r.lead_rsID in set(q.rsid), r.lead_rsID
    R.append(q.assign(locus=loc.locus, set=loc['set'], master=r.locus))
Q = pd.concat(R); T = V.merge(Q[['locus', 'chr', 'pos', 'a', 'b', 'r2_all_lead', 'rsid']].rename(columns={'rsid': 'rs2'}), on=['locus', 'chr', 'pos', 'a', 'b'], how='outer'); T['rsid'] = T.rsid.fillna(T.rs2); T['set'] = T.locus.map(S.set_index('locus')['set'])
T['master'] = T.locus.map(Q.drop_duplicates('locus').set_index('locus').master); T['is_all_lead'] = T.rsid.isin(L.lead_rsID); T['is_lead'] = T.is_lead.fillna(False).astype(bool); T['cs95'] = T.cs95.fillna(False).astype(bool); T = T.drop(columns='rs2')
B = pd.concat(pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 3], names=['chr', 'rsid', 'x', 'pos37', 'a1', 'a2']) if 0 else pd.read_csv(f, sep=r'\s+', header=None).iloc[:, [0, 1, 3]].set_axis(['c', 'rsid', 'pos37'], axis=1) for f in [f'{SW}/1kg.v3/EUR.bim'])
T = T.merge(B[B.rsid.isin(T.rsid)].drop_duplicates('rsid')[['rsid', 'pos37']], on='rsid', how='left'); T['r2_max'] = T[['r2_lead', 'r2_all_lead']].max(axis=1); T.loc[T.is_lead | T.is_all_lead, 'r2_max'] = 1.; T['proxy08'] = T.r2_max >= .8
m = T.pos37.isna(); M = pd.read_parquet(f'{RES}/interim/finemap/map.parquet').drop_duplicates('pos').set_index('pos').pos37 if m.any() else {}
T.loc[m, 'pos37'] = T[m].pos.map(M); print('no hg19 position', T.pos37.isna().sum()); T.to_csv(f'{RES}/interim/annot/varset.tsv', sep='\t', index=False)
print(len(T), 'rows', T.rsid.nunique(), 'rsIDs; CS95', T.cs95.sum(), 'proxy>=0.8', T.proxy08.sum(), 'loci', T.locus.nunique()); print(T.groupby('locus').agg(n=('rsid', 'size'), cs=('cs95', 'sum'), px=('proxy08', 'sum')).T.to_string())
