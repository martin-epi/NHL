"""cCRE V3 / B-cell and germinal-centre DNase peaks overlapping lead SNPs and EUR r2>=0.8 proxies (GRCh38)."""
import sys, glob, os, subprocess, numpy as np, pandas as pd, duckdb
from config import *
E = ROOT + '/external'; T = f'{RES}/interim/clump'
B = {'cCRE': pd.read_csv(f'{E}/ENCODE_cCRE_V3/GRCh38-cCREs.bed', sep='\t', header=None, usecols=[0, 1, 2, 5]), 'Bcell_DNase': pd.read_csv(f'{E}/ENCSR891VOV/ENCFF245RKH.bed.gz', sep='\t', header=None, usecols=[0, 1, 2]), 'GC_DNase': pd.read_csv(f'{E}/ENCSR000EIZ/ENCFF873DEI.bed.gz', sep='\t', header=None, usecols=[0, 1, 2])}
B = {k: {c: g.sort_values(1).values for c, g in v.groupby(0)} for k, v in B.items()}
def hit(k, c, p):
    g = B[k].get(f'chr{c}'); s = g[:, 1].astype(int); j = np.searchsorted(s, p, 'left') - 1      # BED 0-based half-open: s < pos <= e
    for i in range(j, max(j - 6, -1), -1):
        if s[i] < p <= g[i, 2]: return g[i, 3] if g.shape[1] > 3 else True
    return None
L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci.tsv', sep='\t')[['chr', 'pos38', 'rsid', 'nearest_gene']].rename(columns={'pos38': 'pos'}).assign(set='NHL_ALL P<5e-8')
L = L[~((L.chr == 6) & L.pos.between(25e6, 34e6))].drop_duplicates(['chr', 'pos']); R = []; con = duckdb.connect()
for r in L.itertuples():
    o = f'{T}/reg_{r.chr}_{r.pos}'; pr = pd.DataFrame({'rsid': [r.rsid], 'R2': [1.]})
    if isinstance(r.rsid, str):
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--out', o], stdout=subprocess.DEVNULL)
        if os.path.exists(o + '.ld'): pr = pd.read_csv(o + '.ld', sep=r'\s+')[['SNP_B', 'R2']].rename(columns={'SNP_B': 'rsid'})
    q = con.execute(f"select distinct rsid,pos from '{RES}/ref/ref1kg.parquet' join pr using(rsid) where chr={r.chr}").df().merge(pr, on='rsid')
    if not (q.pos == r.pos).any(): q = pd.concat([q, pd.DataFrame([dict(rsid=r.rsid, pos=r.pos, R2=1.)])])
    for k in B: q[k] = [hit(k, r.chr, p) for p in q.pos]
    ld = q[q.pos == r.pos].iloc[0]; f = lambda k: ';'.join(q[q[k].notna()].sort_values('R2', ascending=False).rsid.astype(str).head(5)); cl = sorted({z.split(',')[0] for z in q.cCRE.dropna()})
    both = q[q.cCRE.notna() & (q.Bcell_DNase.notna() | q.GC_DNase.notna())].sort_values('R2', ascending=False)
    R.append(dict(set=r.set, chr=r.chr, pos=r.pos, rsid=r.rsid, nearest_gene=r.nearest_gene, n_proxy=len(q), lead_cCRE=ld.cCRE, lead_Bcell=bool(ld.Bcell_DNase), lead_GC=bool(ld.GC_DNase), cCRE_classes=','.join(cl), cCRE_snps=f('cCRE'), Bcell_snps=f('Bcell_DNase'), GC_snps=f('GC_DNase'), cCRE_and_B_open_snps=';'.join(both.rsid.astype(str).head(5))))
R = pd.DataFrame(R); os.makedirs(f'{RES}/annotation', exist_ok=True); R.to_csv(f'{RES}/annotation/regulatory_overlap.tsv', sep='\t', index=False); print(R.drop(columns=['cCRE_snps', 'Bcell_snps', 'GC_snps']).to_string())
