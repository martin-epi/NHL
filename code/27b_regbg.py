"""Background for 27_regulatory: 1,000 random LD-independent SNPs matched on MAF (+-0.05), outside MHC and >1 Mb from NHL loci; r2>=0.8 proxies by one plink call per chromosome."""
import numpy as np, pandas as pd, duckdb, subprocess, importlib, sys, os
from concurrent.futures import ThreadPoolExecutor
sys.argv = ['x']; from config import *; T = f'{RES}/interim/clump'
src = open('27_regulatory.py', encoding='utf8').read().split('L = pd.read_csv')[0]; exec(src)
A = pd.read_csv(f'{RES}/annotation/regulatory_overlap.tsv', sep='\t'); con = duckdb.connect(); con.execute('set threads=2'); ref = con.execute(f"select chr,pos,rsid,af_EUR from '{RES}/ref/ref1kg.parquet' where af_EUR between 0.01 and 0.99 and length(a)=1 and length(b)=1").df()
ind = set(open(f'{RES}/interim/mt/indep.txt').read().split()); ref['maf'] = np.minimum(ref.af_EUR, 1 - ref.af_EUR); I = ref[ref.rsid.isin(ind) & ~((ref.chr == 6) & ref.pos.between(25e6, 34e6))]
for r in A.itertuples(): I = I[~((I.chr == r.chr) & ((I.pos - r.pos).abs() < 1e6))]
m = A.merge(ref[['chr', 'pos', 'maf']].drop_duplicates(['chr', 'pos']), on=['chr', 'pos']).maf; rng = np.random.default_rng(1); S = pd.concat([I[(I.maf - x).abs() < .05].sample(34, random_state=int(rng.integers(1e9))) for x in m]).drop_duplicates('rsid').head(1000)
def ld(c):
    o = f'{T}/bg{c}'; S[S.chr == c].rsid.to_csv(o + '.txt', index=False, header=False)
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp-list', o + '.txt', '--chr', str(c), '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '2000', '--threads', '1', '--out', o], stdout=subprocess.DEVNULL); return pd.read_csv(o + '.ld', sep=r'\s+')[['SNP_A', 'SNP_B']]
with ThreadPoolExecutor(3) as e: P = pd.concat(e.map(ld, sorted(S.chr.unique())))
P = P.merge(ref[['chr', 'pos', 'rsid']], left_on='SNP_B', right_on='rsid')
for k in B: P[k] = [hit(k, c, p) is not None for c, p in zip(P.chr, P.pos)]
P['cCRE_and_B'] = P.cCRE & (P.Bcell_DNase | P.GC_DNase); g = P.groupby('SNP_A').agg(n=('rsid', 'size'), cCRE=('cCRE', 'any'), Bcell=('Bcell_DNase', 'any'), GC=('GC_DNase', 'any'), both=('cCRE_and_B', 'any'))
ob = dict(cCRE=A.cCRE_classes.notna(), Bcell=A.Bcell_snps.notna(), GC=A.GC_snps.notna(), both=A.cCRE_and_B_open_snps.notna()); from scipy.stats import fisher_exact
# also balance on number of proxies (stratified by quartile of the NHL loci)
q = pd.qcut(A.n_proxy, 3, labels=False, retbins=True)[1]; q[0], q[-1] = 0, 1e9; ga = pd.cut(A.n_proxy, q, labels=False); gg = pd.cut(g.n, q, labels=False); R = []
for k, v in ob.items():
    pr = np.array([g[k][gg == t].mean() for t in ga]); e = pr.sum(); sim = (rng.random((200000, len(pr))) < pr).sum(1)   # simulated null counts
    R.append(dict(annotation=k, loci=len(v), observed=int(v.sum()), expected_matched=round(e, 1), background_raw=round(g[k].mean(), 3), P_one_sided=(1 + (sim >= v.sum()).sum()) / 200001))
R = pd.DataFrame(R); R.to_csv(f'{RES}/annotation/regulatory_background.tsv', sep='\t', index=False); print(len(g)); print(R.to_string())
