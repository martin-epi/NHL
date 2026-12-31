"""MR-MEGA (Magi 2017) model re-implemented in numpy: meta-regression of cohort effects on T=2 axes of genetic variation
(classical MDS of mean squared allele-frequency differences). Needs >= T+3 = 5 cohorts per SNP. Output meta/NHL_ALL_mrmega.parquet"""
import duckdb, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from scipy.stats import chi2
from config import *
S = META['NHL_ALL']; K = len(S); T = 2; P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='8GB'")
g = con.execute(f"select chr,pos,{','.join('af_'+s for s in S)} from {P} where " + ' and '.join(f'af_{s} between .05 and .95' for s in S) + ' and not (chr=6 and pos between 25000000 and 34000000)').df()
g['bin'] = g.pos // 1_000_000; g = g.groupby(['chr', 'bin']).first(); X = g[['af_' + s for s in S]].to_numpy()
D = ((X[:, :, None] - X[:, None, :])**2).mean(0)
J = np.eye(K) - 1 / K; ev, U = np.linalg.eigh(-.5 * J @ D @ J); o = np.argsort(-ev)[:T]; PC = U[:, o] * np.sqrt(ev[o])
print('SNPs for MDS', len(X)); print(pd.DataFrame(PC, index=S, columns=['PC1', 'PC2'])); print('eigenvalues', np.sort(ev)[::-1])
pd.DataFrame(PC, index=S, columns=['PC1', 'PC2']).to_csv(f'{RES}/meta/mrmega_axes.tsv', sep='\t')
A = np.column_stack([np.ones(K), PC]); w = None; lp = lambda q, df: -chi2.logsf(np.maximum(q, 0), df) / np.log(10)
for c in range(1, 23):
    d = con.execute(f"select chr,pos,a,b,iref,{','.join(f'beta_{s},se_{s}' for s in S)} from {P} where chr={c}").df()
    B = d[['beta_' + s for s in S]].to_numpy(); W = d[['se_' + s for s in S]].to_numpy()**-2; ok = np.isfinite(B); k = ok.sum(1)
    i = np.flatnonzero(k >= T + 3); B, W, k = np.where(ok, B, 0)[i], np.where(ok, W, 0)[i], k[i]
    XtWX = np.einsum('nk,ki,kj->nij', W, A, A); XtWy = np.einsum('nk,ki,nk->ni', W, A, B)
    cond = np.linalg.cond(XtWX); g_ok = cond < 1e10; i, B, W, k, XtWX, XtWy = [z[g_ok] for z in (i, B, W, k, XtWX, XtWy)]
    al = np.linalg.solve(XtWX, XtWy[..., None])[..., 0]; tss0 = (W * B * B).sum(1); mod = (al * XtWy).sum(1); rss = tss0 - mod
    fe = (W * B).sum(1)**2 / W.sum(1); rssF = tss0 - fe
    t = pa.table(dict(chr=d.chr.values[i], pos=d.pos.values[i], a=d.a.values[i], b=d.b.values[i], iref=d.iref.values[i], k=k, chisq_assoc=mod, nlp_assoc=lp(mod, T + 1), nlp_anc_het=lp(rssF - rss, T), nlp_resid_het=lp(rss, k - T - 1)))
    if w is None: w = pq.ParquetWriter(f'{RES}/meta/NHL_ALL_mrmega.parquet', t.schema, compression='zstd')
    w.write_table(t)
w.close()
q = f"'{RES}/meta/NHL_ALL_mrmega.parquet'"
print(con.execute(f"select count(*) n, median(chisq_assoc)/{chi2.ppf(.5, T+1)} lam, count(*) filter (nlp_assoc>7.30103) gws from {q}").df())
