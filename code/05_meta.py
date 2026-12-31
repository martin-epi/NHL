"""Fixed-effect IVW meta on allele-matched GRCh38 keys + all pre-specified leave-out / split subsets. usage: 05_meta.py NHL_ALL|NFL|TNK
Effect allele everywhere = b. A variant enters a subset meta only when present in >=2 of its cohorts (or in all, if the subset has one cohort)."""
import sys, duckdb, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from scipy.stats import norm, chi2
from config import *
name = sys.argv[1]; S = META[name]; K = len(S)
sub = {name: S}
if name == 'NHL_ALL':
    E, A = META['NHL_EUR'], META['NHL_EAS']; sub.update(NHL_EUR=E, NHL_EAS=A)
    for s in S: sub['LOO_' + s] = [x for x in S if x != s]
    for s in E: sub['EURLOO_' + s] = [x for x in E if x != s]
    sub['LOA_EUR'] = [x for x in S if not x.endswith('EUR')]; sub['LOA_EAS'] = [x for x in S if not x.endswith('EAS')]
    sub['SPLIT_US'] = ['NHL_MVP_EUR', 'NHL_MGI_EUR']; sub['SPLIT_FIUK'] = ['NHL_FINNGEN_EUR', 'NHL_UKB_EUR']
lp = lambda z: -(norm.logsf(np.abs(z)) + np.log(2)) / np.log(10)
def run(c):
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='4GB'; set threads=3")
    sel = ','.join(f"max(beta) filter (s={i}) b{i}, max(se) filter (s={i}) s{i}, max(af) filter (s={i}) f{i}, max(nlp) filter (s={i}) p{i}" for i in range(K))
    un = ' union all '.join(f"select chr,pos,a,b,iref,beta,se,af,nlp,n,rsid,{i} s from '{RES}/interim/qc/{s}.parquet' where chr={c}" for i, s in enumerate(S))
    # variants seen in one cohort only cannot be meta-analysed and are not carried forward (they remain in interim/qc)
    d = con.execute(f"select chr,pos,a,b,iref,any_value(rsid) rsid,{sel} from ({un}) group by chr,pos,a,b,iref having count(*)>1 order by pos,a,b,iref").df()
    B = d[[f'b{i}' for i in range(K)]].to_numpy(float); SE = d[[f's{i}' for i in range(K)]].to_numpy(float); AF = d[[f'f{i}' for i in range(K)]].to_numpy(float)
    ok = np.isfinite(B); W = np.where(ok, 1 / SE**2, 0); B0 = np.where(ok, B, 0); o = {}
    for t, L in sub.items():
        ix = [S.index(x) for x in L]; Wt, Bt, k = W[:, ix], B0[:, ix], ok[:, ix].sum(1); sw = Wt.sum(1); use = k >= min(2, len(ix))
        with np.errstate(all='ignore'):
            b = np.where(use, (Wt * Bt).sum(1) / sw, np.nan); se = np.where(use, sw**-.5, np.nan)
            o[f'beta_{t}'], o[f'se_{t}'], o[f'nlp_{t}'] = b, se, lp(b / se)
            if t in META or t.startswith('SPLIT'):
                q = np.where(use, (Wt * (Bt - b[:, None])**2).sum(1), np.nan); df = k - 1; o[f'k_{t}'] = k
                o[f'Q_{t}'] = q; o[f'nlpQ_{t}'] = -chi2.logsf(q, np.maximum(df, 1)) / np.log(10); o[f'I2_{t}'] = np.where(use, np.clip(1 - df / np.maximum(q, 1e-300), 0, 1) * 100, np.nan)
                nc = np.array([F[x][3] for x in L], float); m = (ok[:, ix] * nc).sum(1); o[f'ncase_{t}'] = m
                o[f'af_{t}'] = np.nansum(np.where(ok[:, ix], AF[:, ix], 0) * nc, 1) / np.maximum(m, 1)
    for i, s in enumerate(S):
        for x, y in zip('bsfp', ('beta', 'se', 'af', 'nlp')): o[f'{y}_{s}'] = d[f'{x}{i}'].to_numpy()
    t = {k: pa.array(d[k], type=ty) for k, ty in dict(chr=pa.int32(), pos=pa.int64(), a=pa.string(), b=pa.string(), iref=pa.string(), rsid=pa.string()).items()}
    t.update({k: pa.array(v, type=pa.int8() if k.startswith('k_') else pa.float32(), from_pandas=True) for k, v in o.items()}); return pa.table(t)
if __name__ == '__main__' and '--summary' not in sys.argv:
    from multiprocessing import Pool
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='6GB'; set threads=8"); w = None
    with Pool(4) as p:
        for c, t in enumerate(p.imap(run, range(1, 23)), 1):
            if w is None: w = pq.ParquetWriter(f'{RES}/meta/{name}_wide.parquet', t.schema, compression='zstd')
            w.write_table(t); print(name, c, t.num_rows, flush=True)
    w.close()
if __name__ == '__main__':
    con = duckdb.connect(); con.execute("set enable_progress_bar=false; set memory_limit='6GB'; set threads=8")
    x = con.execute(f"select * exclude(rn) from (select 1 rn, " + ','.join(f"count(*) filter (isfinite(beta_{t})) n_{t}, median(beta_{t}*beta_{t}/(se_{t}*se_{t})) filter (isfinite(beta_{t}))/0.4549364 lam_{t}, count(*) filter (isfinite(nlp_{t}) and nlp_{t}>7.30103) gws_{t}" for t in sub) + f" from '{RES}/meta/{name}_wide.parquet')").df()
    r = pd.DataFrame([dict(meta=t, cohorts=';'.join(L), cases=sum(F[s][3] for s in L), controls=sum(F[s][4] for s in L), n_variants=x[f'n_{t}'][0], lambda_GC=x[f'lam_{t}'][0], n_gws=x[f'gws_{t}'][0]) for t, L in sub.items()])
    r.to_csv(f'{RES}/meta/{name}_summary.tsv', sep='\t', index=False); print(r.drop(columns='cohorts').to_string())
