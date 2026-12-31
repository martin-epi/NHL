"""Pre-specified in-data replication (PRESPECIFIED_RULES.md): EUR->EAS, EUR->AFR, and the two EUR half splits."""
import duckdb, numpy as np, pandas as pd, subprocess
from scipy.stats import norm, binomtest
from scipy.optimize import minimize_scalar
from config import *
from loci_lib import *
con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=6; set memory_limit='8GB'"); P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
TESTS = [('NHL_EUR', ['NHL_EAS', 'NHL_MVP_AFR']), ('SPLIT_US', ['SPLIT_FIUK']), ('SPLIT_FIUK', ['SPLIT_US'])]
def shrink(b, s, p1):      # conditional-likelihood estimate given |z|>c (Zhong & Prentice 2008)
    c = norm.isf(p1 / 2); f = lambda m: -(norm.logpdf(b, m, s) - np.log(norm.sf(c - m / s) + norm.cdf(-c - m / s))); return minimize_scalar(f, bounds=sorted((0, b)), method='bounded').x
def proxy(r, cand, tag):   # cand: discovery variants within 500 kb present in the test set; r2>=0.8 in EUR
    cand = cand[cand.rsid.notna()]
    if pd.isna(r.rsid) or cand.empty: return None
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--threads', '3', '--out', f'{TMP}/{tag}'], stdout=subprocess.DEVNULL)
    try: ld = pd.read_csv(f'{TMP}/{tag}.ld', sep=r'\s+')
    except FileNotFoundError: return None
    c = cand.merge(ld[['SNP_B', 'R2']], left_on='rsid', right_on='SNP_B').sort_values('nlp', ascending=False); return None if c.empty else c.iloc[0]
A = []
for disc, tests in TESTS:
    d = con.execute(f"select *, nlp_{disc} nlp from {P} where isfinite(nlp_{disc}) and nlp_{disc}>5").df()
    for p1 in (5e-8, 1e-6):
        L = clump(d, 'EUR', f'val_{disc}_{p1}', p1)
        if L.empty: continue
        L = annotate(L)
        for te in tests:
            rows = []
            for r in L.itertuples():
                x, how = r, 'lead'
                if not np.isfinite(getattr(r, f'beta_{te}')):
                    q = d[(d.chr == r.chr) & ((d.pos - r.pos).abs() < 5e5) & d[f'beta_{te}'].notna()]; pr = proxy(r, q, f'px_{disc}_{te}_{r.chr}_{r.pos}')
                    if pr is None: how = 'untestable'
                    else: x, how = pr, f'proxy {pr.rsid} r2={pr.R2:.2f}'
                o = dict(discovery=disc, test=te, p_threshold=p1, locus=f'{r.chr}:{r.pos}', region=r.region, rsid=r.rsid, nearest_gene=r.nearest_gene, known_class=r.known_class, used=how)
                if how != 'untestable':
                    b, s, bt, st = (float(getattr(x, k)) for k in (f'beta_{disc}', f'se_{disc}', f'beta_{te}', f'se_{te}'))
                    o.update(effect_allele=x.b, EAF_disc=getattr(x, f'af_{disc}'), EAF_test=getattr(x, f'af_{te}'), beta_disc=b, P_disc=10**-x.nlp, beta_wc=shrink(b, s, p1) if x.nlp > -np.log10(p1) else b, beta_test=bt, se_test=st, P_test=2 * norm.sf(abs(bt / st)), same_dir=np.sign(b) == np.sign(bt))
                rows.append(o)
            T = pd.DataFrame(rows); T['n_tested'] = n = int(T.used.ne('untestable').sum()); 
            if n:
                z = norm.isf(.025 / n)
                for e, c in (('beta_disc', 'power_bonf'), ('beta_wc', 'power_bonf_wc')): T[c] = norm.sf(z - (T[e] / T.se_test).abs())
                T['power_nominal_wc'] = norm.sf(1.959964 - (T.beta_wc / T.se_test).abs()); sd = T.same_dir == True
                T['verdict'] = np.select([T.used.eq('untestable'), sd & (T.P_test < .05 / n), sd & (T.P_test < .05)], ['untestable', 'replicated', 'nominal'], 'not supported')
            else: T['verdict'] = 'untestable'
            A.append(T)
A = pd.concat(A); A.to_csv(f'{RES}/loci/internal_replication_w500.tsv', sep='\t', index=False, float_format='%.5g')
G = A.groupby(['discovery', 'test', 'p_threshold'], sort=False); R = []
for k, g in G:
    t = g[g.used != 'untestable']; nm = t[t.region != 'MHC']; ns = int((t.same_dir == True).sum())
    R.append(dict(zip(['discovery', 'test', 'p_threshold'], k)) | dict(n_loci=len(g), n_tested=len(t), same_dir=ns, sign_P=binomtest(ns, len(t), .5, 'greater').pvalue if len(t) else np.nan, replicated=int((g.verdict == 'replicated').sum()), nominal_only=int((g.verdict == 'nominal').sum()), expected_replicated=t.power_bonf_wc.sum(), expected_nominal=t.power_nominal_wc.sum(), replicated_nonMHC=int((nm.verdict == 'replicated').sum())))
R = pd.DataFrame(R); R.to_csv(f'{RES}/loci/internal_replication_summary_w500.tsv', sep='\t', index=False, float_format='%.4g'); print(R.to_string())
print(A[A.p_threshold == 5e-8][['discovery', 'test', 'locus', 'region', 'rsid', 'nearest_gene', 'used', 'EAF_disc', 'EAF_test', 'beta_disc', 'P_disc', 'beta_test', 'P_test', 'power_bonf_wc', 'verdict']].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
