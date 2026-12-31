"""rg table and FDR."""
import re, json, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
O = f'{RES}/autoimmune_pilot'; D = f'{RES}/interim/ai/ldsc'; rows = []
def tab(f):
    t = open(f'{D}/{f}.log').read(); t = t[t.index('Summary of Genetic Correlation'):].split('\n')[1:]; h = t[0].split(); R = [dict(zip(h, l.split())) for l in t[1:] if 'sumstats' in l]
    p = open(f'{D}/{f}.log').read(); g = [tuple(map(float, x)) for x in re.findall(r'Z-score: (\S+)\nP: (\S+)', p)]; h1 = re.search(r'Heritability of phenotype 1\n-+\nTotal Observed scale h2: (\S+) \((\S+)\)', p)
    for r, (z, pv) in zip(R, g): r.update(z=z, nhl_h2=float(h1[1]), nhl_h2_se=float(h1[2]))
    return R
for s in ('', '_x4', '_x13'):
    for f in ('NHL_EUR__A', 'NHL_noUKB__PSO', 'NHL_noFIN__GRAVES', 'NHL_US__T1D', 'NHL_US__HASH') + (('NHL_EUR__D', 'NHL_EUR__SScchk', 'CLL__A') if not s else ()):
        for r in tab(f + s):
            c = lambda v: re.sub(r'(_x\d+)?\.sumstats\.gz', '', v); rows.append(dict(regions=s[1:] or 'main', run=f, nhl=c(r['p1']), trait=c(r['p2']), **{k: float(r[k]) for k in ('rg','se','z','h2_obs','h2_obs_se','h2_int','h2_int_se','gcov_int','gcov_int_se','nhl_h2','nhl_h2_se')}))
d = pd.DataFrame(rows); d['p'] = 2*norm.sf((d.rg/d.se).abs()); d['h2_z'] = d.h2_obs/d.h2_obs_se; d['nhl_h2_z'] = d.nhl_h2/d.nhl_h2_se; d['int_z'] = d.gcov_int/d.gcov_int_se
for x in ('main', 'x4', 'x13'):
    q = pd.read_csv(f"{O}/gsem_rg{'' if x == 'main' else '_'+x}.csv").set_index(['t1', 't2'])
    for i in d.index[d.regions == x]:
        k = (d.trait[i], d.nhl[i]);
        if k in q.index: d.loc[i, ['gsem_rg', 'gsem_se']] = q.loc[k, ['rg', 'rg_se']].values
d['gsem_p'] = 2*norm.sf((d.gsem_rg/d.gsem_se).abs()); bh = lambda p: (lambda o, m: pd.Series(np.minimum.accumulate((p.values[o]*m/np.arange(1, m+1))[::-1])[::-1].clip(max=1), index=p.index[o]))(np.argsort(p.values), len(p))
el = ~d.run.isin(['CLL__A', 'NHL_EUR__D', 'NHL_EUR__SScchk']); zmain = d[el & (d.regions == 'main')].set_index('trait').h2_z; d['eligible'] = el & d.trait.map(zmain).gt(4)
for x in ('main', 'x4', 'x13'):
    j = d.index[d.eligible & (d.regions == x)]; d.loc[j, 'fdr'] = bh(d.p[j]); d.loc[j, 'gsem_fdr'] = bh(d.gsem_p[j])
d.to_csv(f'{O}/rg_nhl.tsv', sep='\t', index=False); pd.set_option('display.width', 260); pd.set_option('display.max_columns', 40)
print(d[['regions','nhl','trait','rg','se','p','fdr','gsem_rg','gsem_se','gsem_p','gsem_fdr','h2_obs','h2_z','h2_int','nhl_h2_z','gcov_int','int_z','eligible']].round(4).to_string())
m = d[d.eligible & (d.regions == 'main')]; alt = {n: int((bh(m[m.trait.isin(S)].p) < .05).sum()) for n, S in dict(all=set(m.trait), no_overlap_only=set('RA SLE MS JIA PBC PSC VIT'.split()), nhl_h2z4=set(m.trait[m.nhl_h2_z > 4])).items()}; print('n FDR<0.05 by set of diseases', alt)
