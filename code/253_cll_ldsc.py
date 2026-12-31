"""univariate LDSC (project implementation, 04_ldsc.py) before/after and bivariate intercept existing x PLCO (sample overlap)."""
import json, importlib, duckdb, numpy as np
from config import *
M4 = importlib.import_module('04_ldsc'); L, M = M4.ld('EUR'); con = duckdb.connect(); con.register('L', L); O = f'{RES}/cll_plus_plco'
d = con.execute(f"""select beta_existing/se_existing z0, beta_plco/se_plco zp, beta/se z, L2, w from '{O}/cll_meta_wide.parquet' p join L on p.rsid=L.SNP where not indel and not (chr=6 and pos between 25000000 and 34000000) order by chr,pos""").df()
N0, Np = 17696.82, 1673.19; R = {}
for n, z, N in (('before', d.z0, N0), ('after', d.z, N0+Np)):
    k = (z**2 < 80).values; a, sa, b, sb = M4.ldsc((z**2).values[k], d.L2.values[k], d.w.values[k], N, M); R[n] = dict(n=int(k.sum()), mean_chi2=float((z[k]**2).mean()), intercept=a, intercept_se=sa, h2=b, h2_se=sb, h2_z=b/sb)
q = d[d.zp.notna() & (d.z0**2 < 80) & (d.zp**2 < 80)]; y, l = (q.z0*q.zp).values, q.L2.values; w = 1/np.maximum(q.w.values, 1); s = (np.abs(q.z0*q.zp) < 30).values
f = lambda m: M4.wls(l[m], y[m], w[m]); est = f(s); B = np.array([f(np.setdiff1d(np.flatnonzero(s), i, assume_unique=True)) for i in np.array_split(np.flatnonzero(s), 100)]); se = np.sqrt(99/100*((B-B.mean(0))**2).sum(0))
R['bivariate'] = dict(n=int(s.sum()), intercept=est[0], intercept_se=se[0], slope=est[1], slope_se=se[1], shared_cases_upper=float((est[0]+1.96*se[0])*np.sqrt(4442*421)))
json.dump(R, open(f'{O}/ldsc_before_after.json','w'), indent=1, default=float); print(json.dumps(R, indent=1, default=float))
