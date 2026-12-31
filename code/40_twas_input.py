"""FUSION sumstats (SNP A1 A2 Z N): NHL_EUR, its 4 leave-one-cohort-out metas and 5 subtypes; restricted to LDREF rsIDs, biallelic SNVs, MAF>0.01. Effect allele A1=b."""
import duckdb, pandas as pd, numpy as np, os, glob
from config import *
O = f'{RES}/interim/twas'; os.makedirs(O, exist_ok=True); con = duckdb.connect(); con.execute('set threads=6'); con.execute('set enable_progress_bar=false')
L = pd.concat([pd.read_csv(f, sep=r'\s+', header=None, names=['c19', 'SNP', 'cm', 'p19', 'L1', 'L2']) for f in glob.glob(f'{SW}/LDREF/1000G.EUR.*.bim')]); print('LDREF', len(L), L.SNP.duplicated().sum())
J = ['NHL_EUR'] + ['EURLOO_' + s for s in META['NHL_EUR']]; W = f'{RES}/meta/NHL_ALL_wide.parquet'
d = con.execute(f"select w.rsid SNP,chr,pos,b A1,a A2,af_NHL_EUR af," + ','.join(f'beta_{j}/se_{j} z_{j}' for j in J) + f",ncase_NHL_EUR nca,beta_NHL_EUR beta,se_NHL_EUR se,nlp_NHL_EUR nlp from '{W}' w semi join L on w.rsid=L.SNP where isfinite(beta_NHL_EUR) and length(a)=1 and length(b)=1 and af_NHL_EUR>0.01 and af_NHL_EUR<0.99 and iref=''").df()
print('meta rows', len(d), 'dup rsid', d.SNP.duplicated(keep=False).sum()); d = d.drop_duplicates('SNP', keep=False)
neff = lambda l: sum(4 / (1 / F[f][3] + 1 / F[f][4]) for f in l); N = {'NHL_EUR': neff(META['NHL_EUR'])} | {'EURLOO_' + s: neff([x for x in META['NHL_EUR'] if x != s]) for s in META['NHL_EUR']}; print({k: round(v) for k, v in N.items()})
m = d.merge(L, on='SNP'); comp = dict(zip('ACGT', 'TGCA')); ok = [({a, b} == {x, y}) or ({comp[a], comp[b]} == {x, y}) for a, b, x, y in zip(m.A1, m.A2, m.L1, m.L2)]; print('allele mismatch with LDREF', len(m) - sum(ok), 'chr mismatch', (m.chr != m.c19).sum(), 'LDREF covered', len(m) / len(L))
for j in J: x = d[np.isfinite(d['z_' + j].astype(float))]; x = x.assign(Z=x['z_' + j], N=round(N[j])); x[['SNP', 'A1', 'A2', 'Z', 'N']].to_csv(f'{O}/{j}.sumstats', sep='\t', index=False, float_format='%.6g'); print(j, len(x))
d.to_parquet(f'{O}/gwas_ldref.parquet')
for t, f in (('FL', 'FL_PUB'), ('DLBCL', 'DLBCL_PUB'), ('CLL', 'CLL_PUB'), ('MZL', 'MZL_PUB'), ('LPLWM', 'LPLWM_PUB')):
    x = con.execute(f"select rsid SNP,b A1,a A2,beta_{t}/se_{t} Z from '{RES}/interim/subtypes_wide.parquet' w semi join L on w.rsid=L.SNP where isfinite(beta_{t}) and length(a)=1 and length(b)=1 and least(af,1-af)>0.01").df().drop_duplicates('SNP', keep=False); x['N'] = round(neff([f])); x.to_csv(f'{O}/{t}.sumstats', sep='\t', index=False, float_format='%.6g'); print(t, len(x), x.N.iloc[0], 'lambda', round(np.median(x.Z**2) / .4549, 3))
