import duckdb, pandas as pd, numpy as np, os, glob
from config import *
O = f'{U}/interim/twas'; os.makedirs(O, exist_ok=True); con = duckdb.connect(); con.execute('set threads=6'); con.execute('set enable_progress_bar=false')
L = pd.concat([pd.read_csv(f, sep=r'\s+', header=None, names=['c19', 'SNP', 'cm', 'p19', 'L1', 'L2']) for f in glob.glob(f'{SW}/LDREF/1000G.EUR.*.bim')]); print('LDREF', len(L), L.SNP.duplicated().sum())
neff = lambda l: NEFF47[l[0]]
for t, f in (('FL', 'FL_U47'), ('CLL', 'CLL_U47')):
    x = con.execute(f"select rsid SNP,b A1,a A2,beta_{t}/se_{t} Z from '{U}/interim/subtypes_wide.parquet' w semi join L on w.rsid=L.SNP where isfinite(beta_{t}) and length(a)=1 and length(b)=1 and least(af,1-af)>0.01").df().drop_duplicates('SNP', keep=False); x['N'] = round(neff([f])); x.to_csv(f'{O}/{t}.sumstats', sep='\t', index=False, float_format='%.6g'); print(t, len(x), x.N.iloc[0], 'lambda', round(np.median(x.Z**2) / .4549, 3))
