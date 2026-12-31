"""Subtype TWAS (exploratory): Bonferroni within subtype over 3 tissues; MHC flagged; overlap with NHL Bonferroni pairs."""
import pandas as pd, numpy as np, importlib.util, os, duckdb
from config import *
from scipy.stats import false_discovery_control as bh
s_ = importlib.util.spec_from_file_location('c43', '43_twas_collect.py'); C = importlib.util.module_from_spec(s_); s_.loader.exec_module(C); m = C.sym(); I = f'{RES}/interim/twas'
S = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_significant.tsv', sep='\t'); nh = set(zip(S.ID, S.tissue)); N = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False).set_index(['ID', 'tissue'])[['TWAS.Z', 'TWAS.P']]; N = N[~N.index.duplicated()]; o, H = [], []
for d in ('FL', 'DLBCL', 'CLL', 'MZL', 'LPLWM'):
    n = sum(os.path.exists(f'{I}/{d}/{t}.{c}.dat') for t in C.PT for c in range(1, 23)); 
    if n < 66: print(d, 'incomplete', n); continue
    x = C.load(d, C.PT); x['gene'] = x.ID.str.split('.').str[0].map(m).fillna(x.ID); k = x['TWAS.P'].notna(); thr = .05 / k.sum(); x['bonf'] = x['TWAS.P'] < thr; x['FDR'] = np.nan; x.loc[k, 'FDR'] = bh(x.loc[k, 'TWAS.P']); x['subtype'] = d
    b = x[x.bonf]; o.append(dict(subtype=d, tested=int(k.sum()), threshold=thr, lambda_gc=round(np.nanmedian(x['TWAS.Z']**2) / .4549, 3), bonf_nonMHC=int((~b.MHC).sum()), bonf_MHC=int(b.MHC.sum()), fdr_nonMHC=int(((x.FDR < .05) & ~x.MHC).sum()))); H.append(b[~b.MHC]); x.to_csv(f'{RES}/twas/twas_{d}_all.tsv.gz', sep='\t', index=False)
O = pd.DataFrame(o); O.to_csv(f'{RES}/twas/subtype_summary.tsv', sep='\t', index=False); print(O.to_string()); H = pd.concat(H); H = H.join(N.rename(columns={'TWAS.Z': 'NHL_Z', 'TWAS.P': 'NHL_P'}), on=['ID', 'tissue']); H['NHL_bonf'] = [z in nh for z in zip(H.ID, H.tissue)]
con = duckdb.connect(); L = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); H['NHL_locus'] = [next((q.region.split('_')[0] for q in L.itertuples() if q.chr == r.CHR and q.start - 5e5 <= r.P0 <= q.end + 5e5), None) for r in H.itertuples()]
H.to_csv(f'{RES}/twas/subtype_significant.tsv', sep='\t', index=False); print(H.sort_values(['subtype', 'CHR', 'P0'])[['subtype', 'tissue', 'gene', 'CHR', 'P0', 'TWAS.Z', 'TWAS.P', 'MODELCV.R2', 'COLOC.PP3', 'COLOC.PP4', 'NHL_Z', 'NHL_P', 'NHL_bonf', 'NHL_locus']].to_string())
