"""Merge ASSET subsets with per-subtype effects at NHL loci -> which subtypes drive each locus. asset/nhl_locus_drivers.tsv"""
import numpy as np, pandas as pd
from scipy.stats import norm
from config import *
T = ['FL', 'DLBCL', 'CLL', 'MZL', 'LPLWM', 'MCL', 'TNK']
a = pd.read_csv(f'{RES}/interim/asset_input.tsv.gz', sep='\t'); r = pd.read_csv(f'{RES}/asset/asset_loci_01.tsv', sep='\t'); d = a.merge(r, on='id'); thr = .05 / len(T)
B = d[[f'beta_{t}' for t in T]].to_numpy(); S = d[[f'se_{t}' for t in T]].to_numpy(); P = 2 * norm.sf(abs(B / S))
for i, t in enumerate(T): d[f'P_{t}'] = P[:, i]; d[f'OR_{t}'] = np.exp(B[:, i])
d['gws_subtypes'] = [';'.join(t for t, p in zip(T, x) if p < 5e-8) for x in P]; d['nominal_bonf_subtypes'] = [';'.join(t for t, p in zip(T, x) if p < thr) for x in P]
n = [len(x.split(';')) if x else 0 for x in d.nominal_bonf_subtypes]
W = 1 / S**2; m = np.nansum(W * B, 1) / np.nansum(W, 1); Q = np.nansum(W * (B - m[:, None])**2, 1); from scipy.stats import chi2; d['P_het_subtypes'] = chi2.sf(Q, np.isfinite(B).sum(1) - 1)
d['class'] = np.select([np.array(n) == 0, np.array(n) == 1], ['no subtype resolved', 'one subtype'], 'shared by >=2 subtypes')
d.drop(columns=[c for c in d if c.startswith(('beta_', 'se_')) and c != 'beta_1sided']).to_csv(f'{RES}/asset/nhl_locus_drivers.tsv', sep='\t', index=False, float_format='%.4g')
print(d[d.src == 'NHL_ALL'][['id', 'nearest_gene', 'nominal_bonf_subtypes', 'gws_subtypes', 'P_1sided', 'traits_1sided', 'P_2sided', 'traits_pos', 'traits_neg', 'P_het_subtypes', 'class']].to_string(index=False, float_format=lambda v: f'{v:.2g}')); print(d[d.src == 'NHL_ALL']['class'].value_counts())
