"""Lead-variant sensitivity: cohort SEs inflated by sqrt(max(1, LDSC intercept)) (lambdaGC for AFR), then re-meta. Adds P_GCadj to locus tables."""
import json, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
def infl(s):
    l = json.load(open(f'{RES}/qc/ldsc_{s}.json')); return max(1, l.get('ldsc_intercept') or json.load(open(f'{RES}/qc/{s}.json'))['lambda_GC_p'])
for t in ('NHL_ALL', 'NHL_EUR'):
    p = f'{RES}/loci/{t}_loci_w500.tsv'; d = pd.read_csv(p, sep='\t'); S = META[t]; g = np.array([infl(s) for s in S]); print(dict(zip(S, g.round(3))))
    B = d[[f'beta_{s}' for s in S]].to_numpy(); W = 1 / (d[[f'se_{s}' for s in S]].to_numpy()**2 * g); z = np.nansum(W * B, 1) / np.sqrt(np.nansum(W, 1)); d['P_GCadj'] = 2 * norm.sf(abs(z))
    d.to_csv(p, sep='\t', index=False, float_format='%.6g'); print(d.loc[d.P_GCadj > 5e-8, ['locus', 'nearest_gene', 'P', 'P_GCadj', 'known_class']].to_string())
