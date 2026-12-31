"""Exact EUR (n=503) / EAS (n=504) genotype r2 for pairs whose reported variant is absent from the local panel, from Ensembl REST 1000G phase 3 genotypes. Rewrites ref/ensembl_r2_cache.json: pair -> [r2_EUR, r2_EAS] (null = monomorphic or not genotyped)."""
import json, urllib.request, time, numpy as np, pandas as pd, sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from config import *
F = f'{RES}/ref/ensembl_r2_cache.json'; D = json.load(open(F)); ids = sorted({x for k in D for x in k.split('|')}); fam = {p: pd.read_csv(f'{SW}/1kg.v3/{p}.fam', sep=r'\s+', header=None)[1].tolist() for p in ('EUR', 'EAS')}
def get(s):
    for i in range(6):
        try: d = json.load(urllib.request.urlopen(f'https://rest.ensembl.org/variation/human/{s}?content-type=application/json;genotypes=1', timeout=100)); break
        except Exception as e: err = e; time.sleep(3 * (i + 1))
    else: print(s, 'failed', err); return s, None
    return s, {g['sample'].split(':')[-1]: g['genotype'].replace('/', '|').split('|') for g in d.get('genotypes', []) if 'phase_3' in g['sample']}
with ThreadPoolExecutor(4) as ex: G = dict(ex.map(get, ids))
dos = {}
for s, g in G.items():
    if not g: print(s, 'no genotypes'); continue
    n = Counter(a for v in g.values() for a in v); ref = n.most_common(1)[0][0]
    for p in fam: dos[s, p] = np.array([np.nan if x not in g else sum(a != ref for a in g[x]) for x in fam[p]], float)
    print(s, len(g), dict(n), {p: round(np.nanmean(dos[s, p]) / 2, 4) for p in fam})
def r2(a, b, p):
    if (a, p) not in dos or (b, p) not in dos: return None
    x, y = dos[a, p], dos[b, p]; ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]; return None if len(x) < 100 or x.std() == 0 or y.std() == 0 else round(float(np.corrcoef(x, y)[0, 1]**2), 6)
for k in D: D[k] = [r2(*k.split('|'), 'EUR'), r2(*k.split('|'), 'EAS')]; print(k, D[k])
r = dos.get(('rs78456138', 'EUR')); json.dump(D, open(F, 'w'), indent=0)
