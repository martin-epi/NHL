"""Fill gaps left by 72_api.py: CADD positions with an empty reply (single-variant and range endpoints) and RegulomeDB positions without a score in the summary endpoint (search endpoint)."""
import json, sys, urllib.request, time
from concurrent.futures import ThreadPoolExecutor
from config import *
k = sys.argv[1]; f = f'{RES}/interim/annot/{k}.json'; J = json.load(open(f)); t0 = time.time()
def get(u):
    for t in range(3):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'Accept': 'application/json', 'User-Agent': 'python-urllib'}), timeout=60))
        except Exception: time.sleep(2)
if k == 'cadd':
    K = [x for x, v in J.items() if not v]
    def go(x):
        c, p = x.split(':'); z = get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{c}:{p}')
        if not z:
            y = get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{c}:{int(p)}-{int(p) + 1}'); z = [dict(zip(y[0], r)) for r in y[1:] if r[1] == p] if y else None
        return x, z
else:
    K = [x for x, v in J.items() if not any('regulome_score' in y for y in v.get('variants', []))]
    def go(x):
        z = get(f'https://api.regulomedb.org/search/?genome=GRCh38&regions={x}'); s = (z or {}).get('regulome_score'); v = J[x]
        if s:
            for y in v.get('variants', []): y['regulome_score'] = {'ranking': s.get('ranking'), 'probability': s.get('probability')}
        return x, v
n = 0
with ThreadPoolExecutor(5) as e:
    for x, z in e.map(lambda x: go(x) if time.time() - t0 < 100 else (x, None), K):
        if z: J[x] = z; n += 1
json.dump(J, open(f, 'w')); print(k, 'gaps', len(K), 'filled/returned', n, round(time.time() - t0))
