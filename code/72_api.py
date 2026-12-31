"""Public API annotation, one source per call, cached JSON in interim/annot. usage: 72_api.py vep|cadd|regulome|gwas|hmm   Only rsIDs or coordinates are sent."""
import sys, json, os, time, urllib.request, urllib.parse, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from config import *
k = sys.argv[1]; T = pd.read_csv(f'{RES}/interim/annot/varset.tsv', sep='\t'); f = f'{RES}/interim/annot/{k}.json'; J = json.load(open(f)) if os.path.exists(f) else {}; t0 = time.time()
rs = sorted({x for x in T.rsid.dropna() if str(x).startswith('rs') and ';' not in str(x)}); snv = T[(T.a.str.len() == 1) & (T.b.str.len() == 1)]
def get(u, data=None, n=5):
    for t in range(n):
        try:
            r = urllib.request.Request(u, data=data, headers={'Accept': 'application/json', 'Content-Type': 'application/json', 'User-Agent': 'python-urllib'}); return json.load(urllib.request.urlopen(r, timeout=60))
        except urllib.error.HTTPError as e:
            if e.code in (404, 400): return {'error': e.code}
            time.sleep(3 * (t + 1))
        except Exception: time.sleep(3 * (t + 1))
    return None
if k == 'vep':
    P = dict(canonical=1, sift='b', polyphen='b', protein=1, symbol=1, mane=1); U = 'https://rest.ensembl.org/vep/homo_sapiens/id?' + urllib.parse.urlencode(P); c = [x for x in rs if x not in J]; keys = [c[i:i + 100] for i in range(0, len(c), 100)]
    def go(b):
        z = get(U, json.dumps({'ids': b}).encode()); return {y['input']: y for y in z} if isinstance(z, list) else {}
    W = 4
elif k == 'cadd':
    keys = [x for x in sorted({f'{c}:{p}' for c, p in zip(snv.chr, snv.pos)}) if x not in J]; go = lambda x: (lambda z: {x: z} if z is not None else {})(get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{x}')); W = 5
elif k == 'regulome':
    keys = [x for x in sorted({f'chr{c}:{p - 1}-{p}' for c, p in zip(snv.chr, snv.pos)}) if x not in J]
    def go(x):
        z = get('https://api.regulomedb.org/summary/?' + urllib.parse.urlencode(dict(genome='GRCh38', regions=x))); return {x: z} if z is not None and 'error' not in z else {}
    W = 5
elif k == 'gwas':
    keys = [x for x in sorted(set(T[T.proxy08].rsid.dropna())) if str(x).startswith('rs') and ';' not in x and x not in J]
    def go(x):
        o = []; p = 0
        while True:
            z = get(f'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={x}&size=200&page={p}')
            if z is None: return {}
            a = z.get('_embedded', {}).get('associations', []); o += [dict(t=y.get('reported_trait'), e=[(q.get('efo_id'), q.get('efo_trait')) for q in y.get('efo_traits') or []], p=y.get('p_value'), acc=y.get('accession_id'), pm=y.get('pubmed_id'), au=y.get('first_author'), al=y.get('snp_effect_allele'), beta=y.get('beta'), or_=y.get('or_per_copy_num') or y.get('odds_ratio')) for y in a]; p += 1
            if p >= z.get('page', {}).get('totalPages', 1): return {x: o}
    W = 6
elif k == 'hmm':
    g = T.groupby('chr').pos37; keys = []
    for c, q in T.dropna(subset=['pos37']).groupby(['chr', 'locus']): keys.append((c[0], int(q.pos37.min()) - 1, int(q.pos37.max())))
    keys = [x for x in keys if f'{x[0]}:{x[1]}-{x[2]}' not in J]
    def go(x):
        z = get(f'https://api.genome.ucsc.edu/getData/track?genome=hg19;track=wgEncodeBroadHmmGm12878HMM;chrom=chr{x[0]};start={x[1]};end={x[2]}'); return {f'{x[0]}:{x[1]}-{x[2]}': [(y['chromStart'], y['chromEnd'], y['name']) for y in z['wgEncodeBroadHmmGm12878HMM']]} if z and 'wgEncodeBroadHmmGm12878HMM' in z else {}
    W = 2
with ThreadPoolExecutor(W) as e:
    for r in e.map(lambda x: go(x) if time.time() - t0 < 100 else {}, keys): J.update(r)
json.dump(J, open(f, 'w')); print(k, 'to do', len(keys), 'cached now', len(J), round(time.time() - t0), 's')
