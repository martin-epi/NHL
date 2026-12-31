"""Ancestry / trait label of every reported study used for known-locus calls (GWAS Catalog REST v2, public accession queries)."""
import json, urllib.request, pandas as pd, time
from concurrent.futures import ThreadPoolExecutor
from config import RES
k = pd.read_csv(f'{RES}/ref/gwas_catalog_lymphoid.tsv', sep='\t', dtype=str); q = pd.read_csv(f'{RES}/ref/known_paper.tsv', sep='\t', dtype=str)
def g(u):
    for i in range(4):
        try: return json.load(urllib.request.urlopen(u, timeout=60))
        except Exception as e: x = e; time.sleep(2)
    return {'error': repr(x)}
B = 'https://www.ebi.ac.uk/gwas/rest/api/v2/studies'
def row(d): return dict(accession=d.get('accession_id'), pmid=str(d.get('pubmed_id')), trait=d.get('disease_trait'), ancestry=' | '.join(d.get('discovery_ancestry') or []), rep=' | '.join(d.get('replication_ancestry') or []), sample=d.get('initial_sample_size'))
def acc(a): return [row(g(f'{B}/{a}'))]
def pm(p): return [row(s) for s in (g(f'{B}?pubmed_id={p}&size=200').get('_embedded') or {}).get('studies', [])]
with ThreadPoolExecutor(8) as e: R = [y for x in e.map(acc, sorted(k.accession.unique())) for y in x] + [y for x in e.map(pm, sorted(set(q.pmid) - set(k.pmid))) for y in x]
R = pd.DataFrame(R).drop_duplicates(); R.to_csv(f'{RES}/ref/known_studies.tsv', sep='\t', index=False); print(len(R), R.accession.isna().sum(), 'pmids in paper table without catalog study:', sorted(set(q.pmid) - set(R.pmid)))
