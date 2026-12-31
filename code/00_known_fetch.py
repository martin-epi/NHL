"""GWAS Catalog associations (P<5e-8, GRCh38) for lymphoma / lymphoid neoplasm traits via REST v2."""
import json, sys, time, urllib.request, urllib.parse
from config import RES
def g(u):
    for i in range(5):
        try: return json.load(urllib.request.urlopen(u, timeout=60))
        except Exception as e: err = e; time.sleep(2*(i+1))
    raise RuntimeError(u + repr(err))
from concurrent.futures import ThreadPoolExecutor
T = ["lymphoma", "lymphoid neoplasm", "neoplasm of mature B-cells", "follicular lymphoma", "diffuse large B-cell lymphoma",
 "monoclonal gammopathy", "Waldenstrom macroglobulinemia", "B-cell chronic lymphocytic leukemia", "plasma cell myeloma",
 "marginal zone lymphoma", "mantle cell lymphoma", "lymphoplasmacytic lymphoma", "non-Hodgkin lymphoma", "Hodgkin's lymphoma", "Hodgkins lymphoma",
 "Hodgkin lymphoma", "T-cell non-Hodgkin lymphoma", "peripheral T-cell lymphoma", "extranodal nasal NK/T cell lymphoma", "cutaneous T-cell lymphoma",
 "mycosis fungoides", "B-cell non-Hodgkin lymphoma", "marginal zone B-cell lymphoma", "lymphoid leukemia",
 "chronic lymphocytic leukemia/small lymphocytic lymphoma", "leukemia", "lymphatic system disease", "mature T-cell and NK-cell non-Hodgkin lymphoma",
 "Burkitts lymphoma", "central nervous system non-hodgkin lymphoma", "nodal marginal zone lymphoma", "MALT lymphoma", "NK/T cell lymphoma"]
def one(t):
    pg = 0; r = []
    while True:
        d = g('https://www.ebi.ac.uk/gwas/rest/api/v2/associations?size=200&page=%d&show_child_traits=true&efo_trait=%s' % (pg, urllib.parse.quote(t)))
        r += d.get('_embedded', {}).get('associations', [])
        if pg + 1 >= d['page']['totalPages']: return r
        pg += 1
seen = {}
with ThreadPoolExecutor(6) as ex:
    for t, r in zip(T, ex.map(one, T)):
        for a in r:
            if a.get('p_value') is not None and a['p_value'] < 5e-8: seen[a['association_id']] = a
        print(t, len(r), 'cum GWS', len(seen))
w = open(f'{RES}/ref/gwas_catalog_lymphoid.tsv', 'w', encoding='utf8'); w.write('efo\treported\trsid\tchr\tpos\tp\tpmid\tauthor\taccession\n')
for a in seen.values():
    rs = ';'.join(s['rs_id'] for s in a.get('snp_allele', []))
    for l in a.get('locations') or ['NA:NA']:
        c, p = (l.split(':') + ['NA'])[:2]
        w.write('\t'.join(map(str, [';'.join(e['efo_trait'] for e in a['efo_traits']), a.get('reported_trait', ''), rs, c, p, a['p_value'], a.get('pubmed_id', ''), a.get('first_author', ''), a['accession_id']])) + '\n')
