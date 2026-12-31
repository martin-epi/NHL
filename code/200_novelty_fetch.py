"""public re-check of the 12 second-tier loci. GWAS Catalog REST v2 by trait term (`catalog`), PubMed by gene + disease words (`pubmed`). Writes loci/novelty_review/catalog_hits.tsv, pubmed_hits.tsv"""
import sys, json, re, time, urllib.parse, urllib.request, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from config import *
O = f'{RES}/loci/novelty_review'
def g(u):
    for i in range(4):
        try: return json.load(urllib.request.urlopen(u, timeout=40))
        except Exception as e: err = e; time.sleep(1.5 * (i + 1))
    return dict(error=repr(err))
L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t'); L = L[L.tier.isin(list('BCDEF'))]; 
# (gene-by-gene queries time out on the server, so the lymphoid trait terms are fetched afresh, any P the Catalog holds, and filtered by position here; no coordinates leave the machine)
T = ["lymphoma", "lymphoid neoplasm", "neoplasm of mature B-cells", "B-cell neoplasm", "T-cell neoplasm", "follicular lymphoma", "diffuse large B-cell lymphoma", "monoclonal gammopathy", "Waldenstrom macroglobulinemia", "B-cell chronic lymphocytic leukemia", "marginal zone lymphoma", "marginal zone B-cell lymphoma", "nodal marginal zone lymphoma", "MALT lymphoma", "mantle cell lymphoma", "lymphoplasmacytic lymphoma", "non-Hodgkin lymphoma", "B-cell non-Hodgkin lymphoma", "T-cell non-Hodgkin lymphoma", "mature T-cell and NK-cell non-Hodgkin lymphoma", "peripheral T-cell lymphoma", "extranodal nasal NK/T cell lymphoma", "NK/T cell lymphoma", "cutaneous T-cell lymphoma", "mycosis fungoides", "Burkitts lymphoma", "central nervous system non-hodgkin lymphoma", "Hodgkins lymphoma", "chronic lymphocytic leukemia/small lymphocytic lymphoma", "lymphoid leukemia", "lymphatic system disease", "hematologic cancer", "hematopoietic and lymphoid cell neoplasm"]
def one(t):
    pg, R = 0, []
    while True:
        d = g(f'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?size=200&page={pg}&show_child_traits=true&efo_trait={urllib.parse.quote(t)}')
        if 'error' in d: return t, R, d['error']
        R += d.get('_embedded', {}).get('associations', []); pg += 1
        if pg >= d['page']['totalPages']: return t, R, ''
S = {}; err = []
if 'catalog' in sys.argv:
    with ThreadPoolExecutor(10) as ex:
        for t, R, e in ex.map(one, T):
            print(t, len(R), e, flush=True); S.update({a['association_id']: a for a in R}); err += [t] if e else []
    X = []
    for a in S.values():
        for l in a.get('locations') or []:
            c, p = (l.split(':') + ['0'])[:2]
            for r in L.itertuples():
                if c == str(r.chr) and p.isdigit() and abs(int(p) - r.pos38) <= 5e5: X.append(dict(lead=r.rsid, nearest_gene=r.nearest_gene, tier=r.tier, loc=l, dist_kb=round((int(p) - r.pos38) / 1e3), rsid=';'.join(s['rs_id'] for s in a.get('snp_allele', [])), p=a['p_value'], efo='; '.join(x['efo_trait'] for x in a['efo_traits']), reported='; '.join(map(str, a.get('reported_trait') or [])), note=a.get('pvalue_description'), pmid=a.get('pubmed_id'), author=a.get('first_author'), accession=a['accession_id']))
    X = pd.DataFrame(X).sort_values(['lead', 'p']); X.to_csv(f'{O}/catalog_hits.tsv', sep='\t', index=False); print('associations', len(S), 'in regions', len(X), 'failed terms', err)
    raise SystemExit
Q = {}
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'; P = []; GN = {'rs2234161': 'TNFRSF14 OR HVEM', 'rs34517439': 'DNAJB4 OR GIPC2 OR FUBP1', 'rs78456138': 'IFIH1', 'rs10804111': 'CASP8', 'rs4698932': 'TET2', 'rs4975538': 'TERT', 'rs3740286': 'FAS OR ACTA2', 'rs2640564': 'RPS26 OR ERBB3 OR IKZF4', 'rs653178': 'ATXN2 OR SH2B3 OR ALDH2', 'rs34972832': 'CLEC16A OR CIITA', 'rs40836': 'IL27 OR 16p11.2', 'rs72994964': 'CD70', 'rs56278785': 'NRROS OR PIGX OR 3q29', 'rs66867810': 'CCND3', 'rs9668139': 'LTBR OR TNFRSF1A'}
for s, q in GN.items():
    t = f'({" OR ".join(x + "[tiab]" for x in q.split(" OR "))}) AND (lymphoma[tiab] OR lymphomas[tiab]) AND (genome-wide association[tiab] OR GWAS[tiab] OR susceptibility[tiab] OR "genetic predisposition"[tiab]) AND (risk[tiab] OR loci[tiab] OR locus[tiab] OR variant*[tiab])'
    d = g(E + 'esearch.fcgi?db=pubmed&retmode=json&retmax=60&term=' + urllib.parse.quote(t)); ids = d.get('esearchresult', {}).get('idlist', []); time.sleep(.4)
    if ids:
        z = g(E + 'esummary.fcgi?db=pubmed&retmode=json&id=' + ','.join(ids)).get('result', {}); time.sleep(.4)
        for i in ids: P.append(dict(lead=s, query=q, pmid=i, year=z.get(i, {}).get('pubdate', '')[:4], journal=z.get(i, {}).get('source'), title=z.get(i, {}).get('title')))
    else: P.append(dict(lead=s, query=q, title=d.get('error', 'no hit')))
P = pd.DataFrame(P); P.to_csv(f'{O}/pubmed_hits.tsv', sep='\t', index=False); print(P.groupby('lead').size())
