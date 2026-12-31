"""Official eQTL Catalogue SuSiE credible sets of the 20 datasets: download (small files), log, and overlap with NHL credible sets / signals."""
import pandas as pd, os, hashlib, glob, urllib.request
from concurrent.futures import ThreadPoolExecutor
from config import *
E = f'{ROOT}/external/eQTL_Catalogue'; os.makedirs(f'{E}/credible_sets', exist_ok=True); T = pd.read_csv(f'{E}/tabix_ftp_paths.tsv', sep='\t').set_index('dataset_id')
Q = 'QTD000221 QTD000326 QTD000356 QTD000474 QTD000608 QTD000606 QTD000607 QTD000623 QTD000073 QTD000080 QTD000110 QTD000539 QTD000031 QTD000439 QTD000464 QTD000479 QTD000612 QTD000613 QTD000617 QTD000620'.split()
def g(q):
    u = T.ftp_cs_path[q].replace('ftp://', 'https://'); f = f'{E}/credible_sets/{q}.credible_sets.tsv.gz'
    if not os.path.exists(f):
        for i in range(5):
            try: x = urllib.request.urlopen(u, timeout=60); d = x.read(); assert len(d) == int(x.headers['Content-Length']); open(f, 'wb').write(d); break
            except Exception as e: print(q, e)
    return dict(dataset=q, study=T.study_label[q], group=T.sample_group[q], url=u, bytes=os.path.getsize(f), md5=hashlib.md5(open(f, 'rb').read()).hexdigest())
with ThreadPoolExecutor(5) as ex: L = pd.DataFrame(ex.map(g, Q))
L.to_csv(f'{E}/credible_sets_download_log.tsv', sep='\t', index=False); print(len(L), round(L.bytes.sum() / 1e6, 1), 'MB')
V = pd.read_csv(f'{RES}/finemap/credible_sets.tsv', sep='\t'); V['variant'] = ['chr%s_%s_' % z for z in zip(V.chr, V.pos_GRCh38)]; m = {r.ens: r.sym for r in pd.read_csv(f'{RES}/ref/ens2sym.tsv', sep='\t', names=['ens', 'sym'], header=0).itertuples()}; o = []
for q in Q:
    c = pd.read_csv(f'{E}/credible_sets/{q}.credible_sets.tsv.gz', sep='\t'); p = c.variant.str.extract(r'^(chr\w+_\d+_)(\w+)_(\w+)$'); c['k'] = p[0]; c['al'] = [''.join(sorted((str(x), str(y)))) for x, y in zip(p[1], p[2])]; x = V.assign(al=[''.join(sorted((a, b))) for a, b in zip(V.other_allele, V.effect_allele)]).merge(c, left_on=['variant', 'al'], right_on=['k', 'al'], suffixes=('', '_e')); x['dataset'] = q; o.append(x)
x = pd.concat(o); x['gene'] = x.gene_id.map(m).fillna(x.gene_id); x['study'] = x.dataset.map(T.study_label + ' ' + T.sample_group); x['alt'] = x.variant_e.str.split('_').str[3]; x['higher_expr_raises_risk'] = ((x.beta * x.beta_e * (x.alt == x.effect_allele).map({True: 1, False: -1})) > 0)
x = x[['set', 'locus', 'rsid', 'abf_pip', 'cs95', 'susie_cs', 'dataset', 'study', 'gene', 'gene_id', 'cs_id', 'cs_size', 'pip', 'pvalue', 'higher_expr_raises_risk']].drop_duplicates(); x.to_csv(f'{RES}/annotation/eqtl_cs_overlap.tsv', sep='\t', index=False)
y = x[x.cs95 | (x.susie_cs > 0)]; s = y.groupby(['locus', 'susie_cs', 'gene'], dropna=False).agg(datasets=('dataset', 'nunique'), gwas_pip=('abf_pip', 'sum'), max_eqtl_pip=('pip', 'max'), min_cs=('cs_size', 'min'), up=('higher_expr_raises_risk', 'mean')).reset_index(); print(s.to_string())
