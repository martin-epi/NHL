"""Variant-level annotation table and per-locus summary (rules 41-43)."""
import pandas as pd, numpy as np, json, gzip, re
from config import *
A = f'{RES}/interim/annot'; T = pd.read_csv(f'{A}/varset.tsv', sep='\t'); J = {k: json.load(open(f'{A}/{k}.json')) for k in ('vep', 'cadd', 'regulome', 'gwas', 'hmm')}
SEV = ['transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant', 'stop_gained', 'frameshift_variant', 'stop_lost', 'start_lost', 'inframe_insertion', 'inframe_deletion', 'missense_variant', 'protein_altering_variant']
def vep(r):
    y = J['vep'].get(r.rsid if isinstance(r.rsid, str) else f'{r.chr}:{r.pos}:{r.a}:{r.b}')
    if not y: return pd.Series(dict(vep_consequence=None, vep_genes=None, protein_altering=None, canonical_altering=None, SIFT=None, PolyPhen=None))
    al = {r.a, r.b} | ({(r.a if len(r.a) > len(r.b) else r.b)[1:] or '-', '-'} if len(r.a) != len(r.b) else set()); q = [t for t in y.get('transcript_consequences', []) if t.get('variant_allele') in al]
    g = sorted({t['gene_symbol'] for t in q if t.get('gene_symbol') and not set(t['consequence_terms']) <= {'upstream_gene_variant', 'downstream_gene_variant'}}); pa = {}; ca = set(); si, po = set(), set()
    for t in q:
        c = set(t['consequence_terms']) & set(SEV)
        if c:
            s = f"{t.get('gene_symbol')}:{'&'.join(sorted(c))}" + (f":{t['amino_acids'].replace('/', str(t.get('protein_start')))}" if '/' in t.get('amino_acids', '') else ''); can = bool(t.get('canonical') or t.get('mane_select')); pa[s] = pa.get(s, False) or can
            if can:
                ca.add(s)
                if 'sift_prediction' in t: si.add(f"{t['gene_symbol']}:{t['sift_prediction']}({t['sift_score']})")
                if 'polyphen_prediction' in t: po.add(f"{t['gene_symbol']}:{t['polyphen_prediction']}({t['polyphen_score']})")
    return pd.Series(dict(vep_consequence=y.get('most_severe_consequence'), vep_genes=';'.join(g) or None, protein_altering=';'.join(sorted(pa)) or None, canonical_altering=';'.join(sorted(ca)) or None, SIFT=';'.join(sorted(si)) or None, PolyPhen=';'.join(sorted(po)) or None))
T = pd.concat([T, T.apply(vep, axis=1)], axis=1); T['rsid'] = T.rsid.fillna(T.rsid_position.str.split(';').str[0].replace('', np.nan))
def cadd(r):
    if len(r.a) != 1 or len(r.b) != 1: return np.nan
    z = J['cadd'].get(f'{r.chr}:{r.pos}'); return next((float(q['PHRED']) for q in z if isinstance(q, dict) and {q['Ref'], q['Alt']} == {r.a, r.b}), np.nan) if isinstance(z, list) else np.nan
T['CADD_PHRED'] = T.apply(cadd, axis=1); T['CADD_12.37'] = np.where(T.CADD_PHRED.isna(), None, T.CADD_PHRED >= 12.37)
def rdb(r):
    z = J['regulome'].get(f'chr{r.chr}:{r.pos - 1}-{r.pos}'); return next((v.get('regulome_score', {}).get('ranking') for v in (z or {}).get('variants', []) if v['start'] == r.pos - 1 and {v['ref'], v['alt']} == {r.a, r.b}), None) or next((v.get('regulome_score', {}).get('ranking') for v in (z or {}).get('variants', []) if v['start'] == r.pos - 1), None)
T['RegulomeDB'] = T.apply(rdb, axis=1)
RM = '/path/to/roadmap'; EP = dict(E032='原代B', E034='T', E039='naive_Th', E043='Th', E062='PBMC', E029='单核')
for e, n in EP.items():
    d = pd.read_csv(f'{RM}/{e}_15_coreMarks_dense.bed.gz', sep='\t', header=None, skiprows=1, usecols=[0, 1, 2, 3]); G = {c: g.sort_values(1).values for c, g in d.groupby(0)}
    def st(c, p):
        if not p > 0: return None
        g = G[f'chr{c}']; k = np.searchsorted(g[:, 1].astype(int), p, 'left') - 1; return g[k, 3] if k >= 0 and g[k, 1] < p <= g[k, 2] else None
    T[f'HMM_{e}_{n}'] = [st(c, p) for c, p in zip(T.chr, T.pos37)]
H = {}
for k, v in J['hmm'].items(): H.setdefault(int(k.split(':')[0]), []).extend(v)
T['HMM_GM12878_LCL'] = [next((n for s, e, n in H.get(c, []) if s < p <= e), None) for c, p in zip(T.chr, T.pos37)]
act = lambda s: bool(s) and bool(re.match(r'^(1|2|3|6|7|10|11|12)_', s)); act2 = lambda s: bool(s) and bool(re.match(r'^(1|2|4|5|6|7)_', s))
T['HMM_active_B'] = T['HMM_E032_原代B'].map(act); T['HMM_active_LCL'] = T.HMM_GM12878_LCL.map(act2); T['HMM_active_T_mono'] = T[[c for c in T if c.startswith('HMM_E0') and 'E032' not in c and 'E062' not in c]].map(act).any(axis=1)
T = T.sort_values(['chr', 'pos']); T.to_csv(f'{RES}/annotation/variant_annotation.tsv', sep='\t', index=False)
print(len(T), 'missing VEP', T.vep_consequence.isna().sum(), 'CADD', T.CADD_PHRED.isna().sum(), '(non-SNV', ((T.a.str.len() > 1) | (T.b.str.len() > 1)).sum(), ') RDB', T.RegulomeDB.isna().sum(), 'HMM', T['HMM_E032_原代B'].isna().sum(), T.HMM_GM12878_LCL.isna().sum()); print(T.vep_consequence.value_counts().to_string()); print(T.RegulomeDB.value_counts().to_string()); print(T['HMM_E032_原代B'].value_counts().to_string()); print(T.HMM_GM12878_LCL.value_counts().to_string())
print(T[T.protein_altering.notna()][['locus', 'rsid', 'r2_max', 'abf_pip', 'cs95', 'protein_altering', 'canonical_altering', 'SIFT', 'PolyPhen', 'CADD_PHRED', 'RegulomeDB']].to_string())
# GWAS Catalog
IM = r'arthritis|lupus|sclerosis|crohn|colitis|inflammatory bowel|celiac|coeliac|psoria|type 1 diabetes|autoimmun|thyroid|graves|hashimoto|sjogren|sjögren|vitiligo|alopecia|cholangitis|biliary|asthma|allerg|eczema|atopic|hay fever|rhinitis|ankylos|myasthenia|igg4|vasculitis|kawasaki|beh[cç]et|sarcoid|urticaria|addison'
BL = r'cell count|leukocyte|lymphocyte|monocyte|neutrophil|eosinophil|basophil|platelet|erythrocyte|red blood|hemoglobin|haemoglobin|hematocrit|corpuscular|reticulocyte|white blood|cd4|cd8|b cell|t cell|immunoglobulin|igg|iga |igm'; LY = r'lymphoma|leukemia|leukaemia|myeloma|gammopathy|lymphoprolif|waldenstr|lymphocytosis|hodgkin'
R = []
for r in T[T.proxy08].itertuples():
    for y in J['gwas'].get(r.rsid, []) if isinstance(r.rsid, str) else []:
        if y['p'] is None or y['p'] >= 5e-8: continue
        s = '; '.join((y['t'] if isinstance(y['t'], list) else [str(y['t'])]) + [str(e[1]) for e in y['e']]).lower(); k = '淋巴系肿瘤' if re.search(LY, s) else '自身免疫/过敏' if re.search(IM, s) else '血细胞/免疫指标' if re.search(BL, s) else '其他'
        R.append(dict(locus=r.locus, master=r.master, rsid=r.rsid, r2=r.r2_max, cs95=r.cs95, category=k, reported_trait='; '.join(y['t']) if isinstance(y['t'], list) else y['t'], efo='; '.join(str(e[1]) for e in y['e']), p=y['p'], risk_allele=';'.join(y['al'] or []) if isinstance(y['al'], list) else y['al'], beta=y['beta'], accession=y['acc'], pmid=y['pm'], author=y['au']))
R = pd.DataFrame(R).sort_values(['locus', 'category', 'p']); R.to_csv(f'{RES}/annotation/gwas_catalog_r2_08.tsv', sep='\t', index=False); print(len(R), R.locus.nunique()); print(R.groupby('category').agg(n=('p', 'size'), loci=('locus', 'nunique')))
for l, g in R.groupby('locus'): print(l, '|', ' || '.join(f"{c}: " + '; '.join(q.sort_values('p').drop_duplicates('efo').efo.head(6)) for c, q in g[g.category != '其他'].groupby('category'))[:420])
