"""Druggability tiers of the candidate genes at the 30 non-MHC loci (rule 163).
Output: druggable_pilot/candidate_genes.tsv, druggable_tier_by_locus.tsv, druggable_tier_summary.tsv"""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from config import *

OUT = f'{RES}/druggable_pilot'
TTD = f'{RES}/external/ttd_10.1.01'
L = pd.read_csv(f'{RES}/geneprio/gene_priority_submission.tsv', sep='\t', dtype=str).fillna('')
R = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t')
R['locus'] = R.chr.astype(str) + ':' + R.pos.astype(str)
reg2locus = dict(zip(R.region, R.locus))
loci = set(L.locus)

cand = []   # locus, gene, evidence

# (i) genome-wide significant TWAS genes, assigned to locus windows by position (+-500 kb, as in regions_loci)
TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_significant.tsv', sep='\t', low_memory=False)
TW = TW[(TW.bonf == True) & (TW.MHC == False)]
for r in TW.itertuples():
    hit = R[(R.chr == r.CHR) & (R.start <= r.P1) & (r.P0 <= R.end)]
    for h in hit.itertuples():
        if h.locus in loci:
            cand.append((h.locus, str(r.gene).upper(), 'TWAS'))

# (ii) genes supported by colocalisation (PP4>=0.8)
E = pd.read_csv(f'{RES}/twas/eqtl_coloc_hits_submission.tsv', sep='\t', low_memory=False)
E = E[E.PP4 >= 0.8]
for r in E.itertuples():
    lc = reg2locus.get(r.region)
    if lc in loci:
        cand.append((lc, str(r.gene).upper(), 'eQTL coloc'))
K = pd.read_csv(f'{RES}/twas/tenk10k_coloc_hits.tsv', sep='\t', low_memory=False)
K = K[K.PP4 >= 0.8]
for r in K.itertuples():
    lc = reg2locus.get(r.region)
    if lc in loci:
        cand.append((lc, str(r.gene).upper(), 'TenK10K coloc'))

# (iii) genes used in the ORA (main list + sensitivity list)
O = pd.read_csv(f'{RES}/geneprio/ora_gene_choice_submission.tsv', sep='\t', dtype=str).fillna('')
for r in O.itertuples():
    lc = str(r.locus)
    g = str(getattr(r, 'ORA所用基因', '')).strip().upper()
    if lc in loci and g and '区域' not in g:
        cand.append((lc, g, 'ORA 主名单'))
    for g2 in str(r.敏感性名单的基因).split(';'):
        g2 = g2.strip().upper()
        if lc in loci and g2:
            cand.append((lc, g2, 'ORA 敏感性名单'))

C = pd.DataFrame(cand, columns=['locus', 'gene', 'evidence']).drop_duplicates()
C = C[~C.gene.str.startswith('ENSG')]
C = C.groupby(['locus', 'gene']).evidence.apply(lambda s: '; '.join(sorted(set(s)))).reset_index()
C = C.merge(L[['locus', 'nearest_gene', '类别', 'lead_rsID']], on='locus', how='left')
print('候选基因 locus-gene 对', len(C), '去重基因', C.gene.nunique())
print(C.groupby('类别').agg(pairs=('gene', 'size'), genes=('gene', 'nunique')).to_string())

# ---------- druggability tiers ----------
Tt = pd.read_csv(f'{OUT}/ttd_targets.tsv', sep='\t').fillna('')
def genes(s):
    return [g.strip().upper() for g in re.split(r'[;,/]| and ', str(s)) if g.strip() and g.strip() != '.']
Tt['gl'] = Tt.GENENAME.map(genes)
te = Tt.explode('gl').dropna(subset=['gl'])
ttd_type = te.groupby('gl').TARGTYPE.apply(lambda s: ';'.join(sorted(set(s)))).to_dict()
succ = set(te.loc[te.TARGTYPE == 'Successful', 'gl']); clin = set(te.loc[te.TARGTYPE == 'Clinical trial', 'gl'])
res = set(te.loc[te.TARGTYPE.isin(['Literature-reported', 'Patented-recorded', 'Preclinical', 'Discontinued']), 'gl'])

G = pd.read_csv(f'{SW}/drug/dgidb_interactions.tsv', sep='\t', low_memory=False, keep_default_na=False)
G['gene_name'] = G.gene_name.str.upper()
dgi_appr = set(G.loc[G.approved.astype(str).str.upper() == 'TRUE', 'gene_name'])
dgi_any = set(G.gene_name) - {'', 'NULL'}
dgi_neo = set(G.loc[G.anti_neoplastic.astype(str).str.upper() == 'TRUE', 'gene_name'])
dgi_imm = set(G.loc[G.immunotherapy.astype(str).str.upper() == 'TRUE', 'gene_name'])

H = pd.read_csv(f'{SW}/drug/repurposing_drugs_20200324.txt', sep='\t', comment='!', encoding='latin1').fillna('')
H['tl'] = H.target.map(lambda s: [x.strip().upper() for x in str(s).split('|') if x.strip()])
He = H.explode('tl').dropna(subset=['tl'])
rh_launch = set(He.loc[He.clinical_phase == 'Launched', 'tl'])
rh_clin = set(He.loc[He.clinical_phase.str.startswith('Phase'), 'tl'])

def tier(g):
    if g in succ or g in dgi_appr or g in rh_launch: return 'D1 已上市药物靶点'
    if g in clin or g in rh_clin: return 'D2 临床期药物靶点'
    if g in res or g in dgi_any: return 'D3 研究或专利期靶点'
    return 'D4 无记录'
C['可成药层'] = C.gene.map(tier)
C['TTD_靶点类型'] = C.gene.map(lambda g: ttd_type.get(g, ''))
C['DGIdb_已批准药物'] = C.gene.isin(dgi_appr)
C['RepHub_已上市'] = C.gene.isin(rh_launch)
C['抗肿瘤药'] = C.gene.isin(dgi_neo)
C['免疫治疗药'] = C.gene.isin(dgi_imm)
C = C.sort_values(['可成药层', 'locus', 'gene'])
C.to_csv(f'{OUT}/druggable_tier_by_locus.tsv', sep='\t', index=False)

S = C.pivot_table(index='可成药层', columns='类别', values='gene', aggfunc=[lambda s: s.nunique(), 'size'])
S.columns = [f'{"基因数" if i==0 else "位点基因对"}_{c}' for i, c in enumerate([a for a in S.columns.get_level_values(1)])]
S = C.groupby(['可成药层', '类别']).agg(基因对=('gene', 'size'), 去重基因=('gene', 'nunique')).reset_index()
S.to_csv(f'{OUT}/druggable_tier_summary.tsv', sep='\t', index=False)
print(S.to_string())
print('\n各位点最高层：')
order = {'D1 已上市药物靶点': 0, 'D2 临床期药物靶点': 1, 'D3 研究或专利期靶点': 2, 'D4 无记录': 3}
best = C.assign(o=C.可成药层.map(order)).sort_values('o').groupby('locus').first().reset_index()
print(best.groupby(['类别', '可成药层']).size().to_string())
best[['locus', 'nearest_gene', '类别', 'gene', '可成药层']].to_csv(f'{OUT}/druggable_best_per_locus.tsv', sep='\t', index=False)
C.to_csv(f'{OUT}/candidate_genes.tsv', sep='\t', index=False)
