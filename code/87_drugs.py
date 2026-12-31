"""Existing drugs for genes with stronger evidence (rule 48). Local DGIdb and Drug Repurposing Hub 2020-03-24. Supplementary only."""
import pandas as pd
from config import *
S = {'TNFRSF14': ('eQTL 共定位（3 套 LCL）', '表达↓ 风险↑'), 'FUBP1': ('eQTL 共定位（OneK1K B、T、NK）', '表达↓ 风险↑'), 'CASP8': ('eQTL 共定位', '表达↓ 风险↑'), 'FAS': ('eQTL 共定位（全血）', '表达↑ 风险↑'), 'CXCR5': ('eQTL 共定位（CEDAR B）', '表达↑ 风险↑'), 'LTBR': ('eQTL 共定位（3 套 LCL）', '表达↑ 风险↑'), 'IKZF4': ('eQTL 共定位（TwinsUK LCL）', '表达↑ 风险↑'), 'SUOX': ('eQTL 共定位', '表达↑ 风险↑'), 'CD70': ('eQTL 共定位（LCL、全血）', '表达↓ 风险↑'), 'PRF1': ('可信集错义变异 A91V（高可信位点）', '功能减弱等位，见变异表'), 'IFIH1': ('可信集错义变异 I923V（高可信位点，PIP=0.35）', '见变异表'), 'SH2B3': ('可信集错义变异 W262R', '方向未定')}
D = pd.read_csv(f'{SW}/drug/dgidb_interactions.tsv', sep='\t', low_memory=False, keep_default_na=False); H = pd.read_csv(f'{SW}/drug/repurposing_drugs_20200324.txt', sep='\t', comment='!', encoding='latin1').fillna(''); H['t'] = H.target.str.split('|'); PH = {r.pert_iname.lower(): (r.clinical_phase, r.moa) for r in H.itertuples()}; R = []
for g, (ev, d) in S.items():
    x = D[D.gene_name == g]; h = H[H.t.map(lambda t: g in t)]; n = 0
    for nm, q in x.groupby('drug_name'):
        if nm in ('', 'NULL'): continue
        ty = ';'.join(sorted(set(q.interaction_type) - {'NULL', ''})); ph = PH.get(nm.lower(), ('', '')); ap = (q.approved == 'TRUE').any(); R.append(dict(gene=g, evidence=ev, genetic_direction=d, drug=nm, source='DGIdb:' + ','.join(sorted(set(q.interaction_source_db_name))), action=ty or '未注明', phase='Approved' if ap else ph[0] or '未注明', score=pd.to_numeric(q.interaction_score, errors='coerce').max(), directed=bool(ty))); n += 1
    for r in h.itertuples(): R.append(dict(gene=g, evidence=ev, genetic_direction=d, drug=r.pert_iname, source='Repurposing Hub', action=r.moa, phase=r.clinical_phase, score=None, directed=bool(r.moa))); n += 1
    if n == 0: R.append(dict(gene=g, evidence=ev, genetic_direction=d, drug='无记录', source='', action='', phase='', score=None, directed=False))
R = pd.DataFrame(R); R['suspect_mapping'] = R.gene.isin(['FAS', 'CD70', 'CXCR5']) & (R.source == 'DGIdb:GuideToPharmacology')      # somatostatin ligands (SSTR), thiazides (SLC12A3) and bisphosphonates (FDPS) assigned to the wrong gene in the local DGIdb file
R = R.sort_values(['gene', 'directed', 'score'], ascending=[True, False, False]); R.to_csv(f'{RES}/geneprio/drug_lookup.tsv', sep='\t', index=False); print(R.groupby('gene').agg(n=('drug', 'size'), directed=('directed', 'sum')).to_string()); print(R[R.directed | (R.drug == '无记录')].drop(columns=['evidence']).to_string())
