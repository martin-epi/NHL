"""Preparation of the drug-target sets from DGIdb, the Drug Repurposing Hub and TTD (rules 162-165).
Output in results/druggable_pilot/: ttd_targets.tsv, target_sets.tsv, lymphoid_targets.tsv."""
import os, sys, re, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from config import *

OUT = f'{RES}/druggable_pilot'
TTD = f'{RES}/external/ttd_10.1.01'
os.makedirs(OUT, exist_ok=True)

# ---------- TTD P1-01: target type, gene name, drugs and highest clinical phase ----------
rows, drug = [], []
with open(f'{TTD}/P1-01-TTD_target_download.txt', encoding='utf-8', errors='replace') as f:
    cur = {}
    for ln in f:
        p = ln.rstrip('\n').split('\t')
        if len(p) < 3 or not re.fullmatch(r'T\d{5}', p[0]):
            continue
        tid, k = p[0], p[1]
        if k in ('GENENAME', 'TARGTYPE', 'TARGNAME', 'UNIPROID'):
            cur.setdefault(tid, {})[k] = p[2]
        elif k == 'DRUGINFO' and len(p) >= 5:
            drug.append(dict(target_id=tid, drug_id=p[2], drug=p[3], status=p[4]))
T = pd.DataFrame([dict(target_id=k, **v) for k, v in cur.items()]).fillna('')
D = pd.DataFrame(drug)
T.to_csv(f'{OUT}/ttd_targets.tsv', sep='\t', index=False)
print('TTD targets', T.shape, 'drug rows', D.shape)
print(T.TARGTYPE.value_counts().to_string())
print(D.status.value_counts().head(15).to_string())

def genes(s):
    return [g.strip().upper() for g in re.split(r'[;,/]| and ', str(s)) if g.strip() and g.strip() != '.']

T['gl'] = T.GENENAME.map(genes)
ttd_gene = T.explode('gl').dropna(subset=['gl'])
ttd_succ = set(ttd_gene.loc[ttd_gene.TARGTYPE.str.lower().str.startswith('successful'), 'gl'])
ttd_clin = set(ttd_gene.loc[ttd_gene.TARGTYPE.str.lower().str.contains('clinical'), 'gl'])
ttd_res = set(ttd_gene.loc[ttd_gene.TARGTYPE.str.lower().str.contains('research|patent'), 'gl'])

# ---------- DGIdb ----------
G = pd.read_csv(f'{SW}/drug/dgidb_interactions.tsv', sep='\t', low_memory=False, keep_default_na=False)
G['gene_name'] = G.gene_name.str.upper()
dgi_appr = set(G.loc[G.approved.astype(str).str.upper() == 'TRUE', 'gene_name'])
dgi_any = set(G.gene_name) - {'', 'NULL'}

# ---------- Repurposing Hub ----------
H = pd.read_csv(f'{SW}/drug/repurposing_drugs_20200324.txt', sep='\t', comment='!', encoding='latin1').fillna('')
H['tl'] = H.target.map(lambda s: [x.strip().upper() for x in str(s).split('|') if x.strip()])
He = H.explode('tl').dropna(subset=['tl'])
rh_launch = set(He.loc[He.clinical_phase == 'Launched', 'tl'])
rh_clin = set(He.loc[He.clinical_phase.isin(['Phase 1', 'Phase 2', 'Phase 3', 'Phase 1/Phase 2', 'Phase 2/Phase 3']), 'tl'])
rh_any = set(He.tl)

APPROVED = (ttd_succ | dgi_appr | rh_launch) - {''}
CLINICAL = APPROVED | ttd_clin | rh_clin
print('approved target set', len(APPROVED), 'clinical-or-approved', len(CLINICAL))

pd.DataFrame(sorted(APPROVED), columns=['gene']).assign(
    TTD_successful=lambda d: d.gene.isin(ttd_succ), DGIdb_approved=lambda d: d.gene.isin(dgi_appr),
    RepHub_launched=lambda d: d.gene.isin(rh_launch)).to_csv(f'{OUT}/target_set_approved.tsv', sep='\t', index=False)
pd.DataFrame(sorted(CLINICAL), columns=['gene']).to_csv(f'{OUT}/target_set_clinical.tsv', sep='\t', index=False)
pd.DataFrame(sorted(dgi_any | rh_any | ttd_succ | ttd_clin | ttd_res), columns=['gene']).to_csv(
    f'{OUT}/target_set_any.tsv', sep='\t', index=False)

# ---------- Indications: lymphoid malignancies (rule 165) ----------
LY = re.compile(r'lymphoma|hodgkin|lymphoid leukaem|lymphoid leukem|lymphocytic leukaem|lymphocytic leukem|'
                r'lymphoblastic|myeloma|waldenstr|macroglobulin|mycosis fungoides|sezary|s[eé]zary|'
                r'lymphoproliferat|plasma cell|plasmacytoma|burkitt', re.I)
MY = re.compile(r'myeloid|myelodysplas|myelofibros|myeloproliferat', re.I)
def lymphoid(x):
    x = str(x)
    return bool(LY.search(x)) and not (MY.search(x) and not LY.search(x))
APPR_ST = {'approved'}
CLIN_ST = {'approved', 'phase 1', 'phase 1/2', 'phase 2', 'phase 2/3', 'phase 3'}

# drug - indication, P1-05
di, cur_id, cur_nm = [], '', ''
with open(f'{TTD}/P1-05-Drug_disease.txt', encoding='utf-8', errors='replace') as f:
    for ln in f:
        p = ln.rstrip('\n').split('\t')
        if not p or not p[0]:
            continue
        if p[0] == 'TTDDRUID': cur_id = p[1] if len(p) > 1 else ''
        elif p[0] == 'DRUGNAME': cur_nm = p[1] if len(p) > 1 else ''
        elif p[0] == 'INDICATI' and len(p) >= 4:
            di.append(dict(drug_id=cur_id, drug=cur_nm, indication=p[1], icd=p[2], status=p[3].strip()))
DI = pd.DataFrame(di)
DI['lymphoid'] = DI.indication.map(lymphoid)
DI['st'] = DI.status.str.lower().str.strip()
print('drug-indication rows', DI.shape, 'lymphoid', DI.lymphoid.sum())

# target - indication, P1-06
ti, cur = [], ''
with open(f'{TTD}/P1-06-Target_disease.txt', encoding='utf-8', errors='replace') as f:
    for ln in f:
        p = ln.rstrip('\n').split('\t')
        if len(p) < 3 or not re.fullmatch(r'T\d{5}', p[0]): continue
        if p[1] == 'INDICATI' and len(p) >= 4:
            ti.append(dict(target_id=p[0], status=p[2].strip(), indication=p[3]))
TI = pd.DataFrame(ti)
TI['lymphoid'] = TI.indication.map(lymphoid)
TI['st'] = TI.status.str.lower().str.strip()
print('target-indication rows', TI.shape, 'lymphoid', TI.lymphoid.sum())

tid2gene = dict(zip(T.target_id, T.gl))
def gset(tids):
    out = set()
    for t in tids: out |= set(tid2gene.get(t, []))
    return out - {''}

# drug -> target
d2t = D.groupby('drug_id').target_id.apply(list).to_dict()
def drugs_to_genes(drug_ids):
    out = set()
    for d_ in drug_ids: out |= gset(d2t.get(d_, []))
    return out

def build(stset):
    dids = set(DI.loc[DI.lymphoid & DI.st.isin(stset), 'drug_id'])
    g1 = drugs_to_genes(dids)
    g2 = gset(set(TI.loc[TI.lymphoid & TI.st.isin(stset), 'target_id']))
    return g1 | g2, dids

LY_APPR, dA = build(APPR_ST)
LY_CLIN, dC = build(CLIN_ST)
print('lymphoid approved drugs', len(dA), 'targets', len(LY_APPR))
print('lymphoid approved+clinical drugs', len(dC), 'targets', len(LY_CLIN))
pd.DataFrame(sorted(LY_APPR), columns=['gene']).to_csv(f'{OUT}/lymphoid_target_approved.tsv', sep='\t', index=False)
pd.DataFrame(sorted(LY_CLIN), columns=['gene']).to_csv(f'{OUT}/lymphoid_target_clinical.tsv', sep='\t', index=False)
DI[DI.lymphoid].to_csv(f'{OUT}/ttd_lymphoid_drug_indications.tsv', sep='\t', index=False)
TI[TI.lymphoid].to_csv(f'{OUT}/ttd_lymphoid_target_indications.tsv', sep='\t', index=False)
print('写出', OUT)
