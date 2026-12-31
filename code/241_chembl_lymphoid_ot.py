"""Lymphoid-malignancy drug targets from ChEMBL indications distributed by Open Targets 26.12
(rules 170, 184; disease pattern of rule 165). Output in druggable_pilot/v2/."""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from config import *

OT = f'{RES}/external/opentargets_26.12'; OUT = f'{RES}/druggable_pilot/v2'
LY = re.compile(r'lymphoma|hodgkin|lymphoid leukaem|lymphoid leukem|lymphocytic leukaem|lymphocytic leukem|'
                r'lymphoblastic|myeloma|waldenstr|macroglobulin|mycosis fungoides|sezary|s[eé]zary|'
                r'lymphoproliferat|plasma cell|plasmacytoma|burkitt', re.I)
MY = re.compile(r'myeloid|myelodysplas|myelofibros|myeloproliferat', re.I)
def lymphoid(x):
    x = str(x)
    return bool(LY.search(x)) and not (MY.search(x) and not LY.search(x))

T = pd.read_parquet(f'{OT}/target.parquet', columns=['id', 'approvedSymbol'])
ens2sym = dict(zip(T.id, T.approvedSymbol.astype(str).str.upper()))
CT = pd.read_parquet(f'{OT}/clinical_target.parquet', columns=['drugId', 'targetId', 'diseases', 'maxClinicalStage'])
rows = []
for r in CT.itertuples():
    ds = [d.get('diseaseFromSource') for d in (r.diseases if r.diseases is not None else []) if isinstance(d, dict)]
    for d in ds:
        rows.append((r.drugId, r.targetId, d, r.maxClinicalStage))
D = pd.DataFrame(rows, columns=['drugId', 'targetId', 'disease', 'stage']).drop_duplicates()
D['sym'] = D.targetId.map(ens2sym)
D['lymphoid'] = D.disease.map(lymphoid)
print('药物-靶点-适应证行', len(D), '| 可映射到基因', int(D.sym.notna().sum()), '| 淋巴系适应证行', int(D.lymphoid.sum()))
print(D[D.lymphoid].stage.value_counts().to_string())

APPR = ['APPROVAL', 'PHASE_4']
CLIN = APPR + ['PHASE_1', 'PHASE_1_2', 'PHASE_2', 'PHASE_2_3', 'PHASE_3']
def build(st, name, lab):
    q = D[D.lymphoid & D.stage.isin(st)]
    g = sorted(set(q.sym.dropna()) - {'NAN', ''})
    print(f'{lab}: 药物 {q.drugId.nunique()} 个，靶点基因 {len(g)} 个')
    pd.DataFrame(g, columns=['gene']).to_csv(f'{OUT}/{name}', sep='\t', index=False)
    return set(g)
A = build(APPR, 'lymphoid_target_approved_chembl.tsv', '主定义（已批准）')
B = build(CLIN, 'lymphoid_target_clinical_chembl.tsv', '敏感性（已批准+临床期）')
print('已批准靶点:', ', '.join(sorted(A)))
Tt = set(pd.read_csv(f'{RES}/druggable_pilot/lymphoid_target_approved.tsv', sep='\t').gene)
print(f'\n与 TTD 口径比较：TTD {len(Tt)}，ChEMBL {len(A)}，交集 {len(A & Tt)}，ChEMBL 独有 {len(A - Tt)}，TTD 独有 {len(Tt - A)}')
print('ChEMBL 独有:', ', '.join(sorted(A - Tt)))
print('TTD 独有:', ', '.join(sorted(Tt - A)))
D[D.lymphoid].to_csv(f'{OUT}/chembl_lymphoid_indications.tsv', sep='\t', index=False)
