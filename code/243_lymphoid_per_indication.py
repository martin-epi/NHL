"""Lymphoid-malignancy target sets using the clinical phase of each indication (clinical_indication.parquet; rule 185).
Output in results/druggable_pilot/v2b/."""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from config import *

OT = f'{RES}/external/opentargets_26.12'
OUT = f'{RES}/druggable_pilot/v2b'; os.makedirs(OUT, exist_ok=True)
# disease pattern of rule 165, unchanged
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
# drug -> target (independent of the phase of the indication)
DT = CT[['drugId', 'targetId']].dropna().drop_duplicates()
DT['sym'] = DT.targetId.map(ens2sym)
# diseaseId -> name
id2name = {}
for r in CT.itertuples():
    for d in (r.diseases if r.diseases is not None else []):
        if isinstance(d, dict) and d.get('diseaseId'):
            id2name.setdefault(d['diseaseId'], d.get('diseaseFromSource'))
print(f'药物-靶点配对 {len(DT)}；可映射基因符号 {int(DT.sym.notna().sum())}；diseaseId→名称映射 {len(id2name)}')

CI = pd.read_parquet(f'{OT}/clinical_indication.parquet', columns=['drugId', 'diseaseId', 'maxClinicalStage'])
CI['disease'] = CI.diseaseId.map(id2name)
nomap = CI.disease.isna().sum()
print(f'逐适应证行 {len(CI)}；无法映射到名称 {nomap}（{nomap/len(CI):.2%}），按规则 185 排除')
CI = CI.dropna(subset=['disease']).copy()
CI['lymphoid'] = CI.disease.map(lymphoid)
L = CI[CI.lymphoid].copy()
print(f'淋巴系适应证行 {len(L)}；独立药物 {L.drugId.nunique()}；独立疾病 {L.disease.nunique()}')
print(L.maxClinicalStage.value_counts().to_string())

APPR = ['APPROVAL', 'PHASE_4']
CLIN = APPR + ['PHASE_1', 'PHASE_1_2', 'PHASE_2', 'PHASE_2_3', 'PHASE_3']
def build(st, fn, lab):
    drugs = set(L[L.maxClinicalStage.isin(st)].drugId)
    q = DT[DT.drugId.isin(drugs)]
    g = sorted(set(q.sym.dropna()) - {'NAN', ''})
    print(f'{lab}: 淋巴系适应证药物 {len(drugs)} 个，其中有靶点记录 {q.drugId.nunique()} 个，靶点基因 {len(g)} 个')
    pd.DataFrame(g, columns=['gene']).to_csv(f'{OUT}/{fn}', sep='\t', index=False)
    return set(g), drugs
A, dA = build(APPR, 'lymphoid_target_approved_perind.tsv', '主定义（逐适应证已批准）')
B, dB = build(CLIN, 'lymphoid_target_clinical_perind.tsv', '敏感性（逐适应证已批准+临床期）')
print('\n主定义靶点基因:', ', '.join(sorted(A)))

# list of indications
L.merge(DT[['drugId', 'sym']].drop_duplicates(), on='drugId', how='left') \
 .to_csv(f'{OUT}/lymphoid_indications_perind.tsv', sep='\t', index=False)
L[L.maxClinicalStage.isin(APPR)].sort_values('disease') \
 .to_csv(f'{OUT}/lymphoid_approved_indications_perind.tsv', sep='\t', index=False)

# comparison with the earlier definition (overall drug phase)
old = set(pd.read_csv(f'{RES}/druggable_pilot/v2/lymphoid_target_approved_chembl.tsv', sep='\t').gene)
oldc = set(pd.read_csv(f'{RES}/druggable_pilot/v2/lymphoid_target_clinical_chembl.tsv', sep='\t').gene)
ttd = set(pd.read_csv(f'{RES}/druggable_pilot/lymphoid_target_approved.tsv', sep='\t').gene)
print(f'\n主定义：更正后 {len(A)}，旧（按药物总体阶段）{len(old)}，交集 {len(A & old)}，旧有而更正后没有 {len(old - A)}，更正后新增 {len(A - old)}')
print(f'敏感性：更正后 {len(B)}，旧 {len(oldc)}，交集 {len(B & oldc)}')
print(f'与 TTD v1 主定义（{len(ttd)}）：交集 {len(A & ttd)}，ChEMBL 独有 {len(A - ttd)}，TTD 独有 {len(ttd - A)}')
# the 4 MAGMA genes found with the earlier definition
for g in ['CD19', 'CD86', 'TERT', 'TUBB4A', 'CD40', 'CD70']:
    print(f'  {g}: 更正后主定义={g in A}  敏感性={g in B}  旧主定义={g in old}')
pd.DataFrame(dict(gene=sorted(A))).assign(集合='主定义').to_csv(f'{OUT}/_tmp.tsv', sep='\t', index=False)
os.remove(f'{OUT}/_tmp.tsv')
