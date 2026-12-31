"""Extended target sets and druggability categories from Open Targets 26.12 and DGIdb 2026-10 (rules 168, 169, 171).
Output in results/druggable_pilot/v2/."""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from config import *

V1 = f'{RES}/druggable_pilot'
OUT = f'{V1}/v2'
OT = f'{RES}/external/opentargets_26.12'
DG = f'{RES}/external/dgidb_v5'
os.makedirs(OUT, exist_ok=True)

# ---------- Open Targets gene mapping ----------
T = pd.read_parquet(f'{OT}/target.parquet', columns=['id', 'approvedSymbol', 'proteinIds', 'biotype'])
T['approvedSymbol'] = T.approvedSymbol.astype(str).str.upper()
ens2sym = dict(zip(T.id, T.approvedSymbol))
# UniProt -> symbol
up = []
for r in T.itertuples():
    for p in (r.proteinIds if r.proteinIds is not None else []):
        if isinstance(p, dict) and p.get('source') in ('uniprot_swissprot', 'uniprot_trembl', 'uniprot'):
            up.append((p['id'], r.approvedSymbol))
UP = dict(up)
print('OT 靶点', len(T), 'UniProt 映射', len(UP))
pd.DataFrame(sorted(UP.items()), columns=['uniprot', 'symbol']).to_csv(f'{OUT}/uniprot_to_symbol.tsv', sep='\t', index=False)

# ---------- OT targets of approved drugs (maxPhase=4) ----------
CT = pd.read_parquet(f'{OT}/clinical_target.parquet', columns=['drugId', 'targetId', 'maxClinicalStage'])
ot_appr = set(CT.loc[CT.maxClinicalStage.astype(str).isin(['APPROVAL', 'PHASE_4']), 'targetId'].map(ens2sym).dropna()) - {'NAN', ''}
ot_any = set(CT.targetId.map(ens2sym).dropna()) - {'NAN', ''}
print('OT maxPhase=4 靶点基因', len(ot_appr), '| OT 任意阶段', len(ot_any))

# ---------- DGIdb gene categories ----------
C = pd.read_csv(f'{DG}/categories.tsv', sep='\t', comment='#', low_memory=False)
GN = pd.read_csv(f'{DG}/genes.tsv', sep='\t', comment='#', low_memory=False)
claim2sym = dict(zip(GN.gene_claim_name.astype(str), GN.gene_name.astype(str).str.upper()))
C['sym'] = C.gene_claim_name.astype(str).map(claim2sym)
C = C.dropna(subset=['sym'])
cat = C.groupby('sym').gene_category_name.apply(lambda s: ';'.join(sorted(set(s)))).to_dict()
dg_drug = set(C.loc[C.gene_category_name == 'DRUGGABLE GENOME', 'sym'])
dg_clin = set(C.loc[C.gene_category_name == 'CLINICALLY ACTIONABLE', 'sym'])
print('DGIdb 类别基因', len(cat), '| DRUGGABLE GENOME', len(dg_drug), '| CLINICALLY ACTIONABLE', len(dg_clin))

# ---------- OT tractability ----------
TR = pd.read_parquet(f'{OT}/target_tractability.parquet')
TR = TR[TR.value == True].copy()
TR['sym'] = TR.targetId.map(ens2sym)
TR = TR.dropna(subset=['sym'])
tr_buckets = TR.groupby('sym').category.apply(lambda s: ';'.join(sorted(set(s)))).to_dict()
tr_appr = set(TR.loc[TR.category == 'Approved Drug', 'sym'])
tr_clin = set(TR.loc[TR.category.isin(['Advanced Clinical', 'Phase 1 Clinical']), 'sym'])
tr_any = set(TR.sym)
print('OT tractability 有记录的基因', len(tr_any), '| Approved Drug', len(tr_appr), '| 临床期', len(tr_clin))

# ---------- Rule 169: main definition + extension ----------
main_set = set(pd.read_csv(f'{V1}/target_set_approved.tsv', sep='\t').gene.astype(str).str.upper())
exp_set = main_set | ot_appr | tr_appr
print(f'\n规则 169 靶点集：主定义 {len(main_set)} -> 扩充 {len(exp_set)}（+{len(exp_set)-len(main_set)}）')
print('  各来源独有：主定义独有', len(main_set - (ot_appr | tr_appr)),
      '| OT(maxPhase=4) 独有', len(ot_appr - main_set - tr_appr),
      '| OT tractability(Approved Drug) 独有', len(tr_appr - main_set - ot_appr))
print('  主定义与 OT maxPhase=4 的交集', len(main_set & ot_appr), '| 与 tractability Approved 的交集', len(main_set & tr_appr))
pd.DataFrame(sorted(exp_set), columns=['gene']).assign(
    in_main=lambda d: d.gene.isin(main_set), ot_maxphase4=lambda d: d.gene.isin(ot_appr),
    ot_tract_approved=lambda d: d.gene.isin(tr_appr)).to_csv(f'{OUT}/target_set_approved_expanded.tsv', sep='\t', index=False)

# ---------- Rule 171: tiers E1-E4, cross-tabulated with D1-D4 ----------
Cg = pd.read_csv(f'{V1}/candidate_genes.tsv', sep='\t')
def etier(g):
    if g in tr_appr or g in main_set: return 'E1 已批准药物靶点'
    if g in tr_clin or g in dg_clin: return 'E2 临床期或临床可操作'
    if g in tr_any or g in dg_drug: return 'E3 可成药基因组'
    return 'E4 无记录'
Cg['可成药层_v2'] = Cg.gene.map(etier)
Cg['OT_tractability'] = Cg.gene.map(lambda g: tr_buckets.get(g, ''))
Cg['DGIdb_类别'] = Cg.gene.map(lambda g: cat.get(g, ''))
Cg.to_csv(f'{OUT}/druggable_tier_v2_by_locus.tsv', sep='\t', index=False)
S = Cg.groupby(['可成药层_v2', '类别']).agg(基因数=('gene', 'nunique')).reset_index()
S.to_csv(f'{OUT}/druggable_tier_v2_summary.tsv', sep='\t', index=False)
print('\n新分层（E）：'); print(S.to_string(index=False))
X = pd.crosstab(Cg.可成药层, Cg.可成药层_v2)
X.to_csv(f'{OUT}/tier_v1_vs_v2_crosstab.tsv', sep='\t')
print('\n旧 D 层 × 新 E 层：'); print(X.to_string())
rank = lambda s: int(str(s)[1])
same = (Cg.可成药层.map(rank) == Cg.可成药层_v2.map(rank)).mean()
near = ((Cg.可成药层.map(rank) - Cg.可成药层_v2.map(rank)).abs() <= 1).mean()
print(f'\n完全一致 {same:.1%}，相差不超过一层 {near:.1%}（n={len(Cg)}）')
