"""Drug look-up, druggability tiers, direction of effect and drug-target enrichment.

usage: python 10_drug_targets.py STEP [arguments]
STEP: drug_lookup, target_sources, druggable_tier, direction, target_sets, lymphoid_targets, target_enrichment
The comment above each step gives its input, output and arguments."""
import sys, os, re, gzip
import pandas as pd, numpy as np
from scipy import stats
from config import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('drug_lookup', 'target_sources', 'druggable_tier', 'direction', 'target_sets', 'lymphoid_targets', 'target_enrichment'): sys.exit(__doc__)

# ---------- drug_lookup ----------
# Existing drugs for genes with stronger evidence (rule 48). Local DGIdb and Drug Repurposing Hub 2020-03-24. Supplementary only.
if STEP == 'drug_lookup':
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

# ---------- target_sources ----------
# Preparation of the drug-target sets from DGIdb, the Drug Repurposing Hub and TTD (rules 162-165).
# Output in results/druggable_pilot/: ttd_targets.tsv, target_sets.tsv, lymphoid_targets.tsv.
if STEP == 'target_sources':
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

# ---------- druggable_tier ----------
# Druggability tiers of the candidate genes at the 30 non-MHC loci (rule 163).
# Output: druggable_pilot/candidate_genes.tsv, druggable_tier_by_locus.tsv, druggable_tier_summary.tsv
if STEP == 'druggable_tier':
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

# ---------- direction ----------
# Direction of the genetic evidence versus direction of drug action (rule 167).
# Output: druggable_pilot/direction_check.tsv
if STEP == 'direction':
    OUT = f'{RES}/druggable_pilot'
    DL = pd.read_csv(f'{RES}/geneprio/drug_lookup_submission.tsv', sep='\t').fillna('')
    DOWN = re.compile(r'inhibitor|antagonist|blocker|negative|inverse agonist|degrader|suppress|down', re.I)
    UP = re.compile(r'\bagonist|activator|positive|opener|stimulat|inducer|stabilis|stabiliz', re.I)

    def act(a):
        a = str(a)
        if UP.search(a) and not DOWN.search(a): return '提高活性'
        if DOWN.search(a): return '降低活性'
        return '未定'

    DL['药物方向'] = DL.action.map(act)
    # genetic direction: higher expression, higher risk -> decrease activity; lower expression, higher risk -> increase activity
    def need(d):
        d = str(d)
        if '表达↑ 风险↑' in d: return '降低活性'
        if '表达↓ 风险↑' in d: return '提高活性'
        return '未定'
    DL['遗传提示的方向'] = DL.genetic_direction.map(need)
    def cmp(r):
        if r.药物方向 == '未定' or r.遗传提示的方向 == '未定': return '无法判断'
        return '一致' if r.药物方向 == r.遗传提示的方向 else '不一致'
    DL['方向对照'] = DL.apply(cmp, axis=1)
    DL = DL[DL.drug != '无记录']
    DL.to_csv(f'{OUT}/direction_check.tsv', sep='\t', index=False)
    P = DL.pivot_table(index='gene', columns='方向对照', values='drug', aggfunc='nunique').fillna(0).astype(int)
    P['遗传提示的方向'] = DL.groupby('gene').遗传提示的方向.first()
    P['遗传方向'] = DL.groupby('gene').genetic_direction.first()
    P.to_csv(f'{OUT}/direction_summary.tsv', sep='\t')
    print(P.to_string())
    print('\n不一致的基因-药物（去掉可疑映射）：')
    x = DL[(DL.方向对照 == '不一致') & (~DL.suspect_mapping.astype(str).str.upper().eq('TRUE'))]
    print(x[['gene', 'genetic_direction', 'drug', 'action', 'phase', 'source']].to_string())

# ---------- target_sets ----------
# Extended target sets and druggability categories from Open Targets 26.12 and DGIdb 2026-10 (rules 168, 169, 171).
# Output in results/druggable_pilot/v2/.
if STEP == 'target_sets':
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

# ---------- lymphoid_targets ----------
# Lymphoid-malignancy target sets using the clinical phase of each indication (clinical_indication.parquet; rule 185).
# Output in results/druggable_pilot/v2b/.
if STEP == 'lymphoid_targets':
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

# ---------- target_enrichment ----------
# Target enrichment with per-indication phases for lymphoid malignancies (rule 185) and locus permutation
# matched on the number of genes (rule 186). Output in results/druggable_pilot/v2b/.
# usage: 10_drug_targets.py target_enrichment                 MAGMA results (the TWAS part runs first and uses the same random stream)
#        10_drug_targets.py target_enrichment twas_primary    TWAS results, 3 primary tissues, files *_twas30
if STEP == 'target_enrichment':
    V1 = f'{RES}/druggable_pilot'; V2 = f'{V1}/v2'; OUT = f'{V1}/v2b'
    os.makedirs(OUT, exist_ok=True)
    TWAS3 = 'twas_primary' in argv; SUF = '_twas30' if TWAS3 else ''
    rng = np.random.default_rng(20261226)

    def rd(p): return set(pd.read_csv(p, sep='\t').gene.astype(str).str.upper())

    SETS = {  # main target set unchanged (rule 169); lymphoid sets use per-indication phases
        '已上市药物靶点（主定义，不变）': rd(f'{V1}/target_set_approved.tsv'),
        '已上市药物靶点（ChEMBL/OT 扩充）': rd(f'{V2}/target_set_approved_expanded.tsv'),
        '淋巴系已批准（逐适应证，更正后主定义）': rd(f'{OUT}/lymphoid_target_approved_perind.tsv'),
        '淋巴系已批准+临床期（逐适应证，更正后敏感性）': rd(f'{OUT}/lymphoid_target_clinical_perind.tsv'),
        '淋巴系已批准（TTD，v1）': rd(f'{V1}/lymphoid_target_approved.tsv'),
        '淋巴系已批准+临床期（TTD，v1）': rd(f'{V1}/lymphoid_target_clinical.tsv'),
    }
    print('靶点集：', {k: len(v) for k, v in SETS.items()}, flush=True)

    TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False)
    TW = TW[(TW.MHC == False) & (TW.tissue.isin(['LCL', 'Spleen', 'Whole blood']) if TWAS3 else True)].copy(); TW['g'] = TW.gene.astype(str).str.upper()
    TWg = TW.groupby('g').agg(P=('TWAS.P', 'min'), sig=('bonf', 'any'), CHR=('CHR', 'first'),
                              P0=('P0', 'min'), P1=('P1', 'max')).reset_index()
    TWg = TWg[~TWg.g.isin(['NAN', ''])]
    MG = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t', low_memory=False)
    MG = MG[MG.MHC == False].copy(); MG['g'] = MG.SYMBOL.astype(str).str.upper()
    MGg = MG.dropna(subset=['SYMBOL']).groupby('g').agg(P=('P', 'min'), sig=('P_bonf', lambda s: (s < 0.05).any()),
            CHR=('CHR', 'first'), P0=('START', 'min'), P1=('STOP', 'max')).reset_index()
    MGg = MGg[~MGg.g.isin(['NAN', ''])]
    R = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t')

    def assign_locus(df):
        lab = []
        for r in df.itertuples():
            h = R[(R.chr == r.CHR) & (R.start <= r.P1) & (r.P0 <= R.end)]
            lab.append(h.region.iloc[0] if len(h) else f'none_{r.g}')
        df = df.copy(); df['locus'] = lab; return df

    def fisher(sig, bg, S):
        a = len(sig & S); b = len(sig) - a; c = len(bg & S); d = len(bg) - c
        orv, p = stats.fisher_exact([[a, b], [c, d]])
        ci = stats.contingency.odds_ratio([[a, b], [c, d]], kind='conditional').confidence_interval(0.95)
        return a, c, orv, p, ci, len(sig), len(bg)

    def power_min_or(n_sig, n_bg, p0, target=0.80, nsim=10000):
        if p0 <= 0: return np.nan
        for orv in np.arange(1.1, 30.01, 0.1):
            p1 = orv * p0 / (1 - p0 + orv * p0)
            a = rng.binomial(n_sig, p1, nsim); c = rng.binomial(n_bg, p0, nsim)
            cache, hit = {}, 0
            for ai, ci in zip(a.tolist(), c.tolist()):
                k = (ai, ci)
                if k not in cache: cache[k] = stats.fisher_exact([[ai, n_sig - ai], [ci, n_bg - ci]])[1] < 0.05
                hit += cache[k]
            if hit / nsim >= target: return round(float(orv), 2)
        return np.nan

    ROWS, PERM, DRAWS = [], [], []
    for lab, G in [('TWAS', assign_locus(TWg))] + ([] if TWAS3 else [('MAGMA', assign_locus(MGg))]):
        sig = set(G.loc[G.sig, 'g']); bg = set(G.g) - sig
        best = G.sort_values('P').groupby('locus').first().reset_index()
        sig1 = set(best.loc[best.g.isin(sig), 'g']); bg1 = set(best.g) - sig1
        for sname, S in SETS.items():
            for mode, (s_, b_) in {'全部显著基因': (sig, bg), '每位点1个基因': (sig1, bg1)}.items():
                a, c, orv, p, ci, ns, nb = fisher(s_, b_, S)
                p0 = (a + c) / (ns + nb)
                ROWS.append(dict(分析=lab, 口径=mode, 靶点集=sname, 检验基因总数=ns + nb, 显著基因数=ns,
                    显著且在靶点集=a, 显著比例=round(a / max(ns, 1), 4), 对照比例=round(c / max(nb, 1), 4),
                    OR=round(float(orv), 3),
                    CI95=f'{ci.low:.2f}-{ci.high:.2f}' if np.isfinite(ci.high) else f'{ci.low:.2f}-inf',
                    P=p, 靶点集基因数=len(S),
                    命中基因=','.join(sorted(s_ & S)) if a else '',
                    最小可检出OR_80power=power_min_or(ns, nb, p0) if mode == '全部显著基因' else np.nan))
                print({k: ROWS[-1][k] for k in ['分析','口径','靶点集','显著且在靶点集','OR','P','命中基因']}, flush=True)

        # ---------- permutation of loci ----------
        gl = G.groupby('locus').g.apply(list).to_dict()
        sig_loci = sorted({l for l, gs in gl.items() if any(g in sig for g in gs)})
        sizes = [len([g for g in gl[l] if g in sig]) for l in sig_loci]
        Ntot = sum(sizes)
        pool = [l for l in gl if l not in set(sig_loci)]
        pool_sizes = np.array([len(gl[l]) for l in pool])
        print(f'{lab}: 显著位点 {len(sig_loci)} 个，显著基因 {Ntot} 个，每位点基因数 {sorted(sizes, reverse=True)}', flush=True)
        print(f'  背景位点 {len(pool)} 个，其中只含 1 个基因的 {(pool_sizes==1).sum()} 个；'
              f'基因数 ≥ max(k)={max(sizes)} 的 {(pool_sizes>=max(sizes)).sum()} 个', flush=True)
        idx_by_k = {k: np.where(pool_sizes >= k)[0] for k in set(sizes)}

        for sname, S in SETS.items():
            obs = len(sig & S)
            # earlier scheme (biased; kept only to quantify the bias)
            c_old, tot_genes_old = 0, []
            # (b1) matched on the number of genes per locus
            c1, tot1 = 0, []
            # (b2) matched on the total number of genes
            c2, tot2, nloci2 = 0, [], []
            e_old, e1, e2 = [], [], []
            for _ in range(10000):
                # earlier scheme
                pick = rng.choice(len(pool), size=len(sizes), replace=False)
                t, n = 0, 0
                for li, k in zip(pick, sizes):
                    gs = gl[pool[li]]
                    sel = gs if len(gs) <= k else list(rng.choice(gs, size=k, replace=False))
                    n += len(sel); t += sum(1 for g in sel if g in S)
                tot_genes_old.append(n); e_old.append(t)
                if t >= obs: c_old += 1
                # b1: large k drawn first so that loci remain available
                used, t, n = set(), 0, 0
                for k in sorted(sizes, reverse=True):
                    cand = [i for i in idx_by_k[k] if i not in used]
                    li = cand[rng.integers(len(cand))]
                    used.add(li); gs = gl[pool[li]]
                    sel = gs if len(gs) == k else list(rng.choice(gs, size=k, replace=False))
                    n += len(sel); t += sum(1 for g in sel if g in S)
                tot1.append(n); e1.append(t)
                if t >= obs: c1 += 1
                # b2
                order = rng.permutation(len(pool)); t, n, nl = 0, 0, 0
                for li in order:
                    gs = gl[pool[li]]
                    take = gs if n + len(gs) <= Ntot else list(rng.choice(gs, size=Ntot - n, replace=False))
                    n += len(take); nl += 1; t += sum(1 for g in take if g in S)
                    if n >= Ntot: break
                tot2.append(n); nloci2.append(nl); e2.append(t)
                if t >= obs: c2 += 1
            PERM.append(dict(分析=lab, 靶点集=sname, 观察命中=obs, 显著位点数=len(sig_loci), 显著基因数=Ntot,
                经验P_b1_基因数匹配=(c1 + 1) / 10001, 期望命中_b1=round(float(np.mean(e1)), 3),
                经验P_b2_抽满总数=(c2 + 1) / 10001, 期望命中_b2=round(float(np.mean(e2)), 3),
                经验P_旧做法_有偏=(c_old + 1) / 10001, 期望命中_旧做法=round(float(np.mean(e_old)), 3),
                置换抽到基因数_旧做法均值=round(float(np.mean(tot_genes_old)), 2),
                置换抽到基因数_b1均值=round(float(np.mean(tot1)), 2),
                置换抽到基因数_b2均值=round(float(np.mean(tot2)), 2),
                置换位点数_b2均值=round(float(np.mean(nloci2)), 2)))
            print(PERM[-1], flush=True)
            DRAWS.append(pd.DataFrame(dict(分析=lab, 靶点集=sname, 方法='b1_基因数匹配', 命中数=e1)))
            DRAWS.append(pd.DataFrame(dict(分析=lab, 靶点集=sname, 方法='b2_抽满总数', 命中数=e2)))
            DRAWS.append(pd.DataFrame(dict(分析=lab, 靶点集=sname, 方法='旧做法_有偏', 命中数=e_old)))

    pd.DataFrame(ROWS).to_csv(f'{OUT}/enrichment_v2b{SUF}.tsv', sep='\t', index=False)
    pd.DataFrame(PERM).to_csv(f'{OUT}/enrichment_v2b_locus_permutation{SUF}.tsv', sep='\t', index=False)
    pd.concat(DRAWS).to_csv(f'{OUT}/locus_permutation_draws{SUF}.tsv.gz', sep='\t', index=False, compression='gzip')
    print('\n完成', flush=True)
