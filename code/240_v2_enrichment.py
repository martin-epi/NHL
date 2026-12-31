"""Target enrichment with sensitivity analyses for clustering of genes within loci (rules 169, 170, 172, 173).
Output in results/druggable_pilot/v2/."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from config import *

V1 = f'{RES}/druggable_pilot'; OUT = f'{V1}/v2'
rng = np.random.default_rng(20261226)
os.makedirs(OUT, exist_ok=True)

def rd(p):
    return set(pd.read_csv(p, sep='\t').gene.astype(str).str.upper())

SETS = {'已上市药物靶点（主定义，不变）': rd(f'{V1}/target_set_approved.tsv'),
        '已上市药物靶点（ChEMBL/OT 扩充）': rd(f'{OUT}/target_set_approved_expanded.tsv'),
        '淋巴系肿瘤已批准药物靶点（TTD，v1）': rd(f'{V1}/lymphoid_target_approved.tsv'),
        '淋巴系肿瘤已批准+临床期（TTD，v1）': rd(f'{V1}/lymphoid_target_clinical.tsv')}
for f, lab in [('lymphoid_target_approved_chembl.tsv', '淋巴系肿瘤已批准药物靶点（ChEMBL，主定义）'),
               ('lymphoid_target_clinical_chembl.tsv', '淋巴系肿瘤已批准+临床期（ChEMBL，敏感性）')]:
    if os.path.exists(f'{OUT}/{f}'): SETS[lab] = rd(f'{OUT}/{f}')
print('靶点集：', {k: len(v) for k, v in SETS.items()})

# ---------- significant genes and background ----------
TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False)
TW = TW[TW.MHC == False].copy()
TW['g'] = TW.gene.astype(str).str.upper()
TWg = TW.groupby('g').agg(P=('TWAS.P', 'min'), sig=('bonf', 'any'), CHR=('CHR', 'first'),
                          P0=('P0', 'min'), P1=('P1', 'max')).reset_index()
TWg = TWg[~TWg.g.isin(['NAN', ''])]
MG = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t', low_memory=False)
MG = MG[MG.MHC == False].copy()
MG['g'] = MG.SYMBOL.astype(str).str.upper()
MGg = MG.dropna(subset=['SYMBOL']).groupby('g').agg(P=('P', 'min'), sig=('P_bonf', lambda s: (s < 0.05).any()),
                                                    CHR=('CHR', 'first'), P0=('START', 'min'), P1=('STOP', 'max')).reset_index()
MGg = MGg[~MGg.g.isin(['NAN', ''])]
R = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t')

def assign_locus(df):
    lab = []
    for r in df.itertuples():
        h = R[(R.chr == r.CHR) & (R.start <= r.P1) & (r.P0 <= R.end)]
        lab.append(h.region.iloc[0] if len(h) else f'none_{r.g}')
    df = df.copy(); df['locus'] = lab
    return df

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

ROWS, PERM = [], []
for lab, G in [('TWAS', assign_locus(TWg)), ('MAGMA', assign_locus(MGg))]:
    sig = set(G.loc[G.sig, 'g']); bg = set(G.g) - sig
    # (a) one gene per locus
    best = G.sort_values('P').groupby('locus').first().reset_index()
    sig1 = set(best.loc[best.g.isin(sig), 'g']); bg1 = set(best.g) - sig1
    for sname, S in SETS.items():
        for mode, (s_, b_) in {'全部显著基因': (sig, bg), '每位点1个基因': (sig1, bg1)}.items():
            a, c, orv, p, ci, ns, nb = fisher(s_, b_, S)
            p0 = (a + c) / (ns + nb)
            ROWS.append(dict(分析=lab, 口径=mode, 靶点集=sname, 检验基因总数=ns + nb, 显著基因数=ns,
                             显著且在靶点集=a, 显著比例=round(a / max(ns, 1), 4), 对照比例=round(c / max(nb, 1), 4),
                             OR=round(float(orv), 3), CI95=f'{ci.low:.2f}-{ci.high:.2f}' if np.isfinite(ci.high) else f'{ci.low:.2f}-inf',
                             P=p, 靶点集基因数=len(S),
                             最小可检出OR_80power=power_min_or(ns, nb, p0) if mode == '全部显著基因' else np.nan))
            print(ROWS[-1], flush=True)
    # (b) permutation of loci
    gl = G.groupby('locus').g.apply(list).to_dict()
    sig_loci = sorted({l for l, gs in gl.items() if any(g in sig for g in gs)})
    sizes = [len([g for g in gl[l] if g in sig]) for l in sig_loci]
    pool = [l for l in gl if l not in set(sig_loci)]
    for sname, S in SETS.items():
        obs = len(sig & S)
        cnt = 0
        for _ in range(10000):
            pick = rng.choice(len(pool), size=len(sizes), replace=False)
            tot = 0
            for li, k in zip(pick, sizes):
                gs = gl[pool[li]]
                sel = gs if len(gs) <= k else list(rng.choice(gs, size=k, replace=False))
                tot += sum(1 for g in sel if g in S)
            if tot >= obs: cnt += 1
        PERM.append(dict(分析=lab, 靶点集=sname, 观察命中=obs, 位点数=len(sig_loci),
                         经验P_按位点置换=(cnt + 1) / 10001))
        print(PERM[-1], flush=True)

E = pd.DataFrame(ROWS); E.to_csv(f'{OUT}/enrichment_v2.tsv', sep='\t', index=False)
P = pd.DataFrame(PERM); P.to_csv(f'{OUT}/enrichment_v2_locus_permutation.tsv', sep='\t', index=False)
print('\n', E[['分析', '口径', '靶点集', '显著基因数', '显著且在靶点集', 'OR', 'CI95', 'P', '最小可检出OR_80power']].to_string(index=False))
print('\n', P.to_string(index=False))
