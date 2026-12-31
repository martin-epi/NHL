"""Enrichment of significant genes in drug-target sets (rules 164, 165).
Output: druggable_pilot/enrichment.tsv, power_min_or.tsv"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from config import *

OUT = f'{RES}/druggable_pilot'
rng = np.random.default_rng(20261226)

# ---------- gene sets ----------
def rd(f): return set(pd.read_csv(f'{OUT}/{f}', sep='\t').gene.astype(str).str.upper())
SETS = {'已上市药物靶点（主定义）': rd('target_set_approved.tsv'),
        '已上市+临床期靶点（敏感性）': rd('target_set_clinical.tsv'),
        '淋巴系肿瘤已批准药物靶点（主定义）': rd('lymphoid_target_approved.tsv'),
        '淋巴系肿瘤已批准+临床期药物靶点（敏感性）': rd('lymphoid_target_clinical.tsv')}

# ---------- background and significant genes ----------
TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False)
TW = TW[TW.MHC == False]
tw_all = set(TW.gene.dropna().astype(str).str.upper()) - {'NAN', ''}
tw_sig = set(TW.loc[TW.bonf == True, 'gene'].dropna().astype(str).str.upper()) - {'NAN', ''}
MG = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t', low_memory=False)
MG = MG[MG.MHC == False]
mg_all = set(MG.SYMBOL.dropna().astype(str).str.upper()) - {'NAN', ''}
mg_sig = set(MG.loc[MG.P_bonf < 0.05, 'SYMBOL'].dropna().astype(str).str.upper()) - {'NAN', ''}
tw_sig &= tw_all; mg_sig &= mg_all
print('TWAS 检验基因', len(tw_all), '显著', len(tw_sig))
print('MAGMA 检验基因', len(mg_all), '显著', len(mg_sig))

def power_min_or(n_sig, n_bg, p0, target=0.80, nsim=10000):
    """Smallest OR detectable with 80% power at two-sided alpha=0.05 for the given gene counts (Monte Carlo)."""
    for orv in np.arange(1.1, 30.01, 0.1):
        p1 = orv * p0 / (1 - p0 + orv * p0)
        a = rng.binomial(n_sig, p1, nsim); c = rng.binomial(n_bg, p0, nsim)
        cache = {}
        hit = 0
        for ai, ci in zip(a.tolist(), c.tolist()):
            key = (ai, ci)
            if key not in cache:
                cache[key] = stats.fisher_exact([[ai, n_sig - ai], [ci, n_bg - ci]])[1] < 0.05
            hit += cache[key]
        if hit / nsim >= target: return round(float(orv), 2)
    return np.nan

ROWS = []
for lab, (allg, sig) in {'TWAS': (tw_all, tw_sig), 'MAGMA': (mg_all, mg_sig)}.items():
    bg = allg - sig
    for sname, S in SETS.items():
        a = len(sig & S); b = len(sig) - a; c = len(bg & S); d = len(bg) - c
        orv, p = stats.fisher_exact([[a, b], [c, d]])
        tab = stats.contingency.odds_ratio([[a, b], [c, d]], kind='conditional')
        ci = tab.confidence_interval(0.95)
        p0 = (a + c) / (a + b + c + d)
        ROWS.append(dict(分析=lab, 靶点集=sname, 检验基因总数=len(allg), 显著基因数=len(sig),
                         显著且在靶点集=a, 对照基因数=len(bg), 对照且在靶点集=c,
                         显著比例=round(a / max(len(sig), 1), 4), 对照比例=round(c / max(len(bg), 1), 4),
                         OR=round(float(orv), 3), CI95=f'{ci.low:.2f}-{ci.high:.2f}' if np.isfinite(ci.high) else f'{ci.low:.2f}-inf',
                         P=p, 靶点集基因数=len(S), 靶点集与对照集交集=len(S & allg),
                         最小可检出OR_80power=power_min_or(len(sig), len(bg), p0)))
        print(ROWS[-1])
E = pd.DataFrame(ROWS)
E.to_csv(f'{OUT}/enrichment.tsv', sep='\t', index=False)
print(E[['分析', '靶点集', '检验基因总数', '显著基因数', '显著且在靶点集', '显著比例', '对照比例', 'OR', 'CI95', 'P', '最小可检出OR_80power']].to_string())
# significant genes found in each target set
L = []
for lab, sig in {'TWAS': tw_sig, 'MAGMA': mg_sig}.items():
    for sname, S in SETS.items():
        for g in sorted(sig & S): L.append(dict(分析=lab, 靶点集=sname, gene=g))
pd.DataFrame(L).to_csv(f'{OUT}/significant_genes_in_target_sets.tsv', sep='\t', index=False)
pd.DataFrame(sorted(tw_sig), columns=['gene']).to_csv(f'{OUT}/twas_significant_genes.tsv', sep='\t', index=False)
pd.DataFrame(sorted(mg_sig), columns=['gene']).to_csv(f'{OUT}/magma_significant_genes.tsv', sep='\t', index=False)
