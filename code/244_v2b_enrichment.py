"""Target enrichment with per-indication phases for lymphoid malignancies (rule 185) and locus permutation
matched on the number of genes (rule 186). Output in results/druggable_pilot/v2b/."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from config import *

V1 = f'{RES}/druggable_pilot'; V2 = f'{V1}/v2'; OUT = f'{V1}/v2b'
os.makedirs(OUT, exist_ok=True)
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
TW = TW[TW.MHC == False].copy(); TW['g'] = TW.gene.astype(str).str.upper()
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
for lab, G in [('TWAS', assign_locus(TWg)), ('MAGMA', assign_locus(MGg))]:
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

pd.DataFrame(ROWS).to_csv(f'{OUT}/enrichment_v2b.tsv', sep='\t', index=False)
pd.DataFrame(PERM).to_csv(f'{OUT}/enrichment_v2b_locus_permutation.tsv', sep='\t', index=False)
pd.concat(DRAWS).to_csv(f'{OUT}/locus_permutation_draws.tsv.gz', sep='\t', index=False, compression='gzip')
print('\n完成', flush=True)
