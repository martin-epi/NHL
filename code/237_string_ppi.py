"""STRING v12.5 protein interactions and interaction enrichment (rules 179-182). Output in results/pathway_extra/."""
import os, sys, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from config import *

OUT = f'{RES}/pathway_extra'
ST = f'{RES}/external/string_v12.5'
rng = np.random.default_rng(20261226)
os.makedirs(OUT, exist_ok=True)

# protein -> gene symbol
I = pd.read_csv(f'{ST}/9606.protein.info.v12.5.txt.gz', sep='\t', compression='gzip')
p2g = dict(zip(I.iloc[:, 0], I.preferred_name.astype(str).str.upper()))
print('STRING 蛋白数', len(p2g))

# edges (>=400 kept here, thresholds applied later)
rows = []
with gzip.open(f'{ST}/9606.protein.links.v12.5.txt.gz', 'rt') as f:
    next(f)
    for ln in f:
        a, b, s = ln.split()
        s = int(s)
        if s < 400: continue
        ga, gb = p2g.get(a), p2g.get(b)
        if ga and gb and ga != gb:
            rows.append((ga, gb, s) if ga < gb else (gb, ga, s))
L = pd.DataFrame(rows, columns=['g1', 'g2', 'score']).groupby(['g1', 'g2'], as_index=False).score.max()
print('基因层面的边（score>=400）', len(L))

O = pd.read_csv(f'{RES}/geneprio/ora_gene_choice_submission.tsv', sep='\t', dtype=str).fillna('')
main_sub = [g.strip().upper() for g in O['ORA所用基因'] if g.strip() and '区域' not in g]
sens_sub = sorted({g.strip().upper() for s in O['敏感性名单的基因'] for g in str(s).split(';') if g.strip() and '多个基因' not in g})
P = pd.read_csv(f'{RES}/interim/annot/ora_tenk10k/tenk10k_priority.tsv', sep='\t', dtype=str).fillna('')
main = sorted({g.strip().upper() for g in P.priority_gene if g.strip()})
sens = sorted({g.strip().upper() for x in P.all_genes for g in str(x).split(';') if g.strip() and g.strip().upper() != '16P11.2'})
print('更正后：主名单', len(main), '敏感性名单', len(sens), '| 投稿版口径：主名单', len(main_sub), '敏感性', len(sens_sub))

def analyse(E, label, genes, nperm=10000, nbin=10):
    net = set(E.g1) | set(E.g2)
    kept = [g for g in genes if g in net]
    dropped = [g for g in genes if g not in net]
    S = set(kept)
    obs = int(((E.g1.isin(S)) & (E.g2.isin(S))).sum())
    # adjacency list and degree
    adj = {}
    for g1, g2 in zip(E.g1, E.g2):
        adj.setdefault(g1, set()).add(g2); adj.setdefault(g2, set()).add(g1)
    allg = sorted(net)
    deg = np.array([len(adj[g]) for g in allg])
    idx = {g: i for i, g in enumerate(allg)}
    # equal-frequency degree bins
    qs = np.quantile(deg, np.linspace(0, 1, nbin + 1))
    bin_of = np.clip(np.searchsorted(qs, deg, side='right') - 1, 0, nbin - 1)
    bins = {b: np.where(bin_of == b)[0] for b in range(nbin)}
    gb = [bin_of[idx[g]] for g in kept]

    def internal(sel):
        s = set(allg[i] for i in sel); n = 0
        for g in s:
            n += len(adj[g] & s)
        return n // 2

    perm_d, perm_r = np.empty(nperm, int), np.empty(nperm, int)
    allidx = np.arange(len(allg))
    for i in range(nperm):
        sel = []
        for b in gb:
            pool = bins[b]
            while True:
                c = int(rng.choice(pool))
                if c not in sel: sel.append(c); break
        perm_d[i] = internal(sel)
        perm_r[i] = internal(rng.choice(allidx, size=len(kept), replace=False))
    exp_d, exp_r = perm_d.mean(), perm_r.mean()
    pd_ = (int((perm_d >= obs).sum()) + 1) / (nperm + 1)
    pr_ = (int((perm_r >= obs).sum()) + 1) / (nperm + 1)
    mean_deg = float(np.mean([len(adj[g]) for g in kept])) if kept else np.nan
    print(f'{label}: 名单 {len(genes)}，在网络中 {len(kept)}，剔除 {len(dropped)} ({",".join(dropped) or "无"})；'
          f'内部边 {obs}；平均度数 {mean_deg:.1f}（全网 {deg.mean():.1f}）；'
          f'度数匹配期望 {exp_d:.2f} P={pd_:.4f}；简单随机期望 {exp_r:.2f} P={pr_:.4f}')
    return dict(网络=label, 名单基因数=len(genes), 在网络中=len(kept), 剔除基因=';'.join(dropped),
                观察内部边数=obs, 名单平均度数=round(mean_deg, 1), 全网平均度数=round(float(deg.mean()), 1),
                度数匹配期望=round(float(exp_d), 2), 观察比期望_度数匹配=round(obs / exp_d, 2) if exp_d > 0 else np.nan,
                经验P_度数匹配=pd_, 简单随机期望=round(float(exp_r), 2),
                观察比期望_简单随机=round(obs / exp_r, 2) if exp_r > 0 else np.nan, 经验P_简单随机=pr_)

R = []
for thr, tag in [(700, '主分析 score>=700'), (400, '敏感性 score>=400')]:
    E = L[L.score >= thr]
    print(f'\n--- {tag}：边 {len(E)} ---')
    for lab, gl in [('主名单（每位点1个基因，更正后30）', main), ('敏感性名单（更正后69）', sens), ('主名单（投稿版口径29）', main_sub), ('敏感性名单（投稿版口径54）', sens_sub)]:
        r = analyse(E, f'{tag} | {lab}', gl)
        r['名单'] = lab; r['阈值'] = thr
        R.append(r)
D = pd.DataFrame(R)
D.to_csv(f'{OUT}/string_interaction_enrichment.tsv', sep='\t', index=False)
# edges within the gene list, main network
E7 = L[L.score >= 700]; S = set(g for g in main if g in set(E7.g1) | set(E7.g2))
E7[(E7.g1.isin(S)) & (E7.g2.isin(S))].to_csv(f'{OUT}/string_edges_main_list.tsv', sep='\t', index=False)
S2 = set(g for g in sens if g in set(E7.g1) | set(E7.g2))
E7[(E7.g1.isin(S2)) & (E7.g2.isin(S2))].to_csv(f'{OUT}/string_edges_sensitivity_list.tsv', sep='\t', index=False)
print('\n', D.to_string(index=False))
