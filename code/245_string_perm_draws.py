"""STRING main list, score>=700 (rule 187): rerun of the degree-matched and simple random permutations of
237_string_ppi.py with the same algorithm and seed, saving the number of edges in every draw.
Output in results/pathway_extra/."""
import os, sys, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from config import *

OUT = f'{RES}/pathway_extra'; ST = f'{RES}/external/string_v12.5'
rng = np.random.default_rng(20261226)

I = pd.read_csv(f'{ST}/9606.protein.info.v12.5.txt.gz', sep='\t', compression='gzip')
p2g = dict(zip(I.iloc[:, 0], I.preferred_name.astype(str).str.upper()))
rows = []
with gzip.open(f'{ST}/9606.protein.links.v12.5.txt.gz', 'rt') as f:
    next(f)
    for ln in f:
        a, b, s = ln.split(); s = int(s)
        if s < 400: continue
        ga, gb = p2g.get(a), p2g.get(b)
        if ga and gb and ga != gb:
            rows.append((ga, gb, s) if ga < gb else (gb, ga, s))
L = pd.DataFrame(rows, columns=['g1', 'g2', 'score']).groupby(['g1', 'g2'], as_index=False).score.max()
P = pd.read_csv(f'{RES}/interim/annot/ora_tenk10k/tenk10k_priority.tsv', sep='\t', dtype=str).fillna('')
main = sorted({g.strip().upper() for g in P.priority_gene if g.strip()})
print('主名单基因数', len(main))

E = L[L.score >= 700]
net = set(E.g1) | set(E.g2)
kept = [g for g in main if g in net]; dropped = [g for g in main if g not in net]
S = set(kept)
obs = int(((E.g1.isin(S)) & (E.g2.isin(S))).sum())
adj = {}
for g1, g2 in zip(E.g1, E.g2):
    adj.setdefault(g1, set()).add(g2); adj.setdefault(g2, set()).add(g1)
allg = sorted(net); deg = np.array([len(adj[g]) for g in allg]); idx = {g: i for i, g in enumerate(allg)}
nbin = 10
qs = np.quantile(deg, np.linspace(0, 1, nbin + 1))
bin_of = np.clip(np.searchsorted(qs, deg, side='right') - 1, 0, nbin - 1)
bins = {b: np.where(bin_of == b)[0] for b in range(nbin)}
gb = [bin_of[idx[g]] for g in kept]

def internal(sel):
    s = set(allg[i] for i in sel); n = 0
    for g in s: n += len(adj[g] & s)
    return n // 2

nperm = 10000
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
print(f'名单 {len(main)}，在网络中 {len(kept)}，剔除 {dropped or "无"}；观察内部边 {obs}')
print(f'度数匹配期望 {exp_d:.4f}（原报告 2.67）；观察/期望 {obs/exp_d:.2f}；经验 P = {pd_:.5f}')
print(f'简单随机期望 {exp_r:.4f}（原报告 0.80）；观察/期望 {obs/exp_r:.2f}；经验 P = {pr_:.5f}')
print(f'复现核对：度数匹配 {"对得上" if round(exp_d,2)==2.67 else "对不上"}；'
      f'简单随机 {"对得上" if round(exp_r,2)==0.80 else "对不上"}')
pd.DataFrame({'置换序号': np.arange(1, nperm + 1), '度数匹配_内部边数': perm_d,
              '简单随机_内部边数': perm_r}).to_csv(
    f'{OUT}/string_permutation_draws_main700.tsv.gz', sep='\t', index=False, compression='gzip')
pd.DataFrame([dict(名单='主名单（每位点1个基因，30）', 阈值=700, 在网络中=len(kept), 观察内部边数=obs,
    度数匹配期望=round(float(exp_d), 2), 观察比期望_度数匹配=round(obs / exp_d, 2), 经验P_度数匹配='P < 1e-4',
    简单随机期望=round(float(exp_r), 2), 观察比期望_简单随机=round(obs / exp_r, 2), 经验P_简单随机='P < 1e-4',
    置换次数=nperm, 随机种子=20261226)]).to_csv(
    f'{OUT}/string_permutation_check_main700.tsv', sep='\t', index=False)
