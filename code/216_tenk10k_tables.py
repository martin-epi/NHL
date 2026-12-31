"""final tables. twas/tenk10k_coloc_all.tsv.gz, tenk10k_coloc_hits.tsv, tenk10k_locus_summary.tsv, tenk10k_susie_overlap.tsv, tenk10k_not_testable.tsv, tenk10k_vs_step6.tsv"""
import glob, re, zipfile, numpy as np, pandas as pd
from config import *
O = f'{RES}/interim/tenk10k'; W = f'{RES}/twas'; B = ['B_naive', 'B_intermediate', 'B_memory', 'Plasmablast']; WEAK = ['CASP8', 'TERT', 'CCND3', 'RPS26', 'ATXN2', 'KLF2', 'MEF2B']
ge = pd.read_csv(f'{RES}/ref/ensembl_genes.tsv', sep='\t', dtype=str).drop_duplicates('id').set_index('id'); s6 = pd.read_csv(f'{W}/eqtl_coloc_all.tsv.gz', sep='\t'); s6['gid'] = s6.gene_id.str.split('.').str[0]; nm = ge.sym.dropna().to_dict(); nm.update({a: b for a, b in zip(s6.gid, s6.gene) if isinstance(b, str) and a not in nm})
L = pd.read_csv(f'{O}/leads.tsv', sep='\t').set_index('region'); d = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(f'{O}/coloc_*.tsv')], ignore_index=True); d['gene'] = d.gene_id.map(nm).fillna(d.gene_id); d['locus'] = d.region.str.split('_').str[0].replace('NRROS', '3q29').replace('IL27', '16p11.2'); d['panel'] = np.where(d.celltype.isin(B), '主要（B 细胞系）', '次要'); d['EUR_signal'] = np.where(d.locus.isin(WEAK), 'NHL_EUR 未达 5e-8', '')
def lab(x):
    if not np.isfinite(x.PP4): return '共有变异少于 50 个，未做' if x.note == '<50' else 'coloc 出错'
    if x.covers_lead != 1: return '窗口不覆盖信号，不能判断'
    if x.PP4 >= .8: return '支持' + ('' if x.PP4_p5e6 >= .8 else '（先验敏感）')
    if x.PP4 >= .5: return '提示'
    if x.PP3 >= .5: return '有 eQTL 但不是同一信号'
    if x.PP0 + x.PP1 >= .5: return '没有可检出的 eQTL，不能判断'
    return '不确定' + ('（GWAS 信号弱）' if x.PP2 >= .3 else '')
d['判断'] = [lab(x) for x in d.itertuples()]; LD = pd.read_csv(f'{O}/proxies.tsv', sep='\t'); ld = {w: LD[LD.which == w].drop_duplicates(['region', 'rsid']).set_index(['region', 'rsid']).r2.to_dict() for w in ('lead', 'EUR_lead')}      # r2>=0.1 only
for w in ld: d[f'best_shared_r2_{w}'] = [ld[w].get((a, b), '<0.1 或不在参考面板') if isinstance(b, str) else ('' if not np.isfinite(p) else '无 rsID') for a, b, p in zip(d.region, d.best_shared_snp, d.PP4)]
d = d.sort_values(['region', 'panel', 'PP4'], ascending=[True, False, False]); d.insert(0, 'locus', d.pop('locus')); d.insert(3, 'gene', d.pop('gene')); d.to_csv(f'{W}/tenk10k_coloc_all.tsv.gz', sep='\t', index=False, float_format='%.6g')
H = d[d.判断.str.startswith(('支持', '提示'))]; H.to_csv(f'{W}/tenk10k_coloc_hits.tsv', sep='\t', index=False, float_format='%.4g'); print(d.groupby('panel').判断.value_counts().to_string()); print(len(d), d.gene_id.nunique())
# failed genes, genes not tested in B-lineage cells
g = pd.read_csv(f'{O}/gene_level.tsv.gz', sep='\t', dtype=str); R0 = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); rr = pd.read_parquet(f'{O}/rerun.parquet')[['celltype', 'gene']].drop_duplicates(); rr = set(zip(rr.celltype, rr.gene)); F = []
have = set(zip(d.celltype, d.gene_id)); g['s'] = pd.to_numeric(g.gene.map(ge.start)); g['e'] = pd.to_numeric(g.gene.map(ge.end)); g['c'] = g.gene.map(ge.chr); raw = {(r.region, x.gene) for r in R0.itertuples() for x in g[(g.c == str(r.chr)) & (g.s <= r.end) & (g.e >= r.start)].drop_duplicates('gene').itertuples()} | set(zip(d.region, d.gene_id))
fl = g[g.ACAT_p == 'convergence_failure']
for r, q in raw:
    for c in fl[fl.gene == q].ct: F.append(dict(region=r, gene=nm.get(q, q), gene_id=q, celltype=c, rerun_available=(c, q) in rr, 说明='重跑后可用' if (c, q) in rr else '没收敛，不能判断'))
F = pd.DataFrame(F).drop_duplicates().sort_values(['region', 'gene']); F.to_csv(f'{W}/tenk10k_not_testable.tsv', sep='\t', index=False); print(F.to_string())
print('rerun genes used:', d[d.source == 'rerun'][['region', 'gene', 'celltype', 'PP4', '判断']].to_string())
# SuSiE overlap
P = pd.read_csv(f'{O}/proxies.tsv', sep='\t'); P = P[(P.r2 >= .8) & P.pos.notna()]; P['k'] = [f'{int(c)}:{int(p)}:{min(a, b)}:{max(a, b)}' for c, p, a, b in zip(P.chr, P.pos, P.a, P.b)]; z = zipfile.ZipFile(f'{RES}/external/tenk10k_v2/susie_summary.zip'); S = []
for n in z.namelist():
    if not n.endswith('.tsv') or '__' in n: continue
    s = pd.read_csv(z.open(n)); v = s.SNP.str.split(':', n=3, expand=True); s['k'] = v[0] + ':' + v[1] + ':' + np.minimum(v[2], v[3]) + ':' + np.maximum(v[2], v[3]); s['cs_size'] = s.groupby(['gene', 'Credible_Set']).SNP.transform('size'); S.append(s[s.k.isin(P.k)])
S = pd.concat(S).merge(P[['region', 'which', 'rsid', 'r2', 'k']], on='k'); S['gene_name'] = S.gene.map(nm).fillna(S.gene); S = S.sort_values('PIP', ascending=False).drop_duplicates(['region', 'which', 'gene', 'celltype', 'Credible_Set'])[['region', 'which', 'gene_name', 'gene', 'celltype', 'Credible_Set', 'cs_size', 'rsid', 'r2', 'PIP']].merge(d[['region', 'gene_id', 'celltype', 'PP4', '判断']], left_on=['region', 'gene', 'celltype'], right_on=['region', 'gene_id', 'celltype'], how='left').drop(columns='gene_id').sort_values(['region', 'gene_name', 'celltype']); S.to_csv(f'{W}/tenk10k_susie_overlap.tsv', sep='\t', index=False, float_format='%.4g'); print('susie', S.shape)
# one row per locus
def top(q): return '；'.join(f"{a}{'↑' if (x.direction > 0).all() else '↓' if (x.direction < 0).all() else '方向不一'}（{'、'.join(f'{c} {p:.2f}' + ('†' if p >= .8 and q5 < .8 else '') for c, p, q5 in zip(x.celltype, x.PP4, x.PP4_p5e6))}）" for a, x in sorted(q.groupby('gene'), key=lambda t: -t[1].PP4.max())) or '–'
Q = []
for r, l in L.iterrows():
    x = d[d.region == r]; c = x[x.covers_lead == 1]; b = c[c.celltype.isin(B)]; o = c[~c.celltype.isin(B)]; y = b.loc[b.PP4.idxmax()] if b.PP4.notna().any() else None; w = c.loc[c.PP4.idxmax()] if c.PP4.notna().any() else None
    Q.append(dict(region=r, locus=x.locus.iloc[0], lead=l.lead, lead_P_EUR=f'{l.lead_P_EUR:.1e}', EUR信号=x.EUR_signal.iloc[0], EUR_lead=l.EUR_locus_lead, 基因数=x.gene_id.nunique(), 窗口覆盖lead的基因数=c.gene_id.nunique(), 覆盖的基因细胞对数=int(c.PP4.notna().sum()), B细胞系_支持=top(b[b.PP4 >= .8]), B细胞系_提示=top(b[(b.PP4 >= .5) & (b.PP4 < .8)]), 其他细胞_支持=top(o[o.PP4 >= .8]), 其他细胞_提示=top(o[(o.PP4 >= .5) & (o.PP4 < .8)]), B细胞系最高=f'{y.gene} {y.celltype} {y.PP4:.2f}' if y is not None else '–', 全部最高=f'{w.gene} {w.celltype} {w.PP4:.2f}' if w is not None else '–'))
NT = {'LTBR': 'B 细胞中证据不足，作用的细胞类型仍待确认；4 种 B 细胞因表达过低未检验 LTBR，不是阴性', 'FAS': 'FAS 在 27 种细胞中都不支持（最高 0.37），CD14 单核细胞没收敛，不能判断；靶基因尚不能确定', 'CD70': '12 种支持的细胞中 11 种来自同一位点的另一信号 rs344583（与 lead 的 r2=0.07），不用来解释 lead；只有 dnT 指向 lead', 'CASP8': 'CASP8 基因只有 T/NK 细胞支持；B 细胞支持的是非编码基因 ENSG00000289698', 'DNAJB4': 'DNAJB4 与 FUBP1 并列'}      # rule 159
Q = pd.DataFrame(Q); Q['说明'] = Q.locus.map(NT).fillna(''); Q.to_csv(f'{W}/tenk10k_locus_summary.tsv', sep='\t', index=False); print(Q[['locus', '窗口覆盖lead的基因数', '覆盖的基因细胞对数', 'B细胞系_支持', '其他细胞_支持', '全部最高']].to_string())
# comparison with step 6 (max PP4 per locus x gene x group)
s6 = s6[s6.region.isin(L.index)]; s6['grp'] = np.where(s6.study.str.contains('T-cell|CD4|CD8|NK|Treg|Tfh'), 'T/NK', 'B/LCL/组织'); T = ['CD4', 'CD8', 'NK', 'Treg', 'MAIT', 'gdT', 'dnT', 'ILC']; c = d[(d.covers_lead == 1) & d.PP4.notna()].copy(); f = lambda q: q.loc[q.groupby(['region', 'gid']).PP4.idxmax()].set_index(['region', 'gid']); c['gid'] = c.gene_id; A = f(s6); C = f(c); M = A[['gene', 'study', 'PP4', 'PP3', 'direction']].join(C[['celltype', 'PP4', 'PP3', 'direction', '判断']], rsuffix='_10k', how='outer'); M['gene'] = [nm.get(i[1], i[1]) for i in M.index]
un = {(a, b) for a, b in zip(d.region, d.gene_id)}; M['比较'] = ['两边都支持' + ('' if a.direction == a.direction_10k else '，方向不同') if a.PP4 >= .8 and a.PP4_10k >= .8 else '第 6 步支持，TenK10K 不支持' if a.PP4 >= .8 and np.isfinite(a.PP4_10k) else ('第 6 步支持，TenK10K 窗口不覆盖信号' if i in un else '第 6 步支持，TenK10K 没有检验') if a.PP4 >= .8 else 'TenK10K 支持，第 6 步不支持' if a.PP4_10k >= .8 and np.isfinite(a.PP4) else 'TenK10K 支持，第 6 步没有数据' if a.PP4_10k >= .8 else '' for i, a in zip(M.index, M.itertuples())]
M = M[M.比较 != ''].reset_index().sort_values(['region', 'gene']); M.to_csv(f'{W}/tenk10k_vs_step6.tsv', sep='\t', index=False, float_format='%.4g'); print(M.比较.value_counts().to_string()); print(M[['region', 'gene', 'study', 'PP4', 'celltype', 'PP4_10k', '判断', '比较']].to_string())
