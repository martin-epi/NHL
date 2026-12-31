"""Priority gene per locus (rule 45), ORA, HPA single-cell expression (rule 47), drug look-up (rule 48)."""
import pandas as pd, numpy as np, re
from scipy.stats import hypergeom, false_discovery_control as fdr
from config import *
M = pd.read_csv(f'{RES}/geneprio/gene_priority_master.tsv', sep='\t'); V = pd.read_csv(f'{RES}/annotation/variant_annotation.tsv', sep='\t'); E = pd.read_csv(f'{RES}/twas/eqtl_coloc_hits.tsv', sep='\t'); TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_significant.tsv', sep='\t'); TW = TW[~TW.MHC]
G = pd.read_csv(f'{RES}/ref/ensembl_genes.tsv', sep='\t', low_memory=False); G = G[G.chr.isin([str(i) for i in range(1, 23)])]; G = G[~G.sym.astype(str).isin(['BORCS8-MEF2B'])]; pc = set(G[G.biotype == 'protein_coding'].sym); mg = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t'); bg = mg[~mg.MHC]
AL = {'FLACC1': 'ALS2CR12', 'PRXL2B': 'FAM213B', 'MEF2B': 'MEF2B', 'SGF29': 'CCDC101', 'BORCS8': 'MEF2BNB'}; ent = dict(zip(bg.SYMBOL, bg.GENE)); eid = lambda g: ent.get(g) or ent.get(AL.get(g))
E = E[(E.panel == '主要') & (E.PP4 >= .8)]; R = []
for r in M.itertuples():
    c, p = map(int, r.locus.split(':')); v = V[(V.master == r.locus) & V.cs95 & (V.abf_pip >= .1) & V.protein_altering.notna()].sort_values('abf_pip', ascending=False); s1 = [x.split(':')[0] for x in ';'.join(v.protein_altering).split(';') if x]
    loc = V[V.master == r.locus].locus.iloc[0]; e = E[(E.region.str.extract(r'^(.*)_rs')[0] == loc.split('_rs')[0]) if (E.region.str.split('_rs').str[0] == loc.split('_rs')[0]).any() else [False] * len(E)].sort_values('PP4', ascending=False); s2 = [g for g in e.gene.drop_duplicates() if g in pc]; s2a = [g for g in e[e.PP4_p5e6 >= .8].gene.drop_duplicates() if g in pc]
    t = TW[(TW.CHR == c) & ((TW.P0 - p).abs() < 1e6)]; s3 = [g for g in t.sort_values('TWAS.P').gene.drop_duplicates() if g in pc or eid(g)]; s3a = [g for g in t[(t.joint == '独立') & t.loo_ok].sort_values('TWAS.P').gene.drop_duplicates() if g in pc]
    g4 = [(a, '*' in b) for a, b in re.findall(r'(\S+) \(([^)]*)\)', str(r.MAGMA_top3))]; s4 = [a for a, b in g4 if b]; near = 'NRROS' if 'NRROS' in r.nearest_gene else re.split(r'[ （/]', r.nearest_gene)[0]; near = near.replace('MEF2BNB-MEF2B', 'MEF2B')
    d = G[(G.chr == str(c)) & (G.biotype == 'protein_coding') & G.sym.notna()]; dist = np.maximum.reduce([d.start - p, p - d.end, np.zeros(len(d))]); n5 = d.sym.iloc[int(np.argmin(dist))]
    step, pick = next(((k, s[0]) for k, s in enumerate([s1, s2a, s3a, s4, [n5]], 1) if s)); al = list(dict.fromkeys(s1 + s2 + s3 + s4 + [n5, near])); R.append(dict(locus=r.locus, nearest=near, nearest_pc=n5, priority_gene=pick, rule=step, entrez=eid(pick), all_genes=';'.join(al)))
P = pd.DataFrame(R); P.to_csv(f'{RES}/geneprio/priority_gene_per_locus.tsv', sep='\t', index=False); print(P.to_string())
info = pd.read_csv(f'{RES}/interim/annot/gene_sets_info.tsv', sep='\t').set_index('SET'); U = set(bg.GENE); S = {}
for ln in open(f'{RES}/interim/annot/msigdb_sets.txt'): w = ln.split(); S[w[0]] = set(map(int, w[1:])) & U
rev = {v: k for k, v in ent.items()}; out = []
for nm, L in [('priority_one_per_locus', {eid(g) for g in P.priority_gene} - {None}), ('all_supported_genes', {eid(g) for x in P.all_genes for g in x.split(';')} - {None})]:
    L &= U; a = []; print(nm, len(L), 'genes in background', len(U), 'not mapped:', [g for g in (P.priority_gene if 'one' in nm else sorted({g for x in P.all_genes for g in x.split(';')})) if eid(g) is None])
    for k, s in S.items():
        if len(s) < 10: continue
        h = s & L; a.append(dict(list=nm, n_list=len(L), SET=k, DB=info.LIB[k], n_set=len(s), overlap=len(h), genes=';'.join(sorted(rev[x] for x in h)), P=hypergeom.sf(len(h) - 1, len(U), len(s), len(L))))
    a = pd.DataFrame(a); a['P_bonf'] = (a.P * len(a)).clip(upper=1); a['FDR'] = fdr(a.P); out.append(a); q = a.sort_values('P'); print('sets', len(a), 'Bonf', (a.P_bonf < .05).sum(), 'FDR', (a.FDR < .05).sum()); print(q.head(22)[['SET', 'n_set', 'overlap', 'genes', 'P', 'P_bonf', 'FDR']].to_string())
pd.concat(out).sort_values(['list', 'P']).query('overlap>0').to_csv(f'{RES}/geneprio/ora.tsv', sep='\t', index=False)
# HPA
H = pd.read_csv(f'{SW}/hpa/rna_single_cell_type.tsv', sep='\t'); IM = ['b-cells', 'plasma cells', 't-cells', 'nk-cells', 'innate lymphoid cells', 'thymocytes', 'monocytes', 'macrophages', 'kupffer cells', 'microglia', 'cdcs', 'pdcs', 'neutrophils', 'eosinophils', 'basophils', 'mast cells', 'hematopoietic stem cells', 'monocyte progenitors', 'fibroblasts', 'vascular endothelial cells', 'lymphatic endothelial cells', 'smooth muscle cells', 'vascular smooth muscle cells', 'pericytes', 'bone marrow mscs', 'medullary thymic epithelial cells']
W = H.pivot_table(index='Gene name', columns='Cell type', values='nCPM', aggfunc='mean'); gs = list(dict.fromkeys(list(P.priority_gene) + ['LTBR', 'TNFRSF14', 'FAS', 'CASP8', 'CD40', 'CD86', 'CD70', 'IL27', 'FUBP1', 'NRROS', 'CCND3', 'NFKB1'])); q = W.reindex(gs)
X = q[[c for c in IM if c in q]].copy(); X['highest_cell_type'] = q.idxmax(axis=1, skipna=True) if q.notna().all(axis=1).all() else [r.dropna().idxmax() if r.notna().any() else None for _, r in q.iterrows()]; X['max_nCPM'] = q.max(axis=1); X.to_csv(f'{RES}/annotation/hpa_single_cell_nCPM.tsv', sep='\t'); print(X[[c for c in ['b-cells', 'plasma cells', 't-cells', 'nk-cells', 'monocytes', 'macrophages', 'cdcs', 'pdcs', 'neutrophils', 'fibroblasts', 'vascular endothelial cells', 'smooth muscle cells', 'highest_cell_type', 'max_nCPM'] if c in X]].round(1).to_string())
