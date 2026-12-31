"""Priority gene per locus and over-representation analysis, STRING network, stratified LDSC, auxiliary traits.

usage: python 08_pathways_network_heritability.py STEP [arguments]
STEP: priority_ora, string, sldsc_ldscore, sldsc, aux_traits, aux_ldsc_input
The comment above each step gives its input, output and arguments."""
import sys, os, re, gzip, json, time
import duckdb, pandas as pd, numpy as np
from scipy.stats import chi2, false_discovery_control as fdr, hypergeom, norm
from config import *
from loci_lib import lift
from traits import AUX_TRAITS, X, aux_neff
from ldsc_lib import NEFF as LDSC_NEFF

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('priority_ora', 'string', 'sldsc_ldscore', 'sldsc', 'aux_traits', 'aux_ldsc_input'): sys.exit(__doc__)

# ---------- priority_ora ----------
# Priority gene per locus (rule 45), ORA, HPA single-cell expression (rule 47), single-cell colocalisation evidence from TenK10K. Output interim/annot/ora_tenk10k/tenk10k_{priority,ora}.tsv.
if STEP == 'priority_ora':
    M = pd.read_csv(f'{RES}/geneprio/gene_priority_master.tsv', sep='\t'); V = pd.read_csv(f'{RES}/annotation/variant_annotation.tsv', sep='\t'); E = pd.read_csv(f'{RES}/twas/eqtl_coloc_hits.tsv', sep='\t'); TW = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_significant.tsv', sep='\t'); TW = TW[~TW.MHC]
    G = pd.read_csv(f'{RES}/ref/ensembl_genes.tsv', sep='\t', low_memory=False); G = G[G.chr.isin([str(i) for i in range(1, 23)])]; G = G[~G.sym.astype(str).isin(['BORCS8-MEF2B'])]; pc = set(G[G.biotype == 'protein_coding'].sym); mg = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t'); bg = mg[~mg.MHC]
    OG = f'{RES}/interim/annot/ora_tenk10k'; os.makedirs(OG, exist_ok=True)
    AL = {'FLACC1': 'ALS2CR12', 'PRXL2B': 'FAM213B', 'MEF2B': 'MEF2B', 'SGF29': 'CCDC101', 'BORCS8': 'MEF2BNB'}; ent = dict(zip(bg.SYMBOL, bg.GENE)); eid = lambda g: ent.get(g) or ent.get(AL.get(g))
    E = E[~E.study.str.contains('OneK1K')]      # single-cell evidence: TenK10K, not OneK1K
    TENK = pd.read_csv(f'{RES}/twas/tenk10k_coloc_all.tsv.gz', sep='\t'); TENK = TENK[TENK.panel.str.startswith('主要') & (TENK.covers_lead == 1) & (TENK.PP4 >= .8)].assign(panel='主要', study=lambda z: 'TenK10K ' + z.celltype)[['region', 'gene', 'study', 'panel', 'PP4', 'PP4_p5e6']]
    E = pd.concat([E, TENK], ignore_index=True)
    E = E[(E.panel == '主要') & (E.PP4 >= .8)]; R = []
    for r in M.itertuples():
        c, p = map(int, r.locus.split(':')); v = V[(V.master == r.locus) & V.cs95 & (V.abf_pip >= .1) & V.protein_altering.notna()].sort_values('abf_pip', ascending=False); s1 = [x.split(':')[0] for x in ';'.join(v.protein_altering).split(';') if x]
        loc = V[V.master == r.locus].locus.iloc[0]; e = E[(E.region.str.extract(r'^(.*)_rs')[0] == loc.split('_rs')[0]) if (E.region.str.split('_rs').str[0] == loc.split('_rs')[0]).any() else [False] * len(E)].sort_values('PP4', ascending=False); s2 = [g for g in e.gene.drop_duplicates() if g in pc]; s2a = [g for g in e[e.PP4_p5e6 >= .8].gene.drop_duplicates() if g in pc]
        t = TW[(TW.CHR == c) & ((TW.P0 - p).abs() < 1e6)]; s3 = [g for g in t.sort_values('TWAS.P').gene.drop_duplicates() if g in pc or eid(g)]; s3a = [g for g in t[(t.joint == '独立') & t.loo_ok].sort_values('TWAS.P').gene.drop_duplicates() if g in pc]
        g4 = [(a, '*' in b) for a, b in re.findall(r'(\S+) \(([^)]*)\)', str(r.MAGMA_top3))]; s4 = [a for a, b in g4 if b]; near = 'NRROS' if 'NRROS' in r.nearest_gene else re.split(r'[ （/]', r.nearest_gene)[0]; near = near.replace('MEF2BNB-MEF2B', 'MEF2B')
        d = G[(G.chr == str(c)) & (G.biotype == 'protein_coding') & G.sym.notna()]; dist = np.maximum.reduce([d.start - p, p - d.end, np.zeros(len(d))]); n5 = d.sym.iloc[int(np.argmin(dist))]
        step, pick = next(((k, s[0]) for k, s in enumerate([s1, s2a, s3a, s4, [n5]], 1) if s)); al = list(dict.fromkeys(s1 + s2 + s3 + s4 + [n5, near])); R.append(dict(locus=r.locus, nearest=near, nearest_pc=n5, priority_gene=pick, rule=step, entrez=eid(pick), all_genes=';'.join(al)))
    P = pd.DataFrame(R); P.to_csv(f'{OG}/tenk10k_priority.tsv', sep='\t', index=False); print(P.to_string())
    info = pd.read_csv(f'{RES}/interim/annot/gene_sets_info.tsv', sep='\t').set_index('SET'); U = set(bg.GENE); S = {}
    for ln in open(f'{RES}/interim/annot/msigdb_sets.txt'): w = ln.split(); S[w[0]] = set(map(int, w[1:])) & U
    rev = {v: k for k, v in ent.items()}; out = []
    for nm, L in [('priority_one_per_locus', {eid(g) for g in P.priority_gene} - {None}), ('all_supported_genes', {eid(g) for x in P.all_genes for g in x.split(';')} - {None})]:
        L &= U; a = []; print(nm, len(L), 'genes in background', len(U), 'not mapped:', [g for g in (P.priority_gene if 'one' in nm else sorted({g for x in P.all_genes for g in x.split(';')})) if eid(g) is None])
        for k, s in S.items():
            if len(s) < 10: continue
            h = s & L; a.append(dict(list=nm, n_list=len(L), SET=k, DB=info.LIB[k], n_set=len(s), overlap=len(h), genes=';'.join(sorted(rev[x] for x in h)), P=hypergeom.sf(len(h) - 1, len(U), len(s), len(L))))
        a = pd.DataFrame(a); a['P_bonf'] = (a.P * len(a)).clip(upper=1); a['FDR'] = fdr(a.P); out.append(a); q = a.sort_values('P'); print('sets', len(a), 'Bonf', (a.P_bonf < .05).sum(), 'FDR', (a.FDR < .05).sum()); print(q.head(22)[['SET', 'n_set', 'overlap', 'genes', 'P', 'P_bonf', 'FDR']].to_string())
    pd.concat(out).sort_values(['list', 'P']).query('overlap>0').to_csv(f'{OG}/tenk10k_ora.tsv', sep='\t', index=False)
    # HPA
    H = pd.read_csv(f'{SW}/hpa/rna_single_cell_type.tsv', sep='\t'); IM = ['b-cells', 'plasma cells', 't-cells', 'nk-cells', 'innate lymphoid cells', 'thymocytes', 'monocytes', 'macrophages', 'kupffer cells', 'microglia', 'cdcs', 'pdcs', 'neutrophils', 'eosinophils', 'basophils', 'mast cells', 'hematopoietic stem cells', 'monocyte progenitors', 'fibroblasts', 'vascular endothelial cells', 'lymphatic endothelial cells', 'smooth muscle cells', 'vascular smooth muscle cells', 'pericytes', 'bone marrow mscs', 'medullary thymic epithelial cells']
    W = H.pivot_table(index='Gene name', columns='Cell type', values='nCPM', aggfunc='mean'); gs = list(dict.fromkeys(list(P.priority_gene) + ['LTBR', 'TNFRSF14', 'FAS', 'CASP8', 'CD40', 'CD86', 'CD70', 'IL27', 'FUBP1', 'NRROS', 'CCND3', 'NFKB1'])); q = W.reindex(gs)
    X = q[[c for c in IM if c in q]].copy(); X['highest_cell_type'] = q.idxmax(axis=1, skipna=True) if q.notna().all(axis=1).all() else [r.dropna().idxmax() if r.notna().any() else None for _, r in q.iterrows()]; X['max_nCPM'] = q.max(axis=1); X.to_csv(f'{RES}/annotation/hpa_single_cell_nCPM.tsv', sep='\t'); print(X[[c for c in ['b-cells', 'plasma cells', 't-cells', 'nk-cells', 'monocytes', 'macrophages', 'cdcs', 'pdcs', 'neutrophils', 'fibroblasts', 'vascular endothelial cells', 'smooth muscle cells', 'highest_cell_type', 'max_nCPM'] if c in X]].round(1).to_string())

# ---------- string ----------
# STRING v12.5 protein interactions and interaction enrichment (rules 179-182). Output in results/pathway_extra/.
if STEP == 'string':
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

# ---------- sldsc_ldscore ----------
# Partitioned LD scores for GSE118189 immune ATAC annotations (rule 46): 1000G EUR Phase3 (489), hg19, 1 cM window, all SNPs in the .bim, regression SNPs = baseline SNP list. usage: 08_pathways_network_heritability.py sldsc_ldscore CHR...
if STEP == 'sldsc_ldscore':
    L = SW + '/1000G_ldscore/sldsc_ref'; O = f'{RES}/interim/sldsc'; os.makedirs(O, exist_ok=True); E = ROOT + '/external'
    def peaks():
        f = f'{E}/GSE118189/GSE118189_ATAC_counts.txt.gz'; h = gzip.open(f, 'rt').readline().rstrip('\n').split('\t'); d = pd.read_csv(f, sep='\t', skiprows=1, header=None, index_col=0, dtype={i + 1: np.int32 for i in range(len(h))})
        x = d.index.to_series().str.extract(r'^chr(\w+)_(\d+)_(\d+)$'); cpm = d.values / d.values.sum(0) * 1e6; ct = pd.Series(h).str.replace(r'^\d+-', '', regex=True); P = pd.DataFrame({'chr': x[0].values, 's': x[1].astype(float).values, 'e': x[2].astype(float).values})
        for t in sorted(ct.unique()): P[t] = (cpm[:, (ct == t).values] >= 2).mean(1) >= .5
        P = P[P.chr.isin([str(i) for i in range(1, 23)])]; P.iloc[:, 3:] = P.iloc[:, 3:].astype(bool); return P
    def lift_back(f):      # GRCh38 DNase peaks -> hg19 through the liftover of all bim positions (point query on GRCh38)
        d = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 2]); d[0] = d[0].str.replace('chr', ''); return d
    if argv[1] == 'peaks': P = peaks(); P.to_parquet(f'{O}/peaks.parquet'); print(P.iloc[:, 3:].sum().to_string()); sys.exit()
    P = pd.read_parquet(f'{O}/peaks.parquet'); C = list(P.columns[3:]); DN = {'ENCODE_Bcell_DNase': lift_back(f'{E}/ENCSR891VOV/ENCFF245RKH.bed.gz'), 'ENCODE_GC_Bcell_DNase': lift_back(f'{E}/ENCSR000EIZ/ENCFF873DEI.bed.gz')}
    for c in argv[1:]:
        if os.path.exists(f'{O}/ld_{c}.npz'): continue
        t0 = time.time(); b = pd.read_csv(f'{L}/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim', sep='\t', header=None, names=['c', 'snp', 'cm', 'bp', 'a1', 'a2']); M = len(b); n = 489; bp = b.bp.values
        A = np.zeros((M, len(C) + 4), np.float32); A[:, 0] = 1; p = P[P.chr == c].sort_values('s'); s, e = p.s.values, p.e.values; j = np.searchsorted(s, bp, 'left') - 1; ok = (j >= 0) & (bp <= e[np.maximum(j, 0)])      # consensus peaks do not overlap; 0-based half-open
        A[ok, 2:2 + len(C)] = p[C].values[j[ok]]; A[:, 1] = A[:, 2:2 + len(C)].max(1); p38, _ = lift(np.full(M, c), bp)
        for i, d in enumerate(DN.values()):
            q = d[d[0] == c].sort_values(1); m = np.maximum.accumulate(q[2].values); j = np.searchsorted(q[1].values, p38, 'left') - 1; A[:, 2 + len(C) + i] = (j >= 0) & (p38 > 0) & (p38 <= m[np.maximum(j, 0)])
        fr = pd.read_csv(f'{L}/1000G_Phase3_frq/1000G.EUR.QC.{c}.frq', sep=r'\s+', usecols=['MAF']).MAF.values; assert len(fr) == M; M550 = A[fr > .05].sum(0); Mall = A.sum(0)
        raw = np.fromfile(f'{L}/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bed', np.uint8)[3:].reshape(M, -1); LUT = np.array([[2, np.nan, 1, 0][(v >> k) & 3] for v in range(256) for k in (0, 2, 4, 6)], np.float32).reshape(256, 4)
        def G(i, k):
            x = LUT[raw[i:k]].reshape(k - i, -1)[:, :n]; mu = np.nanmean(x, 1, keepdims=True); x = np.where(np.isnan(x), 0, x - mu); sd = np.sqrt((x * x).mean(1, keepdims=True)); return x / np.where(sd > 0, sd, 1)
        reg = pd.read_csv(f'{L}/1000G_EUR_Phase3_baseline/baseline.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'baseL2']); ix = pd.Series(np.arange(M), index=b.snp).loc[reg.SNP].values; cm = b.cm.values; lo = np.searchsorted(cm, cm - 1, 'left'); hi = np.searchsorted(cm, cm + 1, 'right')
        R = np.zeros((len(ix), A.shape[1])); B = 1000; blk = {}
        for i in range(0, len(ix), 500):
            I = ix[i:i + 500]; X = LUT[raw[I]].reshape(len(I), -1)[:, :n]; mu = np.nanmean(X, 1, keepdims=True); X = np.where(np.isnan(X), 0, X - mu); X /= np.sqrt((X * X).mean(1, keepdims=True)); l, h = lo[I[0]], hi[I[-1]]; k0, k1 = l // B, (h - 1) // B
            for k in [y for y in blk if y < k0]: del blk[k]
            for k in range(k0, k1 + 1):
                if k not in blk: blk[k] = G(k * B, min((k + 1) * B, M))
                r2 = (X @ blk[k].T / n)**2; r2 -= (1 - r2) / (n - 2); g = np.arange(k * B, min((k + 1) * B, M)); r2 *= (g >= lo[I][:, None]) & (g < hi[I][:, None]); R[i:i + 500] += r2 @ A[g]
        np.savez(f'{O}/ld_{c}.npz', snp=reg.SNP.values.astype(str), ld=R.astype(np.float32), M=Mall, M550=M550, names=np.array(['base', 'union'] + C + list(DN))); print(c, M, len(ix), 'r with official base', round(np.corrcoef(R[:, 0], reg.baseL2)[0, 1], 5), 'max abs diff', round(float(np.abs(R[:, 0] - reg.baseL2).max()), 2), round(time.time() - t0), 's', flush=True)

# ---------- sldsc ----------
# Stratified LD score regression (rule 46): baseline (or baselineLD v2.3) + union of open peaks + one cell type; tau one-sided P from 200-block jackknife. Weighting follows ldsc (heteroskedasticity and w_ld; chi2 < max(0.001N, 80)). All cell types share the weights of the baseline+union model, so one cross-product matrix serves every model. usage: 08_pathways_network_heritability.py sldsc NHL_EUR|CLL baseline|baselineLD
if STEP == 'sldsc':
    tr, bl = argv[1:3]; L = SW + '/1000G_ldscore'; B = f'{L}/sldsc_ref/1000G_EUR_Phase3_baseline/baseline.' if bl == 'baseline' else f'{L}/baselineLD_v2.3/baselineLD_v2.3/baselineLD.'; O = f'{RES}/interim/sldsc'
    D, W, X, snp, M1, M2 = [], [], [], [], 0, 0
    for c in range(1, 23):
        d = pd.read_csv(f'{B}{c}.l2.ldscore.gz', sep='\t'); z = np.load(f'{O}/ld_{c}.npz'); w = pd.read_csv(f'{L}/sldsc_ref/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']).set_index('SNP').L2
        ix = pd.Series(np.arange(len(z['snp'])), index=z['snp']); d = d[d.SNP.isin(w.index) & d.SNP.isin(ix.index)]; D.append(d.iloc[:, 3:].values.astype(np.float64)); X.append(z['ld'][ix.loc[d.SNP].values].astype(np.float64)); W.append(w.loc[d.SNP].values); snp += d.SNP.tolist(); M1 = M1 + np.array(open(f'{B}{c}.l2.M_5_50').read().split(), float); M2 = M2 + z['M550']
    names = list(z['names']); nb = list(d.columns[3:]); D, X, W = np.vstack(D), np.vstack(X), np.concatenate(W); con = duckdb.connect(); S = pd.DataFrame({'rsid': snp, 'i': range(len(snp))}); con.register('S', S)
    f = f'{RES}/meta/NHL_ALL_wide.parquet' if tr == 'NHL_EUR' else f'{RES}/interim/subtypes_wide.parquet'; q = con.execute(f"select S.i, (beta_{tr}/se_{tr})**2 chi from S join '{f}' using(rsid) where isfinite(beta_{tr}) and se_{tr}>0 and not (chr=6 and pos between 25000000 and 34000000)").df().drop_duplicates('i').sort_values('i')
    N = {'NHL_EUR': 58509, 'CLL': NEFF_SUB['CLL_META']}[tr]; q = q[q.chi < max(80, .001 * N)]; i = q.i.values; y = q.chi.values; D, X, W = D[i], X[i], np.maximum(W[i], 1); ltot = np.maximum(D[:, 0], 1); Mt = M1[0]; nbk = 200; bk = np.array_split(np.arange(len(y)), nbk); print(tr, bl, 'SNPs', len(y), 'mean chi2', round(y.mean(), 4), 'baseline annots', len(nb), flush=True)
    def solve(H, v, sc, idx):
        h, u = H[:, idx][:, :, idx], v[:, idx]; t = np.linalg.solve(h.sum(0), u.sum(0)); J = np.array([np.linalg.solve(h.sum(0) - h[k], u.sum(0) - u[k]) for k in range(nbk)]) / sc[idx]; return t / sc[idx], (nbk - 1) / nbk * ((J - J.mean(0)).T @ (J - J.mean(0)))
    K = D.shape[1]; A = np.column_stack([D * N, X[:, 1:] * N, np.ones(len(y))]); del D; sc = np.abs(A).mean(0); sc[sc == 0] = 1; A /= sc; MM = np.concatenate([M1, M2[1:]]); last = A.shape[1] - 1; base = np.append(np.arange(K), last); un = np.append(np.arange(K + 1), last)
    h, a = min(max(Mt * (y.mean() - 1) / (N * ltot.mean()), 0), 1), 1.
    for it in range(3):
        w = 1 / (W * 2 * (a + N * h * ltot / Mt)**2); H = np.array([(A[b] * w[b][:, None]).T @ A[b] for b in bk]); v = np.array([(A[b] * w[b][:, None]).T @ y[b] for b in bk]); m = un if it else base; t = np.linalg.solve(H.sum(0)[np.ix_(m, m)], v.sum(0)[m]) / sc[m]; h = float(np.clip(MM[m[:-1]] @ t[:-1], 0, 1)); a = t[-1]
    t, V = solve(H, v, sc, base); print('h2(obs)', round(MM[:K] @ t[:-1], 4), 'SE', round(np.sqrt(MM[:K] @ V[:-1, :-1] @ MM[:K]), 4), 'intercept', round(t[-1], 4)); t, V = solve(H, v, sc, un); print('union tau z', round(t[-2] / np.sqrt(V[-2, -2]), 2)); R = []
    for k, n in list(enumerate(names))[2:]:
        m = np.append(np.arange(K + 1), [K + k - 1, last]); t, V = solve(H, v, sc, m); se = np.sqrt(V[-2, -2]); p = M2[k] / Mt; h2 = MM[m[:-1]] @ t[:-1]; m0 = np.append(np.arange(K), [K + k - 1, last]); t0, V0 = solve(H, v, sc, m0)
        R.append(dict(trait=tr, baseline=bl, annotation=n, prop_snps=p, tau=t[-2], tau_se=se, tau_star=t[-2] * Mt * np.sqrt(p * (1 - p)) / h2, z=t[-2] / se, p=norm.sf(t[-2] / se), z_without_union=t0[-2] / np.sqrt(V0[-2, -2])))
    R = pd.DataFrame(R); R['P_bonf'] = (R.p * len(R)).clip(upper=1); R['FDR'] = fdr(R.p); R.sort_values('p').to_csv(f'{RES}/annotation/sldsc_{tr}_{bl}.tsv', sep='\t', index=False); print(R.sort_values('p').head(14).to_string()); print('Bonf', (R.P_bonf < .05).sum(), 'FDR', (R.FDR < .05).sum(), 'of', len(R))

# ---------- aux_traits ----------
# Extract one auxiliary trait: read-only raw file -> SNVs shared with NHL_EUR_noUKB and 1000G. usage: 08_pathways_network_heritability.py aux_traits NAME
if STEP == 'aux_traits':
    n = argv[1]; f, c, bld, *_ = AUX_TRAITS[n]; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{RES}/interim/mt/tmp_{n}'")
    f = f.replace("'", "''"); q = lambda e: X.format(e) if e != 'NULL' and '(' not in e else e
    con.execute(f"""create table t as select try_cast({c['chr']} as int)::tinyint chr, try_cast({c['pos']} as int) pos, upper({c['ea']}) ea, upper({c['oa']}) oa, {q(c['af'])}::float af, ({q(c['b'])})::double beta, ({q(c['s'])})::double se, {q(c['p'])} p, ({q(c['info'])})::float info
      from read_csv('{f}', delim='\t', header=true, all_varchar=true) where length({c['ea']})=1 and length({c['oa']})=1 and try_cast({c['chr']} as int) between 1 and 22 and ({c['af']} is null or (try_cast({c['af']} as double)>0.01 and try_cast({c['af']} as double)<0.99))""")
    r = dict(trait=n, neff=aux_neff(n), n_autosomal_snv_maf01=con.execute('select count(*) from t').fetchone()[0])
    con.execute(f"create table r as select w.chr,w.pos,r.pos37,w.a,w.b,r.rsid,r.af_EUR from '{RES}/meta/NHL_ALL_wide.parquet' w join '{RES}/ref/ref1kg.parquet' r using(chr,pos,a,b) where isfinite(w.beta_EURLOO_NHL_UKB_EUR) and length(a)=1 and length(b)=1 and r.af_EUR between 0.01 and 0.99 qualify count(*) over (partition by w.chr,w.pos,a,b)=1")
    m = {k: con.execute(f"select count(*) from t join r on t.chr=r.chr and t.pos=r.{v} and least(ea,oa)=r.a and greatest(ea,oa)=r.b").fetchone()[0] for k, v in ((37, 'pos37'), (38, 'pos'))}
    r.update(match37=m[37], match38=m[38]); B = max(m, key=m.get); assert bld in (None, B), m; r['build'] = B; r['n_ref_nhl'] = con.execute('select count(*) from r').fetchone()[0]
    con.execute(f"""create table o as select r.chr,r.pos,r.a,r.b,r.rsid,r.af_EUR, if(ea=r.b,t.af,1-t.af) af, if(ea=r.b,1,-1)*{'beta' if n=='SLE' else 'beta/se'} z, info, if(p>0, -log10(p), null) nlp_file, se
      from t join r on t.chr=r.chr and t.pos=r.{'pos37' if B==37 else 'pos'} and least(ea,oa)=r.a and greatest(ea,oa)=r.b where {'p between 0 and 1' if n=='SLE' else 'se>0 and isfinite(beta)'} and (info is null or info>=0.6)
      qualify row_number() over (partition by r.chr,r.pos,r.a,r.b order by info desc nulls last, se)=1""")
    d = con.execute('select * from o order by chr,pos').df()
    if n == 'SLE':   # OR is rounded to 2 decimals: OR=1.00 rows have SE=0 and must not be dropped (would inflate lambda). |z| from P, sign from log OR; OR=1.00 -> seeded random sign; OR missing -> P only
        a = norm.isf(10**-d.nlp_file / 2); rs = np.random.default_rng(1).choice([-1, 1], len(d)); sg = np.where(d.z == 0, rs, np.sign(d.z)); r.update(n_OR1=int((d.z == 0).sum()), n_OR_missing=int(d.z.isna().sum())); mis = d.z.isna(); d['z'] = a * np.where(mis, 1, sg)
    d['nlp'] = -(norm.logsf(d.z.abs()) + np.log(2)) / np.log(10); k = d.nlp_file.notna() & (d.nlp_file < 250)
    r.update(n_final=len(d), n_p_zero=int(d.nlp_file.isna().sum()), corr_nlp_z_vs_file=np.corrcoef(d.nlp[k], d.nlp_file[k])[0, 1], n_nlp_diff_gt0_3=int((abs(d.nlp - d.nlp_file)[k] > .3).sum()), lambda_file_p=chi2.isf(10**-d.nlp_file[k].median(), 1) / .4549364, lambda_z=(d.z**2).median() / .4549364, n_gws=int((d.nlp > 7.30103).sum()), info_min=d['info'].min())
    if d.af.notna().any(): r.update(af_corr=d.af.corr(d.af_EUR), n_afdiff02=int(((d.af - d.af_EUR).abs() > .2).sum())); pal = d.a.isin(['A']) & (d.b == 'T') | (d.a == 'C') & (d.b == 'G'); r['pal_afdiff02'] = int((pal & ((d.af - d.af_EUR).abs() > .2)).sum())
    d['nlp'] = d.nlp_file.where(k, d.nlp); d['nlp'] = d.nlp.fillna(0)   # test P as published; |z| only where the file underflows
    if n == 'SLE': d.loc[mis, 'z'] = np.nan
    d[['chr', 'pos', 'a', 'b', 'rsid', 'af', 'z', 'nlp']].to_parquet(f'{RES}/interim/mt/{n}.parquet')
    json.dump(r, open(f'{RES}/mt/qc/{n}.json', 'w'), default=float, indent=1); print(r)

# ---------- aux_ldsc_input ----------
# LDSC input (HapMap3, MHC removed). usage: 08_pathways_network_heritability.py aux_ldsc_input TRAIT...
if STEP == 'aux_ldsc_input':
    con = duckdb.connect(); con.execute("set threads=4; set enable_progress_bar=false")
    for n in argv[1:]:
        if n.startswith('NHL'): src, z, N = f'{RES}/meta/NHL_ALL_wide.parquet', {'NHL_EUR': 'beta_NHL_EUR/se_NHL_EUR', 'NHL_EUR_noUKB': 'beta_EURLOO_NHL_UKB_EUR/se_EURLOO_NHL_UKB_EUR'}[n], LDSC_NEFF[n]
        else: src, z, N = f'{RES}/interim/mt/{n}.parquet', 'z', aux_neff(n)
        con.execute(f"copy (select rsid SNP, b A1, a A2, {z} Z, {N} N from '{src}' w semi join (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) h on w.rsid=h.SNP where isfinite({z}) and length(a)=1 and length(b)=1 and not (chr=6 and pos between 25000000 and 34000000)) to '{RES}/interim/mt/{n}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)"); print(n, N, flush=True)
