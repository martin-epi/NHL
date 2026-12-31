"""Stratified LD score regression (rule 46): baseline (or baselineLD v2.3) + union of open peaks + one cell type; tau one-sided P from 200-block jackknife. Weighting follows ldsc (heteroskedasticity and w_ld; chi2 < max(0.001N, 80)). All cell types share the weights of the baseline+union model, so one cross-product matrix serves every model. usage: 82_sldsc.py NHL_EUR|CLL baseline|baselineLD"""
import sys, duckdb, numpy as np, pandas as pd, glob
from scipy.stats import norm, false_discovery_control as fdr
from config import *
tr, bl = sys.argv[1:3]; L = SW + '/1000G_ldscore'; B = f'{L}/sldsc_ref/1000G_EUR_Phase3_baseline/baseline.' if bl == 'baseline' else f'{L}/baselineLD_v2.3/baselineLD_v2.3/baselineLD.'; O = f'{RES}/interim/sldsc'
D, W, X, snp, M1, M2 = [], [], [], [], 0, 0
for c in range(1, 23):
    d = pd.read_csv(f'{B}{c}.l2.ldscore.gz', sep='\t'); z = np.load(f'{O}/ld_{c}.npz'); w = pd.read_csv(f'{L}/sldsc_ref/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']).set_index('SNP').L2
    ix = pd.Series(np.arange(len(z['snp'])), index=z['snp']); d = d[d.SNP.isin(w.index) & d.SNP.isin(ix.index)]; D.append(d.iloc[:, 3:].values.astype(np.float64)); X.append(z['ld'][ix.loc[d.SNP].values].astype(np.float64)); W.append(w.loc[d.SNP].values); snp += d.SNP.tolist(); M1 = M1 + np.array(open(f'{B}{c}.l2.M_5_50').read().split(), float); M2 = M2 + z['M550']
names = list(z['names']); nb = list(d.columns[3:]); D, X, W = np.vstack(D), np.vstack(X), np.concatenate(W); con = duckdb.connect(); S = pd.DataFrame({'rsid': snp, 'i': range(len(snp))}); con.register('S', S)
f = f'{RES}/meta/NHL_ALL_wide.parquet' if tr == 'NHL_EUR' else f'{U}/interim/subtypes_wide.parquet'; q = con.execute(f"select S.i, (beta_{tr}/se_{tr})**2 chi from S join '{f}' using(rsid) where isfinite(beta_{tr}) and se_{tr}>0 and not (chr=6 and pos between 25000000 and 34000000)").df().drop_duplicates('i').sort_values('i')
N = {'NHL_EUR': 58509, 'CLL': 19370.004079527618}[tr]; q = q[q.chi < max(80, .001 * N)]; i = q.i.values; y = q.chi.values; D, X, W = D[i], X[i], np.maximum(W[i], 1); ltot = np.maximum(D[:, 0], 1); Mt = M1[0]; nbk = 200; bk = np.array_split(np.arange(len(y)), nbk); print(tr, bl, 'SNPs', len(y), 'mean chi2', round(y.mean(), 4), 'baseline annots', len(nb), flush=True)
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
R = pd.DataFrame(R); R['P_bonf'] = (R.p * len(R)).clip(upper=1); R['FDR'] = fdr(R.p); R.sort_values('p').to_csv(f'{U}/annotation/sldsc_{tr}_{bl}.tsv', sep='\t', index=False); print(R.sort_values('p').head(14).to_string()); print('Bonf', (R.P_bonf < .05).sum(), 'FDR', (R.FDR < .05).sum(), 'of', len(R))
