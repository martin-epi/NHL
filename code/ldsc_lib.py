"""LDSC intercept / h2 (Bulik-Sullivan two-step estimator, HapMap3, MHC removed, 200-block jackknife). usage: ldsc_lib.py NAME [parquet betacol secol anc ncase ncontrol]
EUR: 1000G EUR scores. EAS: 1000G EAS baselineLD base annotation as regressor, hm3 noMHC scores as weights. AFR: not run (no suitable admixed reference)."""
import sys, json, duckdb, numpy as np, pandas as pd
from config import *
SPEC = {k: (f'{RES}/interim/qc/{k}.parquet', 'beta', 'se', v[2], v[3], v[4]) for k, v in F.items()}
for n in ('NHL_EUR', 'NHL_EAS', 'SPLIT_US', 'SPLIT_FIUK'):
    L = META.get(n) or {'SPLIT_US': ['NHL_MVP_EUR', 'NHL_MGI_EUR'], 'SPLIT_FIUK': ['NHL_FINNGEN_EUR', 'NHL_UKB_EUR']}[n]
    SPEC[n] = (f'{RES}/meta/NHL_ALL_wide.parquet', f'beta_{n}', f'se_{n}', 'EAS' if n.endswith('EAS') else 'EUR', sum(F[s][3] for s in L), sum(F[s][4] for s in L))
_L = ['NHL_MVP_EUR', 'NHL_FINNGEN_EUR', 'NHL_MGI_EUR']; SPEC['NHL_EUR_noUKB'] = (f'{RES}/meta/NHL_ALL_wide.parquet', 'beta_EURLOO_NHL_UKB_EUR', 'se_EURLOO_NHL_UKB_EUR', 'EUR', sum(F[s][3] for s in _L), sum(F[s][4] for s in _L))
for n in ('NFL', 'TNK'): SPEC[n] = (f'{RES}/meta/{n}_wide.parquet', f'beta_{n}', f'se_{n}', 'EUR', sum(F[s][3] for s in META[n]), sum(F[s][4] for s in META[n]))
_ne = lambda L: sum(4 / (1/F[s][3] + 1/F[s][4]) for s in L)
NEFF = dict(NHL_EUR=_ne(META['NHL_EUR']), NHL_EAS=_ne(META['NHL_EAS']), SPLIT_US=_ne(['NHL_MVP_EUR', 'NHL_MGI_EUR']), SPLIT_FIUK=_ne(['NHL_FINNGEN_EUR', 'NHL_UKB_EUR']), NHL_EUR_noUKB=_ne(_L), NFL=_ne(META['NFL']), TNK=_ne(META['TNK']), **NEFF_SUB)
def ld(anc):
    if anc == 'EUR':
        p = SW + '/1000G_ldscore/eur_w_ld_chr/'
        L = pd.concat([pd.read_csv(f'{p}{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']) for c in range(1, 23)]); L['w'] = L.L2
        M = sum(float(open(f'{p}{c}.l2.M_5_50').read().split()[0]) for c in range(1, 23))
    else:
        p = SW + '/1000G_Phase3_EAS/extracted/'
        L = pd.concat([pd.read_csv(f'{p}baselineLD.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'baseL2']) for c in range(1, 23)]).rename(columns={'baseL2': 'L2'})
        W = pd.concat([pd.read_csv(f'{p}1000G_Phase3_EAS_weights_hm3_no_MHC/weights.EAS.hm3_noMHC.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']) for c in range(1, 23)]).rename(columns={'L2': 'w'})
        L = L.merge(W, on='SNP'); M = sum(float(open(f'{p}baselineLD.{c}.l2.M_5_50').read().split()[0]) for c in range(1, 23))
    return L.drop_duplicates('SNP'), M
def wls(x, y, w):
    A = np.array([[w.sum(), (w*x).sum()], [(w*x).sum(), (w*x*x).sum()]]); return np.linalg.solve(A, [(w*y).sum(), (w*x*y).sum()])
def fit(chi, x, lw):
    s = chi < 30; a, b = 1., max((chi.mean() - 1) / x.mean(), 0)
    for _ in range(3): a, b = wls(x[s], chi[s], 1 / (lw[s] * 2 * (a + max(b, 0) * x[s])**2))
    b2 = b                                    # step 2: slope with fixed intercept, all SNPs
    for _ in range(3): w = 1 / (lw * 2 * (a + max(b2, 0) * x)**2); b2 = (w * x * (chi - a)).sum() / (w * x * x).sum()
    return a, b2
def ldsc(chi, l, lw, N, M, nb=200):
    x = N * l / M; lw = np.maximum(lw, 1); a, b = fit(chi, x, lw)
    J = np.array([fit(np.delete(chi, i), np.delete(x, i), np.delete(lw, i)) for i in np.array_split(np.arange(len(chi)), nb)])
    se = np.sqrt((nb - 1) / nb * ((J - J.mean(0))**2).sum(0)); return a, se[0], b, se[1]
if __name__ == '__main__':
    for nm in sys.argv[1:]:
        p, bc, sc, anc, nca, nco = SPEC[nm]; r = dict(file=nm, ancestry=anc)
        if anc in ('EUR', 'EAS'):
            L, M = ld(anc); con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=4"); con.register('L', L)
            d = con.execute(f"""select ({bc}/{sc})^2 chi, L2, w from '{p}' p join L on p.rsid=L.SNP where isfinite({bc}) and length(a)=1 and length(b)=1 and not (p.chr=6 and p.pos between 25000000 and 34000000) order by p.chr,p.pos""").df()
            Ne = NEFF.get(nm) or 4 / (1/nca + 1/nco); d = d[d.chi < max(80, .001 * Ne)]
            a, sa, b, sb = ldsc(d.chi.values, d.L2.values, d.w.values, Ne, M)
            r.update(n_hm3=len(d), mean_chi2=d.chi.mean(), ldsc_intercept=a, ldsc_intercept_se=sa, h2_obs_Neff=b, h2_se=sb, h2_z=b/sb, ratio=(a-1)/(d.chi.mean()-1) if d.chi.mean() > 1.02 else None)
        json.dump(r, open(f'{RES}/qc/ldsc_{nm}.json', 'w'), default=float); print(r, flush=True)
