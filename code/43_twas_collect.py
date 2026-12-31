"""Collect FUSION output, add gene symbols, Bonferroni (3 primary tissues pooled), BH, MHC flag, new/known status. usage: 43_twas_collect.py"""
import pandas as pd, numpy as np, glob, os, duckdb, re
from config import *
from scipy.stats import norm, false_discovery_control as bh
PT = ['Cells_EBV-transformed_lymphocytes', 'Spleen', 'Whole_Blood']; LAB = dict(zip(PT + ['Small_Intestine_Terminal_Ileum'], ['LCL', 'Spleen', 'Whole blood', 'Ileum'])); I = f'{RES}/interim/twas'
def load(d, ts):
    o = []
    for t in ts:
        f = [x for c in range(1, 23) for x in (f'{I}/{d}/{t}.{c}.dat', f'{I}/{d}/{t}.{c}.dat.MHC') if os.path.exists(x)]; x = pd.concat([pd.read_csv(q, sep=r'\t', engine='python', skipinitialspace=True, na_values=['NA', ' NA']) for q in f]); x.columns = x.columns.str.strip()
        for c in x.select_dtypes('object'): x[c] = x[c].astype(str).str.strip().replace({'nan': np.nan, '': np.nan, 'NA': np.nan})
        n = sum(1 for _ in open(f'{SW}/fusion_weights/GTExv8.EUR.{t}.pos')) - 1; x['tissue'] = LAB[t]; x['n_pos'] = n; o.append(x)
    x = pd.concat(o, ignore_index=True); x = x[x.ID.notna()]; 
    for c in ('TWAS.Z', 'TWAS.P', 'CHR', 'P0', 'P1'): x[c] = pd.to_numeric(x[c])
    x.loc[x.MODEL.isna(), ['TWAS.Z', 'TWAS.P']] = np.nan; x['TWAS.P'] = 2 * norm.sf(x['TWAS.Z'].abs()); x['MHC'] = (x.CHR == 6) & (x.P1 >= 25e6) & (x.P0 <= 34e6); return x
def sym():
    s = {}
    for f in glob.glob(f'{RES}/ref/ens2sym.tsv'): s = dict(pd.read_csv(f, sep='\t').values)
    return s
if __name__ == '__main__':
    x = load('NHL_EUR', LAB); m = sym(); x['gene'] = x.ID.str.split('.').str[0].map(m).fillna(x.ID); p = x[x.tissue != 'Ileum'].copy(); ok = p['TWAS.P'].notna(); n = int(ok.sum()); thr = .05 / n
    p['FDR'] = np.nan; p.loc[ok, 'FDR'] = bh(p.loc[ok, 'TWAS.P']); p['bonf'] = p['TWAS.P'] < thr; e = x[x.tissue == 'Ileum'].copy(); k = e['TWAS.P'].notna(); e['FDR'] = np.nan; e.loc[k, 'FDR'] = bh(e.loc[k, 'TWAS.P']); e['bonf'] = e['TWAS.P'] < .05 / k.sum()
    print('tested pairs', n, 'threshold', thr, 'ileum', k.sum()); print(x.groupby('tissue').agg(models=('n_pos', 'first'), rows=('ID', 'size'), tested=('TWAS.P', 'count'))); print('lambda', {t: round(np.nanmedian(g['TWAS.Z']**2) / .4549, 3) for t, g in x.groupby('tissue')})
    con = duckdb.connect(); G = con.execute(f"select rsid,chr,pos,nlp_NHL_EUR,nlp_NHL_ALL from '{RES}/meta/NHL_ALL_wide.parquet' where nlp_NHL_EUR>7.30103 or nlp_NHL_ALL>7.30103").df(); G = G[(G.nlp_NHL_EUR > 7.30103) | (G.nlp_NHL_ALL > 7.30103)]
    x = pd.concat([p, e]); x['gws_within_500kb'] = [((G.chr == r.CHR) & G.pos.between(r.P0 - 5e5, r.P1 + 5e5)).any() if r.bonf or r.FDR < .05 else np.nan for r in x.itertuples()]; x.to_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', index=False)
    s = x[x.bonf & ~x.MHC]; print('Bonferroni', x[x.bonf].groupby(['tissue', 'MHC']).size().to_dict(), 'FDR', x[(x.FDR < .05)].groupby(['tissue', 'MHC']).size().to_dict()); print(s.sort_values(['CHR', 'P0'])[['tissue', 'gene', 'CHR', 'P0', 'HSQ', 'MODEL', 'MODELCV.R2', 'NWGT', 'BEST.GWAS.ID', 'BEST.GWAS.Z', 'EQTL.ID', 'TWAS.Z', 'TWAS.P', 'COLOC.PP3', 'COLOC.PP4', 'gws_within_500kb']].to_string()); print(x[x.gene.isin(['LTBR', 'NRROS', 'CCND3'])][['tissue', 'gene', 'TWAS.Z', 'TWAS.P', 'FDR', 'MODEL', 'MODELCV.PV', 'COLOC.PP3', 'COLOC.PP4']].to_string())
