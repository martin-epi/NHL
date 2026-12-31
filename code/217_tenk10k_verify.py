"""(rule 155): PP4 recomputed in Python straight from the TenK10K zip and the NHL meta parquet (own Wakefield ABF; no code shared with 211-214). usage: 217 CELLTYPE GENE CHR LEADPOS LABEL"""
import sys, zipfile, io, numpy as np, duckdb
from config import *
ct, gene, ch, lp, name = sys.argv[1:]; ch, lp = int(ch), int(lp); z = zipfile.ZipFile(f'{RES}/external/tenk10k_v2/common_all_cis_pvalues_100kb.zip'); E = {}; b = gene.encode(); tail = b''
with z.open(f'{ct}_common_all_cis_raw_pvalues.tsv') as f:
    H = f.readline().decode().rstrip('\n').split('\t')
    while c := f.read(1 << 24):
        c = tail + c; i = c.rfind(b'\n') + 1; tail = c[i:]
        if b in c[:i]:
            for l in c[:i].split(b'\n'):
                if b in l:
                    v = dict(zip(H, l.decode().split('\t'))); p = int(v['POS']); af = float(v['AF_Allele2'])
                    if v['gene'] == gene and abs(p - lp) <= 500000 and .01 < af < .99: E.setdefault((p, frozenset((v['Allele1'], v['Allele2']))), []).append((v['Allele2'], af, float(v['BETA']), float(v['SE']), int(v['N'])))
G = {}
for p, a, o, be, se, af in duckdb.sql(f"select pos,a,b,beta_NHL_EUR::double,se_NHL_EUR::double,af_NHL_EUR::double from '{RES}/meta/NHL_ALL_wide.parquet' where chr={ch} and pos between {lp-500000} and {lp+500000} and isfinite(beta_NHL_EUR) and af_NHL_EUR>0.01 and af_NHL_EUR<0.99").fetchall(): G.setdefault((p, frozenset((a, o))), []).append((o, be, se, af))
X = []
for k in E.keys() & G.keys():
    if len(E[k]) == len(G[k]) == 1:
        e, g = E[k][0], G[k][0]; s = 1 if e[0] == g[0] else -1; ga = g[3] if s == 1 else 1 - g[3]
        if abs(ga - e[1]) <= .2: X.append((s*g[1], g[2], e[2], e[3], min(e[1], 1 - e[1])))
b1, s1, b2, s2, m = np.array(X).T; N = [v[0][4] for v in E.values()][0]; x = 1 / s2**2; y = 2 * N * m * (1 - m); sd = np.sqrt((x * y).sum() / (x * x).sum())
L = lambda b, s, w: .5 * (np.log(s**2 / (s**2 + w**2)) + (b / s)**2 * w**2 / (s**2 + w**2)); ls = lambda v: np.log(np.exp(v - v.max()).sum()) + v.max(); l1, l2 = L(b1, s1, .2), L(b2, s2, .15 * sd); a, c, d = ls(l1), ls(l2), ls(l1 + l2)
for p12 in (1e-5, 5e-6):
    h = np.array([0, np.log(1e-4) + a, np.log(1e-4) + c, 2 * np.log(1e-4) + a + c + np.log1p(-np.exp(d - a - c)), np.log(p12) + d]); print(name, ct, 'n', len(X), 'p12', p12, 'PP', np.round(np.exp(h - ls(h)), 4))
