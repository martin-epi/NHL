"""Compare the original MR-MEGA v0.2 output with 06_mrmega.py. usage: 95_mrmega_check.py official|ownpc"""
import sys, duckdb, numpy as np, pandas as pd
from scipy.stats import chi2
from config import *
from loci_lib import *
tag = sys.argv[1]; O = f'{RES}/tools/run_mrmega'; con = duckdb.connect(); con.execute("set enable_progress_bar=false; set threads=6; set memory_limit='10GB'")
con.execute(f"create view o as select * from read_csv('{O}/{tag}.result', delim='\t', header=true, nullstr='NA', all_varchar=true)")
d = con.execute(f"""select m.chr, m.pos, m.a, m.b, m.iref, m.k, m.chisq_assoc x1, m.nlp_assoc, m.nlp_anc_het, m.nlp_resid_het, o.EA=m.b ea_ok, o.Ncohort::double nco, o.chisq_association::double c1, o.chisq_ancestry_het::double c2, o.chisq_residual_het::double c3, o.ndf_residual_het::double df3, o."P-value_association"::double p1, o."P-value_ancestry_het"::double p2, o."P-value_residual_het"::double p3, o.Comments com
 from '{RES}/meta/NHL_ALL_mrmega.parquet' m full join o on o.MarkerName = m.chr||':'||m.pos||':'||m.a||':'||m.b||':'||m.iref""").df()
print('rows', len(d), 'only official', d.chr.isna().sum(), 'only own', d.nco.isna().sum(), 'official without result', d.c1.isna().sum(), d.com.value_counts(dropna=False).to_dict(), 'EA mismatch', (d.ea_ok == False).sum(), 'k mismatch', (d.k != d.nco).sum())
d = d.dropna(subset=['chr', 'c1']); lp = lambda x, df: -chi2.logsf(np.maximum(x, 0), df) / np.log(10)
d['o1'], d['o2'], d['o3'] = lp(d.c1, 3), lp(d.c2, 2), lp(d.c3, d.df3)      # -log10 P from the official chi-square values (avoids rounding/underflow of printed P)
for n, a, b, p in (('association', 'nlp_assoc', 'o1', 'p1'), ('ancestry het', 'nlp_anc_het', 'o2', 'p2'), ('residual het', 'nlp_resid_het', 'o3', 'p3')):
    e = (d[a] - d[b]).abs(); pp = d[p] > 1e-12; print(f"{n}: r={np.corrcoef(d[a], d[b])[0,1]:.8f} median|d|={e.median():.2e} 99.9%={e.quantile(.999):.3g} max={e.max():.3g} at {d.chr[e.idxmax()]:.0f}:{d.pos[e.idxmax()]:.0f}; n>0.01 {int((e > .01).sum())} n>0.1 {int((e > .1).sum())}; printed P vs chi2 max d {(-np.log10(d[p][pp]) - d[b][pp]).abs().max():.2g}; P<5e-8 own {int((d[a] > 7.30103).sum())} official {int((d[b] > 7.30103).sum())} both {int(((d[a] > 7.30103) & (d[b] > 7.30103)).sum())}")
print('lambda own', d.x1.median() / chi2.ppf(.5, 3), 'official', d.c1.median() / chi2.ppf(.5, 3))
d['chr'] = d.chr.astype(int); d['pos'] = d.pos.astype(int); L = pd.read_csv(f'{RES}/loci/MRMEGA_loci_w500.tsv', sep='\t'); q = L.merge(d, left_on=['chr', 'pos38', 'effect_allele', 'other_allele'], right_on=['chr', 'pos', 'b', 'a'], how='left')
q = q.assign(P_own=10**-q.nlp_assoc, P_official=10**-q.o1, Pank_own=10**-q.nlp_anc_het, Pank_official=10**-q.o2, Pres_own=10**-q.nlp_resid_het, Pres_official=10**-q.o3)[['locus', 'rsid', 'nearest_gene', 'P_IVW', 'P_own', 'P_official', 'Pank_own', 'Pank_official', 'Pres_own', 'Pres_official']]
q.to_csv(f'{RES}/meta/check_mrmega_loci_{tag}.tsv', sep='\t', index=False); print(q.to_string(float_format=lambda v: f'{v:.3g}'))
if tag == 'official':
    w = con.execute(f"select * from '{RES}/meta/NHL_ALL_wide.parquet' where 1=0").df().columns; r = d[d.o1 > 5]; con.register('r', r[['chr', 'pos', 'a', 'b', 'iref', 'o1']]); x = con.execute(f"select w.chr,w.pos,w.rsid,w.a,w.b,r.o1 nlp from '{RES}/meta/NHL_ALL_wide.parquet' w join r using (chr,pos,a,b,iref)").df(); C = clump(x, 'EUR', 'MRMEGA_official'); C['locus'] = C.chr.astype(str) + ':' + C.pos.astype(str)
    print('loci official', len(C), 'own', len(L)); ov = lambda A, B, ca, cb: [((B.chr == c) & ((B[cb] - p).abs() < 1_000_000)).any() for c, p in zip(A.chr, A[ca])]
    print('official leads not in own:', C.locus[~np.array(ov(C, L, 'pos', 'pos38'))].tolist(), 'own leads not in official:', L.locus[~np.array(ov(L, C, 'pos38', 'pos'))].tolist(), 'identical leads', len(set(C.locus) & set(L.locus)), 'changed', sorted(set(L.locus) ^ set(C.locus)))
    f = d[((d.nlp_assoc > 7.30103) != (d.o1 > 7.30103))]; print('significance flips', len(f)); print(f.assign(own=10**-f.nlp_assoc, off=10**-f.o1)[['chr', 'pos', 'own', 'off']].to_string())
    d[d[['nlp_assoc', 'o1']].max(axis=1) > 5][['chr', 'pos', 'a', 'b', 'k', 'nlp_assoc', 'o1', 'nlp_anc_het', 'o2', 'nlp_resid_het', 'o3']].to_csv(f'{RES}/meta/check_mrmega_P1e-5.tsv', sep='\t', index=False)
