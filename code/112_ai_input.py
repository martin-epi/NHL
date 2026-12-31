"""LDSC sumstats for the pilot. HapMap3, MHC removed, chi2 filter (rule 61); sets: main / x4 (4 core regions removed) / x13 (all 13 removed). usage: 112_ai_input.py NAME..."""
import sys, os, json, duckdb, importlib
from config import *
Q = importlib.import_module('111_ai_qc'); L4 = importlib.import_module('04_ldsc'); T20 = importlib.import_module('20_traits'); ne = lambda a, b: 4 / (1/a + 1/b)
CORE = [('PTPN22',1,112.8,114.9),('TNFAIP3',6,137.0,138.9),('SH2B3/ATXN2',12,110.4,112.6),('16p11.2',16,28.0,31.4)]
MORE = [('TNFRSF14/MMEL1',1,2.0,3.2),('STAT4',2,190.5,191.7),('CTLA4/CD28',2,203.2,204.4),('BACH2',6,89.4,90.8),('IRF5/TNPO3',7,128.4,129.5),('IL2RA',10,5.5,6.6),('CLEC16A',16,10.4,11.8),('TYK2',19,9.8,10.9),('CD40',20,45.6,46.7)]
META = dict(NHL_EUR=(14823, 1279251)); MVP, UKB, FIN, MGI = (5910, 443358), (2267, 414840), (5538, 372159), (1108, 48894)
cols = dict(NHL_EUR='beta_NHL_EUR/se_NHL_EUR', NHL_noUKB='beta_EURLOO_NHL_UKB_EUR/se_EURLOO_NHL_UKB_EUR', NHL_noFIN='beta_EURLOO_NHL_FINNGEN_EUR/se_EURLOO_NHL_FINNGEN_EUR', NHL_US='beta_SPLIT_US/se_SPLIT_US')
NF = dict(NHL_EUR=L4.NEFF['NHL_EUR'], NHL_noUKB=L4.NEFF['NHL_EUR_noUKB'], NHL_US=L4.NEFF['SPLIT_US'], NHL_noFIN=sum(ne(*x) for x in (MVP, UKB, MGI)))
if __name__ == '__main__':
    con = duckdb.connect(); con.execute("set threads=2; set memory_limit='4GB'; set enable_progress_bar=false"); D = f'{RES}/interim/ai'
    for n in sys.argv[1:]:
        if n in cols: src, z, N = f'{RES}/meta/NHL_ALL_wide.parquet', cols[n], NF[n]
        elif n in ('RA', 'SLE'): src, z, N = f'{RES}/interim/mt/{n}.parquet', 'z', T20.neff(n)
        elif n == 'CLL': src, z, N = f'{RES}/interim/qc/CLL_PUB.parquet', 'beta/se', L4.NEFF.get('CLL_PUB') or ne(*F['CLL_PUB'][3:5])
        else: src, z, N = f'{D}/{n}.parquet', 'z', ne(*Q.T[n][3:5])
        rid = "r.rsid" if n == 'CLL' else 'w.rsid'; jn = f"join '{RES}/ref/ref1kg.parquet' r on r.chr=w.chr and r.pos=w.pos and r.a=w.a and r.b=w.b" if n == 'CLL' else ''
        fz = "and w.af between 0.01 and 0.99" if n == 'CLL' else ''
        con.execute(f"create or replace table t as select distinct on (SNP) {rid} SNP, w.b A1, w.a A2, {z} Z, {N} N, w.chr chr, w.pos pos from '{src}' w {jn} where isfinite({z}) and length(w.a)=1 and length(w.b)=1 and (w.a||w.b) not in ('AT','TA','CG','GC') and not (w.chr=6 and w.pos between 25000000 and 34000000) {fz} and {rid} in (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist'))")
        n0 = con.execute('select count(*) from t').fetchone()[0]; c2 = max(80, .001 * N); con.execute(f'delete from t where Z*Z>{c2}'); r = dict(trait=n, Neff=N, n_hm3=n0, n_chi2_removed=n0 - con.execute('select count(*) from t').fetchone()[0])
        for s, R in (('', []), ('_x4', CORE), ('_x13', CORE + MORE)):
            w = ' and '.join(['true'] + [f'not (chr={c} and pos between {a*1e6:.0f} and {b*1e6:.0f})' for _, c, a, b in R]); r['n' + (s or '_main')] = con.execute(f'select count(*) from t where {w}').fetchone()[0]
            con.execute(f"copy (select SNP,A1,A2,Z,N from t where {w} order by chr,pos) to '{D}/{n}{s}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
        json.dump(r, open(f'{RES}/autoimmune_pilot/qc/input_{n}.json', 'w'), default=float); print(r, flush=True)
