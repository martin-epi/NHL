"""IBD/CD/UC sumstats for LDSC (rule 70) and extra NHL versions (without MVP; MGI only). usage: 123_ibd_input.py IBD|CD|UC|NHL"""
import sys, json, duckdb, importlib
from config import *
A = importlib.import_module('112_ai_input'); ne = A.ne; D = f'{RES}/interim/ai'; con = duckdb.connect(); con.execute("set threads=3; set memory_limit='4GB'; set enable_progress_bar=false"); R13 = A.CORE + A.MORE
NC = dict(IBD=[(25042,34915),(7837,438916),(10960,489388),(5183,330270)], CD=[(12194,28072),(3402,446631),(2489,497622),(2008,330270)], UC=[(12366,33609),(5229,442102),(7220,492160),(3670,330270)])   # IIBDGC, MVP, FinnGen R12, Pan-UKB
HM = f"(select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist'))"; PAL = "not in ('AT','TA','CG','GC')"
def out(n, N, r):
    c2 = max(80, .001*N); k = con.execute('select count(*) from t').fetchone()[0]; con.execute(f'delete from t where Z*Z>{c2}'); r.update(trait=n, Neff=N, n_chi2_removed=k - con.execute('select count(*) from t').fetchone()[0])
    for s, R in (('', []), ('_x13', R13)):
        w = ' and '.join(['true'] + [f'not (chr={c} and pos between {a*1e6:.0f} and {b*1e6:.0f})' for _, c, a, b in R]); r['n' + (s or '_main')] = con.execute(f'select count(*) from t where {w}').fetchone()[0]
        con.execute(f"copy (select SNP,A1,A2,Z,N from t where {w} order by chr,pos) to '{D}/{n}{s}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
    json.dump(r, open(f'{RES}/autoimmune_pilot/qc/input_{n}.json', 'w'), default=float); print(r, flush=True)
if sys.argv[1] == 'NHL':
    for n, z, N in (('NHL_noMVP', 'beta_EURLOO_NHL_MVP_EUR/se_EURLOO_NHL_MVP_EUR', sum(ne(*x) for x in (A.UKB, A.FIN, A.MGI))), ('NHL_MGI', None, ne(*A.MGI))):
        src = f"'{RES}/meta/NHL_ALL_wide.parquet'" if z else f"(select q.*, r.rsid rs from '{RES}/interim/qc/NHL_MGI_EUR.parquet' q join '{RES}/ref/ref1kg.parquet' r using (chr,pos,a,b))"; rs = 'rsid' if z else 'rs'; z = z or 'beta/se'
        con.execute(f"create or replace table t as select distinct on (SNP) {rs} SNP, b A1, a A2, {z} Z, {N} N, chr, pos from {src} where isfinite({z}) and length(a)=1 and length(b)=1 and (a||b) {PAL} and not (chr=6 and pos between 25000000 and 34000000) and {rs} in {HM}" + ('' if rs == 'rsid' else ' and af between .01 and .99')); out(n, N, {})
else:
    n = sys.argv[1]; N = sum(ne(*x) for x in NC[n]); f = f"'{D}/raw_{n}.parquet'"
    con.execute(f"create table m as select r.rsid SNP, r.b A1, r.a A2, if(t.a1=r.b,1,-1)*t.b/t.s Z, t.k, 2/(r.af_EUR*(1-r.af_EUR)*t.s*t.s) ne, t.p, t.b beta, t.s, r.chr, r.pos, r.rsid=t.rsid rs_same, t.maf, r.af_EUR af from {f} t join '{RES}/ref/ref1kg.parquet' r on t.chr=r.chr and t.pos=r.pos and least(t.a1,t.a2)=r.a and greatest(t.a1,t.a2)=r.b where length(r.a)=1 and length(r.b)=1 and r.af_EUR between .01 and .99 and t.s>0")
    q = con.execute(f"select count(*), avg(rs_same::int), corr(least(maf,1-maf),least(af,1-af)) from m").fetchone(); con.execute(f"create table h as select * from m where (A1||A2) {PAL} and not (chr=6 and pos between 25000000 and 34000000) and SNP in {HM}")
    th = .67*con.execute('select quantile_cont(ne,.9) from h where k>=3').fetchone()[0]; c = con.execute(f'select count(*), count(*) filter (k<3), count(*) filter (k>=3 and ne<{th}) from h').fetchone()
    con.execute(f"create table t as select distinct on (SNP) SNP,A1,A2,Z,{N} N,chr,pos from h where k>=3 and ne>={th}")
    con.execute(f"copy (select chr,pos,A2 a,A1 b,SNP rsid,Z z,p,ne n from m) to '{D}/{n}.parquet'"); out(n, N, dict(n_matched=q[0], rsid_same=q[1], maf_corr=q[2], n_hm3=c[0], n_lt3cohorts=c[1], n_low_ne=c[2], ne_threshold=th))
