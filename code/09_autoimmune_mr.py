"""Autoimmune diseases: harmonisation, LDSC input and tables, Mendelian randomization instruments.

usage: python 09_autoimmune_mr.py STEP [arguments]
STEP: ai_qc, ai_ldsc_input, ibd_read, ibd_ldsc_input, ai_tables, mr_input, mr_instruments, t1d_compare
The comment above each step gives its input, output and arguments."""
import sys, os, re, glob, json, subprocess
import duckdb, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
from traits import AI_TRAITS, AUX_TRAITS, CORE, FIN, MGI, MORE, MVP, UKB, aux_neff, ne
from ldsc_lib import NEFF as LDSC_NEFF

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('ai_qc', 'ai_ldsc_input', 'ibd_read', 'ibd_ldsc_input', 'ai_tables', 'mr_input', 'mr_instruments', 't1d_compare'): sys.exit(__doc__)

# ---------- ai_qc ----------
# one autoimmune GWAS (read-only) -> harmonised GRCh38 SNVs shared with 1000G. usage: 09_autoimmune_mr.py ai_qc NAME. RA and SLE reuse the step-5 files.
if STEP == 'ai_qc':
    PZ = ('SSc', 'VIT')       # z rebuilt from P and the sign of log OR (no SE, or OR/SE rounded to 2 decimals)
    n = argv[1]; f, c, bld, ca, co = AI_TRAITS[n]; O = f'{RES}/interim/ai'; os.makedirs(O, exist_ok=True); os.makedirs(f'{RES}/autoimmune_pilot/qc', exist_ok=True); con = duckdb.connect(); con.execute(f"set threads=3; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{O}/tmp_{n}'")
    if n == 'VIT':
        L = []
        for q in sorted(glob.glob(f)):
            x = pd.read_csv(q, sep='\t', dtype=str).rename(columns=lambda z: z.strip()).rename(columns={'CMH P': 'P'}); L.append(x[['CHR', 'BP', 'A1', 'A2', 'MAF', 'P', 'ORX']])
        raw = pd.concat(L); con.register('raw', raw); src = 'raw'; print('files', len(L), 'rows', len(raw), 'chr', raw.CHR.nunique())
    else:
        q = f.replace("'", "''")
        if f.endswith('vcf.gz'): src = f"read_csv('{q}', delim='\t', header=false, comment='#', all_varchar=true, columns={{'CHROM':'VARCHAR','POS':'VARCHAR','ID':'VARCHAR','REF':'VARCHAR','ALT':'VARCHAR','QUAL':'VARCHAR','FILTER':'VARCHAR','INFO':'VARCHAR','FMT':'VARCHAR','S':'VARCHAR'}}, auto_detect=false)"
        elif n == 'SSc':
            raw = pd.read_csv(f, sep=r'\s+', dtype=str, usecols=['CHR', 'BP', 'A1', 'A2', 'N', 'P', 'OR']); con.register('raw', raw); src = 'raw'
        elif n == 'JIA':  # duckdb cannot sniff this file (mixed line ends)
            raw = pd.read_csv(f, sep='\t', dtype=str, usecols=[v for v in c.values() if v != 'NULL']); con.register('raw', raw); src = 'raw'
        elif n == 'PSC':
            sk = next(i for i, l in enumerate(open(f)) if l.startswith('#chr')); src = f"read_csv('{q}', delim='{chr(9) if chr(9) in open(f).read(4000).splitlines()[sk] else ' '}', header=true, all_varchar=true, skip={sk})"
        else: src = f"read_csv('{q}', delim='\t', header=true, all_varchar=true, quote='', escape='')"
    d = lambda e: 'NULL::double' if e == 'NULL' else e if ('ln(' in e or '**' in e) else f'try_cast({e} as double)'
    con.execute(f"create table t as select try_cast({c['chr']} as int)::tinyint chr, try_cast({c['pos']} as int) pos, upper({c['ea']}) ea, upper({c['oa']}) oa, {d(c['af'])}::float af, {d(c['b'])} b, {d(c['s'])} s, {d(c['p'])} p, {d(c.get('info','NULL'))} info, {d(c.get('n','NULL'))} n from {src} where length({c['ea']})=1 and length({c['oa']})=1 and try_cast({c['chr']} as int) between 1 and 22")
    r = dict(trait=n, cases=ca, controls=co, n_snv=con.execute('select count(*) from t').fetchone()[0]); con.execute(f"create table r as select chr,pos,pos37,rsid,a,b,af_EUR from '{RES}/ref/ref1kg.parquet' where length(a)=1 and length(b)=1 and af_EUR>0.01 and af_EUR<0.99 qualify count(*) over (partition by chr,pos)=1")
    al = '(least(t.ea,t.oa)=r.a and greatest(t.ea,t.oa)=r.b)' if n != 'SSc' else '(t.ea in (r.a,r.b))'
    m = {k: con.execute(f"select count(*) from t join r on t.chr=r.chr and t.pos=r.{v} and {al}").fetchone()[0] for k, v in ((37, 'pos37'), (38, 'pos'))}; B = max(m, key=m.get); assert bld in (None, B), m; r.update(match37=m[37], match38=m[38], build=B)
    if n == 'SSc':   # no other allele in the file: match A1 to the 1000G pair, palindromic SNPs dropped; A1 on the opposite strand -> complement
        x = con.execute("select r.chr,r.pos,r.a,r.b,r.rsid,r.af_EUR,t.ea,t.b lor,t.s,t.p,t.info,t.n,null::float af from t join r on t.chr=r.chr and t.pos=r.pos37").df(); pal = (x.a + x.b).isin(['AT', 'CG']); x = x[~pal]; C = dict(zip('ACGT', 'TGCA')); fl = ~((x.ea == x.a) | (x.ea == x.b)); r.update(n_palindromic_dropped=int(pal.sum()), n_flipped=int(fl.sum())); x.loc[fl, 'ea'] = x.ea[fl].map(C); x = x[(x.ea == x.a) | (x.ea == x.b)]; x['sg'] = np.where(x.ea == x.b, 1, -1)
    else: x = con.execute(f"select r.chr,r.pos,r.a,r.b,r.rsid,r.af_EUR,t.b lor,t.s,t.p,t.info,t.n,if(t.ea=r.b,t.af,1-t.af) af, if(t.ea=r.b,1,-1) sg from t join r on t.chr=r.chr and t.pos=r.{'pos37' if B == 37 else 'pos'} and {al}").df()
    r['n_matched'] = len(x); x = x[x['info'].isna() | (x['info'] >= .6)]
    x = x[x.af.isna() | ((x.af > .01) & (x.af < .99))]
    if x.n.notna().any(): th = .67 * x.n.quantile(.9); r.update(n_threshold=th, n_low_n=int((x.n < th).sum())); x = x[x.n >= th]
    az = norm.isf(x.p.clip(lower=1e-300) / 2)
    if n in PZ: s0 = np.sign(x.lor); r['n_OR1'] = int((s0 == 0).sum()); s0 = np.where(s0 == 0, np.random.default_rng(1).choice([-1, 1], len(x)), s0); x['z'] = s0 * az * x.sg; x = x[x.p.between(0, 1) & np.isfinite(x.z)]
    else: x['z'] = x.lor / x.s * x.sg; x = x[(x.s > 0) & np.isfinite(x.z)]; k = x.p.between(1e-300, 1); r['corr_absz_vs_p'] = float(np.corrcoef(x.z[k].abs(), norm.isf(x.p[k] / 2))[0, 1]); r['n_absz_diff_0.1'] = int((x.z[k].abs() - norm.isf(x.p[k] / 2)).abs().gt(.1).sum())
    x = x.sort_values('p').drop_duplicates(['chr', 'pos'], keep=False)
    if x.af.notna().any(): r.update(af_corr=float(x.af.corr(x.af_EUR)), n_afdiff02=int((x.af - x.af_EUR).abs().gt(.2).sum())); x = x[x.af.isna() | ((x.af - x.af_EUR).abs() <= .2)]
    r.update(n_final=len(x), lambda_gc=float((x.z**2).median() / .4549364), n_gws=int((x.z.abs() > 5.4513).sum()))
    x[['chr', 'pos', 'a', 'b', 'rsid', 'z', 'p', 'n']].sort_values(['chr', 'pos']).to_parquet(f'{O}/{n}.parquet'); json.dump(r, open(f'{RES}/autoimmune_pilot/qc/{n}.json', 'w'), indent=1, default=float); print(r)

# ---------- ai_ldsc_input ----------
# LDSC sumstats for the pilot. HapMap3, MHC removed, chi2 filter (rule 61); sets: main / x4 (4 core regions removed) / x13 (all 13 removed). usage: 09_autoimmune_mr.py ai_ldsc_input NAME...
if STEP == 'ai_ldsc_input':
    cols = dict(NHL_EUR='beta_NHL_EUR/se_NHL_EUR', NHL_noUKB='beta_EURLOO_NHL_UKB_EUR/se_EURLOO_NHL_UKB_EUR', NHL_noFIN='beta_EURLOO_NHL_FINNGEN_EUR/se_EURLOO_NHL_FINNGEN_EUR', NHL_US='beta_SPLIT_US/se_SPLIT_US')
    NF = dict(NHL_EUR=LDSC_NEFF['NHL_EUR'], NHL_noUKB=LDSC_NEFF['NHL_EUR_noUKB'], NHL_US=LDSC_NEFF['SPLIT_US'], NHL_noFIN=sum(ne(*x) for x in (MVP, UKB, MGI)))
    con = duckdb.connect(); con.execute("set threads=2; set memory_limit='4GB'; set enable_progress_bar=false"); D = f'{RES}/interim/ai'
    for n in argv[1:]:
        if n in cols: src, z, N = f'{RES}/meta/NHL_ALL_wide.parquet', cols[n], NF[n]
        elif n in ('RA', 'SLE'): src, z, N = f'{RES}/interim/mt/{n}.parquet', 'z', aux_neff(n)
        elif n == 'CLL': src, z, N = f'{RES}/interim/qc/CLL_META.parquet', 'beta/se', NEFF_SUB['CLL_META']
        else: src, z, N = f'{D}/{n}.parquet', 'z', ne(*AI_TRAITS[n][3:5])
        rid = "r.rsid" if n == 'CLL' else 'w.rsid'; jn = f"join '{RES}/ref/ref1kg.parquet' r on r.chr=w.chr and r.pos=w.pos and r.a=w.a and r.b=w.b" if n == 'CLL' else ''
        fz = "and w.af between 0.01 and 0.99" if n == 'CLL' else ''
        con.execute(f"create or replace table t as select distinct on (SNP) {rid} SNP, w.b A1, w.a A2, {z} Z, {N} N, w.chr chr, w.pos pos from '{src}' w {jn} where isfinite({z}) and length(w.a)=1 and length(w.b)=1 and (w.a||w.b) not in ('AT','TA','CG','GC') and not (w.chr=6 and w.pos between 25000000 and 34000000) {fz} and {rid} in (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist'))")
        n0 = con.execute('select count(*) from t').fetchone()[0]; c2 = max(80, .001 * N); con.execute(f'delete from t where Z*Z>{c2}'); r = dict(trait=n, Neff=N, n_hm3=n0, n_chi2_removed=n0 - con.execute('select count(*) from t').fetchone()[0])
        for s, R in (('', []), ('_x4', CORE), ('_x13', CORE + MORE)):
            w = ' and '.join(['true'] + [f'not (chr={c} and pos between {a*1e6:.0f} and {b*1e6:.0f})' for _, c, a, b in R]); r['n' + (s or '_main')] = con.execute(f'select count(*) from t where {w}').fetchone()[0]
            con.execute(f"copy (select SNP,A1,A2,Z,N from t where {w} order by chr,pos) to '{D}/{n}{s}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
        json.dump(r, open(f'{RES}/autoimmune_pilot/qc/input_{n}.json', 'w'), default=float); print(r, flush=True)

# ---------- ibd_read ----------
# read the 22 METAL files of one IBD trait (read-only) into one parquet. usage: 09_autoimmune_mr.py ibd_read IBD|CD|UC
if STEP == 'ibd_read':
    t = argv[1]; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{RES}/interim/ai/tmp_{t}'")
    con.execute(f"""copy (select try_cast(CHR as int) chr, try_cast(BP as int) pos, nullif(ALT,'NA') as alt_, nullif(REF,'NA') as ref_, nullif(SNP,'NA') as rsid, MarkerName as mk, upper(Allele1) a1, upper(Allele2) a2, try_cast(Effect as double) b, try_cast(StdErr as double) s, try_cast("P.value" as double) p, Direction dir, 4-length(replace(replace(Direction,'+',''),'-','')) k, try_cast(HetISq as double) i2, try_cast(HetPVal as double) hetp, try_cast("MAF.EUR" as double) maf
 from read_csv('/path/to/public_gwas/IBD/{t}/EUR_{t}_chr*.txt.gz', delim='\t', header=true, all_varchar=true, quote='')) to '{RES}/interim/ai/raw_{t}.parquet' (compression zstd)""")
    print(t, con.execute(f"select count(*), count(distinct chr), count(rsid), count(maf), min(length(dir)), max(length(dir)), median(s) from '{RES}/interim/ai/raw_{t}.parquet'").fetchall())

# ---------- ibd_ldsc_input ----------
# IBD/CD/UC sumstats for LDSC (rule 70) and extra NHL versions (without MVP; MGI only). usage: 09_autoimmune_mr.py ibd_ldsc_input IBD|CD|UC|NHL
if STEP == 'ibd_ldsc_input':
    D = f'{RES}/interim/ai'; con = duckdb.connect(); con.execute("set threads=3; set memory_limit='4GB'; set enable_progress_bar=false"); R13 = CORE + MORE
    NC = dict(IBD=[(25042,34915),(7837,438916),(10960,489388),(5183,330270)], CD=[(12194,28072),(3402,446631),(2489,497622),(2008,330270)], UC=[(12366,33609),(5229,442102),(7220,492160),(3670,330270)])   # IIBDGC, MVP, FinnGen R12, Pan-UKB
    HM = f"(select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist'))"; PAL = "not in ('AT','TA','CG','GC')"
    def out(n, N, r):
        c2 = max(80, .001*N); k = con.execute('select count(*) from t').fetchone()[0]; con.execute(f'delete from t where Z*Z>{c2}'); r.update(trait=n, Neff=N, n_chi2_removed=k - con.execute('select count(*) from t').fetchone()[0])
        for s, R in (('', []), ('_x13', R13)):
            w = ' and '.join(['true'] + [f'not (chr={c} and pos between {a*1e6:.0f} and {b*1e6:.0f})' for _, c, a, b in R]); r['n' + (s or '_main')] = con.execute(f'select count(*) from t where {w}').fetchone()[0]
            con.execute(f"copy (select SNP,A1,A2,Z,N from t where {w} order by chr,pos) to '{D}/{n}{s}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
        json.dump(r, open(f'{RES}/autoimmune_pilot/qc/input_{n}.json', 'w'), default=float); print(r, flush=True)
    if argv[1] == 'NHL':
        for n, z, N in (('NHL_noMVP', 'beta_EURLOO_NHL_MVP_EUR/se_EURLOO_NHL_MVP_EUR', sum(ne(*x) for x in (UKB, FIN, MGI))), ('NHL_MGI', None, ne(*MGI))):
            src = f"'{RES}/meta/NHL_ALL_wide.parquet'" if z else f"(select q.*, r.rsid rs from '{RES}/interim/qc/NHL_MGI_EUR.parquet' q join '{RES}/ref/ref1kg.parquet' r using (chr,pos,a,b))"; rs = 'rsid' if z else 'rs'; z = z or 'beta/se'
            con.execute(f"create or replace table t as select distinct on (SNP) {rs} SNP, b A1, a A2, {z} Z, {N} N, chr, pos from {src} where isfinite({z}) and length(a)=1 and length(b)=1 and (a||b) {PAL} and not (chr=6 and pos between 25000000 and 34000000) and {rs} in {HM}" + ('' if rs == 'rsid' else ' and af between .01 and .99')); out(n, N, {})
    else:
        n = argv[1]; N = sum(ne(*x) for x in NC[n]); f = f"'{D}/raw_{n}.parquet'"
        con.execute(f"create table m as select r.rsid SNP, r.b A1, r.a A2, if(t.a1=r.b,1,-1)*t.b/t.s Z, t.k, 2/(r.af_EUR*(1-r.af_EUR)*t.s*t.s) ne, t.p, t.b beta, t.s, r.chr, r.pos, r.rsid=t.rsid rs_same, t.maf, r.af_EUR af from {f} t join '{RES}/ref/ref1kg.parquet' r on t.chr=r.chr and t.pos=r.pos and least(t.a1,t.a2)=r.a and greatest(t.a1,t.a2)=r.b where length(r.a)=1 and length(r.b)=1 and r.af_EUR between .01 and .99 and t.s>0")
        q = con.execute(f"select count(*), avg(rs_same::int), corr(least(maf,1-maf),least(af,1-af)) from m").fetchone(); con.execute(f"create table h as select * from m where (A1||A2) {PAL} and not (chr=6 and pos between 25000000 and 34000000) and SNP in {HM}")
        th = .67*con.execute('select quantile_cont(ne,.9) from h where k>=3').fetchone()[0]; c = con.execute(f'select count(*), count(*) filter (k<3), count(*) filter (k>=3 and ne<{th}) from h').fetchone()
        con.execute(f"create table t as select distinct on (SNP) SNP,A1,A2,Z,{N} N,chr,pos from h where k>=3 and ne>={th}")
        con.execute(f"copy (select chr,pos,A2 a,A1 b,SNP rsid,Z z,p,ne n from m) to '{D}/{n}.parquet'"); out(n, N, dict(n_matched=q[0], rsid_same=q[1], maf_corr=q[2], n_hm3=c[0], n_lt3cohorts=c[1], n_low_ne=c[2], ne_threshold=th))

# ---------- ai_tables ----------
# rg table and FDR.
if STEP == 'ai_tables':
    O = f'{RES}/autoimmune_pilot'; D = f'{RES}/interim/ai/ldsc'; rows = []
    def tab(f):
        t = open(f'{D}/{f}.log').read(); t = t[t.index('Summary of Genetic Correlation'):].split('\n')[1:]; h = t[0].split(); R = [dict(zip(h, l.split())) for l in t[1:] if 'sumstats' in l]
        p = open(f'{D}/{f}.log').read(); g = [tuple(map(float, x)) for x in re.findall(r'Z-score: (\S+)\nP: (\S+)', p)]; h1 = re.search(r'Heritability of phenotype 1\n-+\nTotal Observed scale h2: (\S+) \((\S+)\)', p)
        for r, (z, pv) in zip(R, g): r.update(z=z, nhl_h2=float(h1[1]), nhl_h2_se=float(h1[2]))
        return R
    for s in ('', '_x4', '_x13'):
        for f in ('NHL_EUR__A', 'NHL_noUKB__PSO', 'NHL_noFIN__GRAVES', 'NHL_US__T1D', 'NHL_US__HASH') + (('NHL_EUR__D', 'NHL_EUR__SScchk', 'CLL__A') if not s else ()):
            for r in tab(f + s):
                c = lambda v: re.sub(r'(_x\d+)?\.sumstats\.gz', '', v); rows.append(dict(regions=s[1:] or 'main', run=f, nhl=c(r['p1']), trait=c(r['p2']), **{k: float(r[k]) for k in ('rg','se','z','h2_obs','h2_obs_se','h2_int','h2_int_se','gcov_int','gcov_int_se','nhl_h2','nhl_h2_se')}))
    d = pd.DataFrame(rows); d['p'] = 2*norm.sf((d.rg/d.se).abs()); d['h2_z'] = d.h2_obs/d.h2_obs_se; d['nhl_h2_z'] = d.nhl_h2/d.nhl_h2_se; d['int_z'] = d.gcov_int/d.gcov_int_se
    for x in ('main', 'x4', 'x13'):
        q = pd.read_csv(f"{O}/gsem_rg{'' if x == 'main' else '_'+x}.csv").set_index(['t1', 't2'])
        for i in d.index[d.regions == x]:
            k = (d.trait[i], d.nhl[i]);
            if k in q.index: d.loc[i, ['gsem_rg', 'gsem_se']] = q.loc[k, ['rg', 'rg_se']].values
    d['gsem_p'] = 2*norm.sf((d.gsem_rg/d.gsem_se).abs()); bh = lambda p: (lambda o, m: pd.Series(np.minimum.accumulate((p.values[o]*m/np.arange(1, m+1))[::-1])[::-1].clip(max=1), index=p.index[o]))(np.argsort(p.values), len(p))
    el = ~d.run.isin(['CLL__A', 'NHL_EUR__D', 'NHL_EUR__SScchk']); zmain = d[el & (d.regions == 'main')].set_index('trait').h2_z; d['eligible'] = el & d.trait.map(zmain).gt(4)
    for x in ('main', 'x4', 'x13'):
        j = d.index[d.eligible & (d.regions == x)]; d.loc[j, 'fdr'] = bh(d.p[j]); d.loc[j, 'gsem_fdr'] = bh(d.gsem_p[j])
    d.to_csv(f'{O}/rg_nhl.tsv', sep='\t', index=False); pd.set_option('display.width', 260); pd.set_option('display.max_columns', 40)
    print(d[['regions','nhl','trait','rg','se','p','fdr','gsem_rg','gsem_se','gsem_p','gsem_fdr','h2_obs','h2_z','h2_int','nhl_h2_z','gcov_int','int_z','eligible']].round(4).to_string())
    m = d[d.eligible & (d.regions == 'main')]; alt = {n: int((bh(m[m.trait.isin(S)].p) < .05).sum()) for n, S in dict(all=set(m.trait), no_overlap_only=set('RA SLE MS JIA PBC PSC VIT'.split()), nhl_h2z4=set(m.trait[m.nhl_h2_z > 4])).items()}; print('n FDR<0.05 by set of diseases', alt)

# ---------- mr_input ----------
# (rules 121-125): one autoimmune GWAS (read-only) -> beta, SE, P on GRCh38 with allele frequency of allele b where the file has one. usage: 09_autoimmune_mr.py mr_input NAME [noN] (noN: without the per-variant N filter, rule 135)
if STEP == 'mr_input':
    n = argv[1]; NOF = 'noN' in argv; TAG = n + ('_noN' if NOF else ''); O = f'{RES}/interim/aimr'; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{O}/tmp_{TAG}'"); r = dict(trait=n)
    con.execute(f"create table r as select chr,pos,pos37,rsid,a,b,af_EUR from '{RES}/ref/ref1kg.parquet' where length(a)=1 and length(b)=1 and af_EUR>0.01 and af_EUR<0.99 qualify count(*) over (partition by chr,pos)=1")
    if n == 'IBD':      # allele-matched on GRCh38; filters of rule 70; no allele-specific frequency in the file
        NE = sum(4 / (1/a + 1/b) for a, b in [(25042,34915),(7837,438916),(10960,489388),(5183,330270)]); B = 38
        x = con.execute(f"select r.*, null::double af, if(t.a1=r.b,1,-1) sg, t.b lor, t.s, t.p, null::double info, 2/(r.af_EUR*(1-r.af_EUR)*t.s*t.s) n from '{RES}/interim/ai/raw_IBD.parquet' t join r on t.chr=r.chr and t.pos=r.pos and least(t.a1,t.a2)=r.a and greatest(t.a1,t.a2)=r.b where t.s>0 and t.k>=3").df()
    else:
        if n in ('RA', 'SLE'): f, c, bld, ca, co = AUX_TRAITS[n]
        else: f, c, bld, ca, co = AI_TRAITS[n]
        NE = 4 / (1/ca + 1/co); q = f.replace("'", "''"); num = lambda e: 'NULL::double' if e in (None, 'NULL') else e if ('ln(' in e or '**' in e) else f'try_cast({e} as double)'
        if n == 'VIT':
            raw = pd.concat([pd.read_csv(p, sep='\t', dtype=str).rename(columns=lambda z: z.strip()).rename(columns={'CMH P': 'P'})[['CHR', 'BP', 'A1', 'A2', 'MAF', 'P', 'ORX']] for p in sorted(glob.glob(f))]); con.register('raw', raw); src = 'raw'
        elif n == 'JIA': raw = pd.read_csv(f, sep='\t', dtype=str, usecols=[v for v in c.values() if v != 'NULL']); con.register('raw', raw); src = 'raw'
        elif f.endswith('vcf.gz'): src = f"read_csv('{q}', delim='\t', header=false, comment='#', all_varchar=true, columns={{'CHROM':'VARCHAR','POS':'VARCHAR','ID':'VARCHAR','REF':'VARCHAR','ALT':'VARCHAR','QUAL':'VARCHAR','FILTER':'VARCHAR','INFO':'VARCHAR','FMT':'VARCHAR','S':'VARCHAR'}}, auto_detect=false)"
        elif n == 'PSC': L = open(f).read(4000).splitlines(); sk = next(i for i, l in enumerate(open(f)) if l.startswith('#chr')); src = f"read_csv('{q}', delim='{chr(9) if chr(9) in L[sk] else ' '}', header=true, all_varchar=true, skip={sk})"
        else: src = f"read_csv('{q}', delim='\t', header=true, all_varchar=true, quote='', escape='')"
        con.execute(f"create table t as select try_cast({c['chr']} as int) chr, try_cast({c['pos']} as int) pos, upper({c['ea']}) ea, upper({c['oa']}) oa, {num(c['af'])} af, {num(c['b'])} lor, {num(c['s'])} s, {num(c['p'])} p, {num(c.get('info'))} info, {num(c.get('n'))} n from {src} where length({c['ea']})=1 and length({c['oa']})=1 and try_cast({c['chr']} as int) between 1 and 22")
        al = 'least(t.ea,t.oa)=r.a and greatest(t.ea,t.oa)=r.b'; m = {k: con.execute(f"select count(*) from t join r on t.chr=r.chr and t.pos=r.{v} and {al}").fetchone()[0] for k, v in ((37, 'pos37'), (38, 'pos'))}; B = max(m, key=m.get); assert B == bld, m; r.update(match37=m[37], match38=m[38], cases=ca, controls=co)
        x = con.execute(f"select r.*, if(t.ea=r.b,t.af,1-t.af) af, if(t.ea=r.b,1,-1) sg, t.lor, t.s, t.p, t.info, t.n from t join r on t.chr=r.chr and t.pos=r.{'pos37' if B == 37 else 'pos'} and {al}").df()
    r.update(build=B, neff=NE, has_freq=bool(x.af.notna().any()), n_matched=len(x)); x = x[x['info'].isna() | (x['info'] >= .6)]; x = x[x.af.isna() | x.af.between(.01, .99, inclusive='neither')]
    if x.n.notna().any() and not NOF:
        nn = x.n if n != 'IBD' else x.n[~((x.chr == 6) & x.pos.between(25e6, 34e6))]; th = .67 * nn.quantile(.9); r['n_threshold'] = float(th); x = x[x.n >= th]
    x = x[x.p.between(0, 1)]; az = norm.isf(x.p.clip(lower=1e-300) / 2)
    if n in ('SLE', 'VIT'):     # rounded OR: SE from P (exposure) and from N and frequency (outcome), rule 124
        x['z'] = np.sign(x.lor) * az * x.sg; x['beta'] = x.lor * x.sg; x['se'] = np.where(x.lor != 0, x.lor.abs() / np.maximum(az, 1e-6), np.nan); f0 = np.sqrt(2 / (NE * x.af_EUR * (1 - x.af_EUR))); k = (x.lor.abs() >= .1) & (az > 1); cal = float((x.se[k] / f0[k]).median()); r.update(se_calibration=cal, n_OR1=int((x.lor == 0).sum()), n_lor_missing=int(x.lor.isna().sum())); x['se_out'] = cal * f0; x['beta_out'] = x.z * x.se_out; x = x[x.lor.notna()]
    else: x = x[(x.s > 0) & np.isfinite(x.lor)]; x['beta'], x['se'] = x.lor * x.sg, x.s; x['z'] = x.beta / x.se; x['beta_out'], x['se_out'] = x.beta, x.se; r['corr_absz_vs_p'] = float(np.corrcoef(x.z.abs().clip(upper=30), np.minimum(norm.isf(x.p.clip(lower=1e-300) / 2), 30))[0, 1])
    x = x.sort_values('p').drop_duplicates(['chr', 'pos'], keep=False); r.update(n_final=len(x), n_gws_noMHC=int(((x.p < 5e-8) & ~((x.chr == 6) & x.pos.between(25e6, 34e6))).sum()), se_rel_quantiles=x.se.quantile([.05, .5, .95]).round(4).tolist())
    if r['has_freq']: r['af_corr'] = float(x.af.corr(x.af_EUR))
    x[['chr', 'pos', 'a', 'b', 'rsid', 'af_EUR', 'af', 'beta', 'se', 'p', 'z', 'beta_out', 'se_out']].sort_values(['chr', 'pos']).to_parquet(f'{O}/{TAG}.parquet', index=False); json.dump(r, open(f'{O}/{TAG}.json', 'w'), default=float, indent=1); print(r)

# ---------- mr_instruments ----------
# (rules 122-125, 129): instrument selection (plink clump r2<0.001, 10 Mb, 1000G EUR), harmonisation, both directions. No MR estimate is computed here.
# Outputs autoimmune_mr/instruments.tsv (every clumped instrument with status) and autoimmune_mr/instrument_counts.tsv.
if STEP == 'mr_instruments':
    ALT = os.environ.get('AIMR_ALT') == '1'; O = f'{RES}/autoimmune_mr' + ('/t1d_noNfilter' if ALT else ''); os.makedirs(O, exist_ok=True); I = f'{RES}/interim/aimr'; T = f'{I}/clump'; os.makedirs(T, exist_ok=True); con = duckdb.connect(); con.execute("set threads=6; set memory_limit='8GB'")
    CO = ['MVP', 'UKB', 'FINNGEN', 'MGI']; CC = dict(MVP=(5910, 443358), UKB=(2267, 414840), FINNGEN=(5538, 372159), MGI=(1108, 48894)); NEFF = {k: 4 / (1/a + 1/b) for k, (a, b) in CC.items()}
    VER = {'NHL_EUR': CO, 'NHL_noUKB': ['MVP', 'FINNGEN', 'MGI'], 'NHL_US': ['MVP', 'MGI'], 'NHL_MGI': ['MGI']}
    PAIR = [(d, 'NHL_EUR', 'main') for d in ['RA', 'PSC', 'MS', 'PBC', 'SLE', 'JIA', 'VIT']] + [('PSO', 'NHL_noUKB', 'main'), ('T1D', 'NHL_US', 'main'), ('IBD', 'NHL_MGI', 'main'), ('IBD', 'NHL_EUR', 'descriptive')]
    if ALT: PAIR = [('T1D_noN', 'NHL_US', 'sensitivity')]; VER = {'NHL_US': VER['NHL_US']}      # rule 135-136
    REG = [('PTPN22',1,112.8,114.9),('TNFAIP3',6,137.0,138.9),('SH2B3/ATXN2',12,110.4,112.6),('16p11.2',16,28.0,31.4),('TNFRSF14/MMEL1',1,2.0,3.2),('STAT4',2,190.5,191.7),('CTLA4/CD28',2,203.2,204.4),('BACH2',6,89.4,90.8),('IRF5/TNPO3',7,128.4,129.5),('IL2RA',10,5.5,6.6),('CLEC16A',16,10.4,11.8),('TYK2',19,9.8,10.9),('CD40',20,45.6,46.7)]
    cols = ','.join(f'beta_NHL_{c}_EUR b_{c}, se_NHL_{c}_EUR s_{c}, af_NHL_{c}_EUR f_{c}' for c in CO)
    con.execute(f"create table nhl as select chr,pos,a,b,{cols} from '{RES}/meta/NHL_ALL_wide.parquet' where length(a)=1 and length(b)=1 and chr between 1 and 22 and ({' or '.join(f'se_NHL_{c}_EUR>0' for c in CO)})")
    def ivw(x, cs):
        w = np.array([1 / x[f's_{c}']**2 for c in cs], float); b = np.array([x[f'b_{c}'] for c in cs], float); f = np.array([x[f'f_{c}'] for c in cs], float); ne = np.array([[NEFF[c]] for c in cs]); ok = np.isfinite(w) & np.isfinite(b) & (w > 0); w = np.where(ok, w, 0); b = np.where(ok, b, 0); s = w.sum(0); m = ok & np.isfinite(f)
        with np.errstate(all='ignore'): return (w * b).sum(0) / s, np.where(s > 0, 1 / np.sqrt(s), np.nan), (np.where(m, f, 0) * ne).sum(0) / (m * ne).sum(0), ok.sum(0)
    def clump(x, tag):
        x = x.sort_values(['chr', 'pos']).drop_duplicates('rsid').reset_index(drop=True); x[['rsid', 'p']].rename(columns={'rsid': 'SNP', 'p': 'P'}).to_csv(f'{T}/{tag}.txt', sep='\t', index=False)
        for e in ('clumped',):
            if os.path.exists(f'{T}/{tag}.{e}'): os.remove(f'{T}/{tag}.{e}')
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--extract', f'{T}/{tag}.txt', '--clump', f'{T}/{tag}.txt', '--clump-p1', '5e-8', '--clump-p2', '5e-8', '--clump-r2', '0.001', '--clump-kb', '10000', '--memory', '3000', '--threads', '4', '--out', f'{T}/{tag}'], stdout=subprocess.DEVNULL)
        return x[x.rsid.isin(pd.read_csv(f'{T}/{tag}.clumped', sep=r'\s+').SNP)].copy() if os.path.exists(f'{T}/{tag}.clumped') else x.iloc[:0].copy()
    def psafe(x):      # order by z where the file P underflows
        return np.where(x.p > 1e-300, x.p, np.maximum(10.0 ** np.maximum(norm.logsf(x.z.abs()) / np.log(10) + np.log10(2), -307), 1e-307))
    def harm(h):       # exposure (bx,sx,fx) and outcome (by,sy,fy), both per allele b
        pal = [set(q) in ({'A', 'T'}, {'C', 'G'}) for q in zip(h.a, h.b)]; h['palindromic'] = pal; st = np.where(h.by.isna() | ~(h.sy > 0), 'missing in outcome', 'used').astype(object); u = st == 'used'
        amb = lambda f: f.isna() | f.between(.42, .58); st[u & h.palindromic & (h.fx.isna() | h.fy.isna())] = 'palindromic, no frequency'; u = st == 'used'
        st[u & h.palindromic & (amb(h.fx) | amb(h.fy) | ((h.fx > .5) != (h.fy > .5)))] = 'palindromic, ambiguous'; u = st == 'used'; st[u & ((h.fx - h.fy).abs() > .2)] = 'frequency difference >0.2'; u = st == 'used'; st[u & ~((h.bx / h.sx)**2 >= 10)] = 'F<10'; h['status'] = st; return h
    A = []; C = []; done = {}
    con.execute(f"create table r as select chr,pos,a,b,rsid,af_EUR from '{RES}/ref/ref1kg.parquet' where length(a)=1 and length(b)=1 and af_EUR>0.01 and af_EUR<0.99 qualify count(*) over (partition by chr,pos)=1")
    RIV = {}
    for v, cs in VER.items():      # reverse instruments
        x = con.execute("select n.*, r.rsid, r.af_EUR from nhl n join r using(chr,pos,a,b) where not (chr=6 and pos between 25000000 and 34000000)").df() if 'X' not in done else done['X']; done['X'] = x; x = x.copy(); x['bx'], x['sx'], x['fx'], x['k'] = ivw(x, cs); x['z'] = x.bx / x.sx; x['p'] = 2 * norm.sf(x.z.abs()); x = x[(x.p < 5e-8) & (x.fx.isna() | x.fx.between(.01, .99))]; RIV[v] = clump(x, f"rev_{v}{'_alt' if ALT else ''}"); print('reverse', v, 'GWS', len(x), 'IV', len(RIV[v]), 'k', RIV[v].k.tolist(), flush=True)
    for d, v, role in PAIR:
        q = json.load(open(f'{I}/{d}.json')); x = con.execute(f"select * from '{I}/{d}.parquet' where p<5e-8 and not (chr=6 and pos between 25000000 and 34000000)").df(); x['p'] = psafe(x); iv = clump(x, f'fwd_{d}')
        con.register('iv', iv); h = con.execute("select iv.chr,iv.pos,iv.a,iv.b,iv.rsid,iv.af_EUR,iv.af fx,iv.beta bx,iv.se sx,iv.p px,n.* exclude(chr,pos,a,b) from iv left join nhl n using(chr,pos,a,b)").df(); h['by'], h['sy'], h['fy'], h['k'] = ivw(h, VER[v])
        for c in VER[v]: h[f'by_no{c}'], h[f'sy_no{c}'] = ivw(h, [z for z in VER[v] if z != c])[:2] if len(VER[v]) > 1 else (np.nan, np.nan)
        h = harm(h); h.insert(0, 'direction', 'forward'); h.insert(1, 'disease', d); h.insert(2, 'version', v); h.insert(3, 'role', role); h['nx'] = q['neff']; h['ny'] = sum(NEFF[c] for c in VER[v]); A.append(h); C.append(dict(direction='forward', disease=d, version=v, role=role, n_gws=len(x), n_clumped=len(iv), **h.status.value_counts().to_dict()))
        iv = RIV[v]; con.register('iv2', iv)
        if len(iv):
            h = con.execute(f"select iv2.*, t.beta_out as \"by\", t.se_out as sy, t.af as fy from iv2 left join '{I}/{d}.parquet' t using(chr,pos,a,b)").df().rename(columns={'p': 'px'}).drop(columns='z')
            for c in VER[v]: h[f'bx_no{c}'], h[f'sx_no{c}'] = ivw(h, [z for z in VER[v] if z != c])[:2] if len(VER[v]) > 1 else (np.nan, np.nan)
            h = harm(h); h.insert(0, 'direction', 'reverse'); h.insert(1, 'disease', d); h.insert(2, 'version', v); h.insert(3, 'role', role); h['ny'] = q['neff']; h['nx'] = sum(NEFF[c] for c in VER[v]); A.append(h)
        C.append(dict(direction='reverse', disease=d, version=v, role=role, n_clumped=len(iv), **(h.status.value_counts().to_dict() if len(iv) else {})))
    A = pd.concat(A, ignore_index=True).sort_values(['direction', 'disease', 'version', 'chr', 'pos']).reset_index(drop=True); A['shared_region'] = [next((n for n, c, s, e in REG if c == ch and s * 1e6 <= p <= e * 1e6), '') for ch, p in zip(A.chr, A.pos)]; A.to_csv(f'{O}/instruments.tsv', sep='\t', index=False)
    C = pd.DataFrame(C).fillna(0); C.to_csv(f'{O}/instrument_counts.tsv', sep='\t', index=False); print(C.to_string())

# ---------- t1d_compare ----------
# (rule 135): instruments with vs without the per-variant N filter. Writes autoimmune_mr/t1d_noNfilter/instrument_changes.tsv, key_variants.tsv
if STEP == 't1d_compare':
    O = f'{RES}/autoimmune_mr'; D = f'{O}/t1d_noNfilter'; I = f'{RES}/interim/aimr'; r = lambda p: pd.read_csv(p, sep='\t'); q = lambda x: x[x.direction == 'forward']; A = q(r(f'{O}/instruments.tsv')); A = A[A.disease == 'T1D']; B = q(r(f'{D}/instruments.tsv')); con = duckdb.connect()
    k = "(rsid in ('rs2476601','rs3184504','rs689','rs3842753') or (chr=11 and pos between 1900000 and 2400000) or (chr=1 and pos between 113000000 and 114600000) or (chr=12 and pos between 110900000 and 112000000))"
    Z = con.execute(f"select n.*, f.rsid is not null in_filtered from '{I}/T1D_noN.parquet' n left join '{I}/T1D.parquet' f using(chr,pos,a,b) where {k.replace('rsid','n.rsid').replace('chr=','n.chr=').replace('pos ','n.pos ')} and n.p<5e-8").df() if False else con.execute(f"select * from '{I}/T1D_noN.parquet' where {k} and p<5e-8 order by abs(z) desc").df(); F = set(con.execute(f"select rsid from '{I}/T1D.parquet' where {k}").df().rsid)
    ids = sorted(set(A.rsid) | set(B.rsid) | {'rs2476601', 'rs3184504', 'rs689', 'rs3842753'}); open(f'{I}/clump/cmp.txt', 'w').write('\n'.join(ids)); subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--extract', f'{I}/clump/cmp.txt', '--r2', '--ld-window-kb', '10000', '--ld-window', '99999', '--ld-window-r2', '0', '--memory', '2000', '--out', f'{I}/clump/cmp'], stdout=subprocess.DEVNULL)
    L = pd.read_csv(f'{I}/clump/cmp.ld', sep=r'\s+'); d = {}
    for x in L.itertuples(): d[(x.SNP_A, x.SNP_B)] = d[(x.SNP_B, x.SNP_A)] = x.R2
    sa, sb = set(A.rsid), set(B.rsid); F2 = set(con.execute("select rsid from '%s/T1D.parquet' where rsid in (%s)" % (I, ','.join(repr(s) for s in sb | sa))).df().rsid); R = []
    for x in B[~B.rsid.isin(sa)].itertuples():
        n = [(d.get((x.rsid, y.rsid), 0), y.rsid) for y in A[(A.chr == x.chr) & ((A.pos - x.pos).abs() < 1e7) & ~A.rsid.isin(sb)].itertuples()]; m = max(n, default=(0, None)); R.append(dict(change='新增' if m[0] < .1 else '替换原工具', rsid=x.rsid, chr=x.chr, pos=x.pos, px=x.px, status=x.status, was_removed_by_N_filter=x.rsid not in F2, replaces=m[1] if m[0] >= .1 else None, r2=m[0] if m[0] >= .1 else None, beta_T1D=x.bx, beta_NHL=getattr(x, 'by'), se_NHL=x.sy, shared_region=x.shared_region))
    for x in A[~A.rsid.isin(sb)].itertuples():
        m = max([(d.get((x.rsid, y.rsid), 0), y.rsid) for y in B[(B.chr == x.chr) & ((B.pos - x.pos).abs() < 1e7)].itertuples()], default=(0, None)); R.append(dict(change='不再入选', rsid=x.rsid, chr=x.chr, pos=x.pos, px=x.px, status=x.status, replaces=m[1], r2=m[0], beta_T1D=x.bx, beta_NHL=getattr(x, 'by'), se_NHL=x.sy, shared_region=x.shared_region))
    R = pd.DataFrame(R).sort_values(['chr', 'pos']); R.to_csv(f'{D}/instrument_changes.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(R.to_string()); print('common', len(sa & sb))
    for n, g in Z.groupby('chr'): print('chr', n); print(g[['rsid', 'pos', 'p', 'z', 'af']].head(4).to_string())
    print(B[(B.chr.isin([1, 11, 12])) & (B.pos.between(1.9e6, 2.4e6) | B.pos.between(110.9e6, 114.6e6))][['rsid', 'chr', 'pos', 'px', 'status', 'bx', 'by', 'sy', 'fx', 'fy']]); print({s: s in F for s in ('rs2476601', 'rs3184504', 'rs689', 'rs3842753')})
    for s in ('rs2476601', 'rs3184504', 'rs689', 'rs3842753'): print(s, 'IV' if s in sb else 'no', sorted([(round(v, 4), b) for (a, b), v in d.items() if a == s and b in sb], reverse=True)[:3])
