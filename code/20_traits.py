"""Extract one auxiliary trait: read-only raw file -> SNVs shared with NHL_EUR_noUKB and 1000G. usage: 20_traits.py NAME"""
import sys, json, duckdb, numpy as np, pandas as pd
from config import *
G = '/path/to/public_gwas/'; X = "try_cast({} as double)"
def ai(k): return f"try_cast(regexp_extract(additional_info,'{k}=([^;]+)',1) as double)"
HT = dict(chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', af='effect_allele_frequency', b='beta', s='standard_error', p='p_value', info='NULL')
BB = dict(HT, s=ai('REGENIE_SE'), info=ai('INFO'))
T = { # path, columns, build, cases, controls (or N), type, set
 'LYM': (ROOT+'/multi-trait/Lymphocyte count/GCST90002316_buildGRCh37.tsv.gz', HT, 37, 524923, None),
 'TL': (ROOT+'/multi-trait/Telomere length/GCST90165257_buildGRCh38.tsv.gz', dict(BB, b='odds_ratio'), 38, 418401, None),   # model ADD-WGR-LR: 'odds_ratio' column holds beta
 'CHIP': (ROOT+'/multi-trait/CHIP/GCST90165261_buildGRCh38.tsv.gz', dict(BB, b=ai('REGENIE_BETA')), 38, 20606, 342869),
 'RA': (ROOT+'/multi-trait/RA/GCST90132223_buildGRCh37.tsv.gz', dict(HT, af='NULL'), 37, 22350, 74823),
 'SLE': (G+'SLE/GWAS/bentham_2015_26502338_sle_efo0002690_1_gwas.sumstats.tsv.gz', dict(chr='chrom', pos='pos', ea='effect_allele', oa='other_allele', af='NULL', b='beta', s='se', p='p', info='NULL'), 37, 5201, 9066),
 'HT': (G+"Hashimoto's thyroiditis/GCST90627771.tsv", HT, None, 12023, 1331755),
 'SJ_UKB': (G+"Sjögren's syndrome/EUR/UKB/GCST90837193.tsv.gz", HT, None, 1229, 399982),
 'SJ_MVP': (G+"Sjögren's syndrome/EUR/MVP/GCST90478853.tsv.gz", dict(HT, b='ln(try_cast(odds_ratio as double))', s='(ln(try_cast(ci_upper as double))-ln(try_cast(ci_lower as double)))/3.919928', info='try_cast(r2 as double)'), None, 1080, 448272)}
def neff(n): a, b = T[n][3:]; return a if b is None else 4 / (1/a + 1/b)
if __name__ == '__main__':
    n = sys.argv[1]; f, c, bld, *_ = T[n]; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{RES}/interim/mt/tmp_{n}'")
    f = f.replace("'", "''"); q = lambda e: X.format(e) if e != 'NULL' and '(' not in e else e
    con.execute(f"""create table t as select try_cast({c['chr']} as int)::tinyint chr, try_cast({c['pos']} as int) pos, upper({c['ea']}) ea, upper({c['oa']}) oa, {q(c['af'])}::float af, ({q(c['b'])})::double beta, ({q(c['s'])})::double se, {q(c['p'])} p, ({q(c['info'])})::float info
      from read_csv('{f}', delim='\t', header=true, all_varchar=true) where length({c['ea']})=1 and length({c['oa']})=1 and try_cast({c['chr']} as int) between 1 and 22 and ({c['af']} is null or (try_cast({c['af']} as double)>0.01 and try_cast({c['af']} as double)<0.99))""")
    r = dict(trait=n, neff=neff(n), n_autosomal_snv_maf01=con.execute('select count(*) from t').fetchone()[0])
    con.execute(f"create table r as select w.chr,w.pos,r.pos37,w.a,w.b,r.rsid,r.af_EUR from '{RES}/meta/NHL_ALL_wide.parquet' w join '{RES}/ref/ref1kg.parquet' r using(chr,pos,a,b) where isfinite(w.beta_EURLOO_NHL_UKB_EUR) and length(a)=1 and length(b)=1 and r.af_EUR between 0.01 and 0.99 qualify count(*) over (partition by w.chr,w.pos,a,b)=1")
    m = {k: con.execute(f"select count(*) from t join r on t.chr=r.chr and t.pos=r.{v} and least(ea,oa)=r.a and greatest(ea,oa)=r.b").fetchone()[0] for k, v in ((37, 'pos37'), (38, 'pos'))}
    r.update(match37=m[37], match38=m[38]); B = max(m, key=m.get); assert bld in (None, B), m; r['build'] = B; r['n_ref_nhl'] = con.execute('select count(*) from r').fetchone()[0]
    con.execute(f"""create table o as select r.chr,r.pos,r.a,r.b,r.rsid,r.af_EUR, if(ea=r.b,t.af,1-t.af) af, if(ea=r.b,1,-1)*{'beta' if n=='SLE' else 'beta/se'} z, info, if(p>0, -log10(p), null) nlp_file, se
      from t join r on t.chr=r.chr and t.pos=r.{'pos37' if B==37 else 'pos'} and least(ea,oa)=r.a and greatest(ea,oa)=r.b where {'p between 0 and 1' if n=='SLE' else 'se>0 and isfinite(beta)'} and (info is null or info>=0.6)
      qualify row_number() over (partition by r.chr,r.pos,r.a,r.b order by info desc nulls last, se)=1""")
    d = con.execute('select * from o order by chr,pos').df(); from scipy.stats import norm, chi2
    if n == 'SLE':   # OR is rounded to 2 decimals: OR=1.00 rows have SE=0 and must not be dropped (would inflate lambda). |z| from P, sign from log OR; OR=1.00 -> seeded random sign; OR missing -> P only
        a = norm.isf(10**-d.nlp_file / 2); rs = np.random.default_rng(1).choice([-1, 1], len(d)); sg = np.where(d.z == 0, rs, np.sign(d.z)); r.update(n_OR1=int((d.z == 0).sum()), n_OR_missing=int(d.z.isna().sum())); mis = d.z.isna(); d['z'] = a * np.where(mis, 1, sg)
    d['nlp'] = -(norm.logsf(d.z.abs()) + np.log(2)) / np.log(10); k = d.nlp_file.notna() & (d.nlp_file < 250)
    r.update(n_final=len(d), n_p_zero=int(d.nlp_file.isna().sum()), corr_nlp_z_vs_file=np.corrcoef(d.nlp[k], d.nlp_file[k])[0, 1], n_nlp_diff_gt0_3=int((abs(d.nlp - d.nlp_file)[k] > .3).sum()), lambda_file_p=chi2.isf(10**-d.nlp_file[k].median(), 1) / .4549364, lambda_z=(d.z**2).median() / .4549364, n_gws=int((d.nlp > 7.30103).sum()), info_min=d['info'].min())
    if d.af.notna().any(): r.update(af_corr=d.af.corr(d.af_EUR), n_afdiff02=int(((d.af - d.af_EUR).abs() > .2).sum())); pal = d.a.isin(['A']) & (d.b == 'T') | (d.a == 'C') & (d.b == 'G'); r['pal_afdiff02'] = int((pal & ((d.af - d.af_EUR).abs() > .2)).sum())
    d['nlp'] = d.nlp_file.where(k, d.nlp); d['nlp'] = d.nlp.fillna(0)   # test P as published; |z| only where the file underflows
    if n == 'SLE': d.loc[mis, 'z'] = np.nan
    d[['chr', 'pos', 'a', 'b', 'rsid', 'af', 'z', 'nlp']].to_parquet(f'{RES}/interim/mt/{n}.parquet')
    json.dump(r, open(f'{RES}/mt/qc/{n}.json', 'w'), default=float, indent=1); print(r)
