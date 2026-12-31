"""one autoimmune GWAS (read-only) -> harmonised GRCh38 SNVs shared with 1000G. usage: 111_ai_qc.py NAME. RA and SLE reuse the step-5 files."""
import sys, os, json, glob, duckdb, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
G = '/path/to/public_gwas/'; HT = dict(chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', af='effect_allele_frequency', b='beta', s='standard_error', p='p_value')
VCF = dict(chr='CHROM', pos='POS', ea='ALT', oa='REF', af='NULL', b="split_part(S,':',1)", s="split_part(S,':',2)", p="10**(-try_cast(split_part(S,':',3) as double))")
T = { # path, columns, build, cases, controls
 'MS': (G+'Multiple sclerosis/GWAS/ieu-b-18.vcf.gz', VCF, 37, 14802, 26703),
 'JIA': (G+'JIA/GCST90010715_buildGRCh37.tsv', dict(chr='chromosome', pos='position', ea='alleleB', oa='alleleA', af='NULL', b='frequentist_add_beta_1', s='frequentist_add_se_1', p='p_value'), 37, 3305, 9196),
 'SSc': (G+'Systemic sclerosis/Lopez-Isac_prePMID_META_GWAS_SSc.meta.txt', dict(chr='CHR', pos='BP', ea='A1', oa="'?'", af='NULL', b='ln(try_cast("OR" as double))', s='NULL', p='P', n='N'), 37, 9095, 17584),
 'PBC': (G+'Primary biliary cholangitis/GCST90061440_buildGRCh37.tsv', dict(HT, af='NULL'), 37, 8021, 16489),
 'PSC': (G+'Primary sclerosing cholangitis/ipscsg2016.result.combined.full.with_header.txt', dict(chr='"#chr"', pos='pos', ea='allele_1', oa='allele_0', af='freq_1', b='ln(try_cast("or" as double))', s='se', p='p', info='mmm_var_info_nonmissing'), 37, 2871, 12019),
 'VIT': (G+'Vitiligo/EUR/GWAS/GWAS123chr*.gz', dict(chr='CHR', pos='BP', ea='A1', oa='A2', af='MAF', b='ln(try_cast(ORX as double))', s='NULL', p='P'), 37, 2853, 37405),
 'PSO': (G+'Psoriasis/EUR/GWAS/GCST90472771.tsv.gz', dict(HT, af='NULL', n='cum_eff_sample_size'), 37, 36466, 458078),
 # T1D: the frequency column refers to the other allele (r with 1000G = -0.998; PTPN22 and SH2B3 effect directions are right), so 1 - freq is used
 'T1D': (G+'Type 1 diabetes/EUR/GWAS/GCST90824163.tsv.gz', dict(HT, af='(1-try_cast(effect_allele_frequency as double)) ** 1', n='n'), 38, 20355, 797363),
 'GRAVES': (G+'Graves/summary_stats_finngen_R13_E4_GRAVES_STRICT.gz', dict(chr='"#chrom"', pos='pos', ea='alt', oa='ref', af='af_alt', b='beta', s='sebeta', p='pval'), 38, 4247, 495939),
 'HASH': (G+"Hashimoto's thyroiditis/ebi-a-GCST90018855.vcf.gz", dict(VCF, af="split_part(S,':',4)"), 37, 15654, 379986),
 'HYPO': (G+'Hypothyroidism/GCST90627769.tsv', dict(HT, n='n'), None, 206532, 1507357),
 'MG': (G+'Myasthenia gravis/GCST90432156.tsv', dict(HT, b='ln(try_cast(odds_ratio as double))'), None, 5708, 432028)}
PZ = ('SSc', 'VIT')       # z rebuilt from P and the sign of log OR (no SE, or OR/SE rounded to 2 decimals)
if __name__ == '__main__':
    n = sys.argv[1]; f, c, bld, ca, co = T[n]; O = f'{RES}/interim/ai'; os.makedirs(O, exist_ok=True); os.makedirs(f'{RES}/autoimmune_pilot/qc', exist_ok=True); con = duckdb.connect(); con.execute(f"set threads=3; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{O}/tmp_{n}'")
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
