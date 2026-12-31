"""(rules 121-125): one autoimmune GWAS (read-only) -> beta, SE, P on GRCh38 with allele frequency of allele b where the file has one. usage: 190_aimr_input.py NAME [noN] (noN: without the per-variant N filter, rule 135)"""
import sys, glob, json, duckdb, importlib, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
Q = importlib.import_module('111_ai_qc'); T20 = importlib.import_module('20_traits'); n = sys.argv[1]; NOF = 'noN' in sys.argv; TAG = n + ('_noN' if NOF else ''); O = f'{RES}/interim/aimr'; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{O}/tmp_{TAG}'"); r = dict(trait=n)
con.execute(f"create table r as select chr,pos,pos37,rsid,a,b,af_EUR from '{RES}/ref/ref1kg.parquet' where length(a)=1 and length(b)=1 and af_EUR>0.01 and af_EUR<0.99 qualify count(*) over (partition by chr,pos)=1")
if n == 'IBD':      # allele-matched on GRCh38; filters of rule 70; no allele-specific frequency in the file
    NE = sum(4 / (1/a + 1/b) for a, b in [(25042,34915),(7837,438916),(10960,489388),(5183,330270)]); B = 38
    x = con.execute(f"select r.*, null::double af, if(t.a1=r.b,1,-1) sg, t.b lor, t.s, t.p, null::double info, 2/(r.af_EUR*(1-r.af_EUR)*t.s*t.s) n from '{RES}/interim/ai/raw_IBD.parquet' t join r on t.chr=r.chr and t.pos=r.pos and least(t.a1,t.a2)=r.a and greatest(t.a1,t.a2)=r.b where t.s>0 and t.k>=3").df()
else:
    if n in ('RA', 'SLE'): f, c, bld, ca, co = T20.T[n]
    else: f, c, bld, ca, co = Q.T[n]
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
