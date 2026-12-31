"""Harmonised 7-subtype matrix -> LDSC input files; NHL lead lookup for the locus-level ASSET analysis (which subtypes drive each NHL locus; no genome-wide ASSET scan).
usage: 10a_asset_input.py sumstats | loci"""
import sys, itertools, duckdb, numpy as np, pandas as pd
from scipy.stats import norm, chi2
from config import *
TR = {'FL': ['FL_U47'], 'DLBCL': ['DLBCL_PUB'], 'CLL': ['CLL_U47'], 'MZL': ['MZL_PUB'], 'LPLWM': ['LPLWM_PUB'], 'MCL': ['MCL_FINNGEN'], 'TNK': ['TNK_FINNGEN', 'TNK_UKB']}
T = list(TR); con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=8; set memory_limit='10GB'")
u = ' union all '.join(f"select chr,pos,a,b,rsid,af,beta,se,'{t}' t from '{U if f in NEFF47 else RES}/interim/qc/{f}.parquet' where iref=''" for t, l in TR.items() for f in l)
W = f"{U}/interim/subtypes_wide.parquet"
if sys.argv[1] == 'sumstats':
    import pyarrow.parquet as pq
    w = None
    for c in range(1, 23):      # per chromosome: small hash tables, no spilling
        x = con.execute(f"select chr,pos,a,b,any_value(rsid) rsid, avg(af)::FLOAT af," + ','.join(f"(sum(beta/(se*se)) filter (t='{t}')/sum(1/(se*se)) filter (t='{t}'))::FLOAT beta_{t}, (1/sqrt(sum(1/(se*se)) filter (t='{t}')))::FLOAT se_{t}" for t in T) + f" from ({u}) where chr={c} group by chr,pos,a,b order by pos").to_arrow_table()
        w = w or pq.ParquetWriter(W, x.schema, compression='zstd'); w.write_table(x); print(c, x.num_rows, flush=True)
    w.close()
    ti = pd.DataFrame([dict(trait=t, ncase=sum(F[f][3] for f in l), ncntl=sum(F[f][4] for f in l), neff=sum(NEFF47.get(f) or 4/(1/F[f][3]+1/F[f][4]) for f in l)) for t, l in TR.items()]); ti.to_csv(f'{U}/asset/traits.tsv', sep='\t', index=False); print(ti)
    for r in ti.itertuples():
        con.execute(f"copy (select rsid SNP, b A1, a A2, beta_{r.trait}/se_{r.trait} Z, {r.neff} N from '{W}' w semi join (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) h on w.rsid=h.SNP where beta_{r.trait} is not null and not (chr=6 and pos between 25000000 and 34000000)) to '{U}/interim/asset/{r.trait}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
    print(con.execute(f"select count(*)," + ','.join(f'count(beta_{t}) {t}' for t in T) + f" from '{W}'").df())
else:   # loci: NHL lead variants (NHL_ALL + NHL_EUR), or the best r2>=0.8 EUR proxy when the lead is absent from the subtype matrix
    from loci_lib import *
    L = pd.concat([pd.read_csv(f'{RES}/loci/{t}_loci.tsv', sep='\t').assign(src=t) for t in ('NHL_ALL', 'NHL_EUR')]); out = []
    for r in L.drop_duplicates('locus').itertuples():
        d = con.execute(f"select * from '{W}' where chr={r.chr} and pos between {r.pos38}-500000 and {r.pos38}+500000").df(); d['n'] = d[[f'beta_{t}' for t in T]].notna().sum(axis=1)
        a, b = sorted((r.effect_allele, r.other_allele)); x = d[(d.pos == r.pos38) & (d.a == a) & (d.b == b)]; how = 'lead'
        if x.empty or x.n.iloc[0] < 6:
            pr = None
            if isinstance(r.rsid, str):
                subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', 'in-phase', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--out', f'{TMP}/as_{r.chr}_{r.pos38}'], stdout=subprocess.DEVNULL)
                try:
                    ld = pd.read_csv(f'{TMP}/as_{r.chr}_{r.pos38}.ld', sep=r'\s+'); m = d.merge(ld[['SNP_B', 'R2']], left_on='rsid', right_on='SNP_B').sort_values(['n', 'R2'], ascending=False); pr = m[m.SNP_B != r.rsid]
                except FileNotFoundError: pass
            if pr is not None and len(pr) and (x.empty or pr.n.iloc[0] > x.n.iloc[0]): x = pr; how = f'proxy {pr.rsid.iloc[0]} r2={pr.R2.iloc[0]:.2f}'
        if x.empty: print('no subtype data', r.locus, r.rsid); continue
        x = x.iloc[[0]].copy(); x.insert(0, 'id', r.locus); x['used'] = how; x['nearest_gene'] = r.nearest_gene; x['src'] = r.src; out.append(x)
    o = pd.concat(out); o.to_csv(f'{U}/interim/asset_input.tsv.gz', sep='\t', index=False); print(o[['id', 'rsid', 'used', 'nearest_gene', 'n']].to_string())
