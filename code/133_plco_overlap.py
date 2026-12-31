"""PLCO sample overlap with the discovery meta: LDSC input and z correlation at null LD-pruned SNPs (rule 83)."""
import duckdb, pandas as pd, numpy as np
from config import *
con = duckdb.connect(); con.execute("set threads=3; set enable_progress_bar=false"); P = f'{RES}/interim/plco/plco.parquet'; W = f'{RES}/meta/NHL_ALL_wide.parquet'
con.execute(f"copy (select distinct on (rsid) rsid SNP, b A1, a A2, beta/se Z, {4/(1/1495+1/67500)} N from '{P}' where n>=46000 and chr<=22 and not (chr=6 and pos between 25000000 and 34000000) and (a||b) not in ('AT','TA','CG','GC') and rsid in (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) and beta*beta/se/se<80) to '{RES}/interim/ai/PLCO.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
con.execute(f"create table i as select column0 rsid from read_csv('{RES}/interim/mt/indep.txt', header=false, all_varchar=true)"); R = []
for n in ('NHL_EUR', 'NHL_MVP_EUR', 'NHL_UKB_EUR', 'NHL_FINNGEN_EUR', 'NHL_MGI_EUR'):
    src, z = (W, f'beta_{n}/se_{n}') if n == 'NHL_EUR' else (f'{RES}/interim/qc/{n}.parquet', 'w.beta/w.se'); z = z if n != 'NHL_EUR' else 'w.beta_NHL_EUR/w.se_NHL_EUR'
    x = con.execute(f"select p.beta/p.se z1, {z} z2 from '{P}' p join '{src}' w using (chr,pos,a,b) where p.rsid in (select rsid from i) and p.chr<=22 and not (p.chr=6 and p.pos between 25000000 and 34000000)").df().dropna(); q = x[(x.z1.abs() < 2) & (x.z2.abs() < 2)]; r = q.z1.corr(q.z2); R.append(dict(cohort=n, n_snp=len(q), r=r, se=len(q)**-.5, z=r*len(q)**.5, r_all=x.z1.corr(x.z2)))
R = pd.DataFrame(R); R.to_csv(f'{RES}/plco/overlap_z.tsv', sep='\t', index=False); print(R.round(4).to_string())
