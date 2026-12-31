"""LDSC input (HapMap3, MHC removed). usage: 22_ldsc_input.py TRAIT..."""
import sys, duckdb, importlib
from config import *
tr = importlib.import_module('20_traits'); L4 = importlib.import_module('04_ldsc'); con = duckdb.connect(); con.execute("set threads=4; set enable_progress_bar=false")
for n in sys.argv[1:]:
    if n.startswith('NHL'): src, z, N = f'{RES}/meta/NHL_ALL_wide.parquet', {'NHL_EUR': 'beta_NHL_EUR/se_NHL_EUR', 'NHL_EUR_noUKB': 'beta_EURLOO_NHL_UKB_EUR/se_EURLOO_NHL_UKB_EUR'}[n], L4.NEFF[n]
    else: src, z, N = f'{RES}/interim/mt/{n}.parquet', 'z', tr.neff(n)
    con.execute(f"copy (select rsid SNP, b A1, a A2, {z} Z, {N} N from '{src}' w semi join (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) h on w.rsid=h.SNP where isfinite({z}) and length(a)=1 and length(b)=1 and not (chr=6 and pos between 25000000 and 34000000)) to '{RES}/interim/mt/{n}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)"); print(n, N, flush=True)
