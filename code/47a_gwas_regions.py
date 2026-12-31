"""NHL_EUR statistics for coloc regions. usage: 47a_gwas_regions.py regions.tsv out.tsv.gz"""
import sys, duckdb, pandas as pd
from config import *
con = duckdb.connect(); con.execute('set threads=4'); L = pd.read_csv(sys.argv[1], sep='\t')
d = con.execute(f"select L.region,w.chr,w.pos,w.a,w.b,w.rsid,beta_NHL_EUR::double beta,se_NHL_EUR::double se,nlp_NHL_EUR::double nlp,af_NHL_EUR::double af from '{RES}/meta/NHL_ALL_wide.parquet' w join L on w.chr=L.chr and w.pos between L.start and L.end where isfinite(beta_NHL_EUR) and af_NHL_EUR>0.01 and af_NHL_EUR<0.99").df(); d.to_csv(sys.argv[2], sep='\t', index=False, float_format='%.7g'); print(d.groupby('region').size().describe())
