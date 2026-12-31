"""MAGMA v1.10 SNP-wise mean gene test on NHL_EUR (EUR 1000G LD, GRCh37 rsID; gene window 35 kb up / 10 kb down). N = 4*cases*controls/(cases+controls) ~ 4*cases per SNP."""
import subprocess, duckdb, pandas as pd, os
from concurrent.futures import ThreadPoolExecutor
from config import *
M = f'{RES}/interim/magma'; O = f'{RES}/geneprio'; os.makedirs(M, exist_ok=True); os.makedirs(O, exist_ok=True)
X = SW + '/magma/magma.exe'; con = duckdb.connect(); con.execute("set threads=6; set memory_limit='6GB'; set enable_progress_bar=false")
con.execute(f"""copy (select rsid SNP, greatest(power(10,-nlp_NHL_EUR),1e-300) P, (4*ncase_NHL_EUR)::INT N from '{RES}/meta/NHL_ALL_wide.parquet'
 where isfinite(beta_NHL_EUR) and rsid like 'rs%' and rsid not like '%;%' qualify count(*) over (partition by rsid)=1) to '{M}/p.txt' (format csv, delimiter '\t', header)""")
r = subprocess.run([X, '--annotate', 'window=35,10', '--snp-loc', f'{SW}/1kg.v3/EUR.bim', '--gene-loc', f'{SW}/magma_ref/NCBI37.3.gene.loc', '--out', f'{M}/ann'], capture_output=True, text=True); print(r.stdout[-300:])
def go(c): return subprocess.run([X, '--bfile', f'{SW}/1kg.v3/EUR', '--pval', f'{M}/p.txt', 'ncol=N', '--gene-annot', f'{M}/ann.genes.annot', '--batch', str(c), 'chr', '--out', f'{M}/g'], capture_output=True, text=True).returncode
with ThreadPoolExecutor(4) as e: print(list(e.map(go, range(1, 23))))
g = pd.concat(pd.read_csv(f'{M}/g.batch{c}_chr.genes.out.txt', sep=r'\s+') for c in range(1, 23))
n = pd.read_csv(f'{SW}/magma_ref/NCBI37.3.gene.loc', sep='\t', header=None, usecols=[0, 5], names=list('abcdef')).set_axis(['GENE', 'SYMBOL'], axis=1); g = g.merge(n, on='GENE', how='left').sort_values('P')
g['P_bonf'] = (g.P * len(g)).clip(upper=1); g['MHC'] = (g.CHR == 6) & (g.STOP > 25e6) & (g.START < 34e6); g.to_csv(f'{O}/magma_NHL_EUR_genes.tsv', sep='\t', index=False)
s = g[(g.P_bonf < .05)]; print(len(g), len(s), 'non-MHC', (~s.MHC).sum()); print(s[~s.MHC][['SYMBOL', 'CHR', 'START', 'NSNPS', 'P']].to_string())
