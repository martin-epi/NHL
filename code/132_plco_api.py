"""public GWAS Explorer API - PLCO haematological leads in PLCO CLL (3471). Only positions are sent."""
import json, subprocess, pandas as pd, numpy as np, time
from scipy.stats import norm
from concurrent.futures import ThreadPoolExecutor
from config import *
A = 'https://exploregwas.cancer.gov/api/'; g = lambda u: json.loads(subprocess.run(['curl','-sS','-m','40',A+u], capture_output=True, check=True).stdout); O = f'{RES}/plco'
pd.set_option('display.width', 250)
D = pd.read_csv(f'{O}/replication.tsv', sep='\t'); D = D[D.used.notna()]; U = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t').set_index('rsid')
import duckdb; P = duckdb.sql(f"select rsid,chr,pos from '{RES}/interim/plco/plco.parquet' where rsid in ({','.join(repr(s) for s in D.used)})").df().set_index('rsid')
def f(r):
    try: y = g(f'variants?phenotype_id=3471&sex=all&ancestry=european&chromosome={P.chr[r.used]}&position={P.pos[r.used]}')['data']
    except Exception as x: return dict(lead=r.lead, err=str(x)[:60])
    y = [v for v in y if {v['allele_effect'], v['allele_non_effect']} == {r.effect_allele, r.other_allele}]
    if not y: return dict(lead=r.lead)
    v = y[0]; s = 1 if v['allele_effect'] == r.effect_allele else -1; se = (v['beta_ci_95_high']-v['beta_ci_95_low'])/3.92; return dict(lead=r.lead, used=r.used, beta_cll=s*v['beta'], se_cll=se, P1_cll=norm.sf(s*v['beta']/se), n_cll=v['n'])
with ThreadPoolExecutor(3) as e: C = pd.DataFrame(list(e.map(f, D.itertuples())))
C.to_csv(f'{O}/cll_api.tsv', sep='\t', index=False); print(D[['lead','gene','beta_plco','se_plco']].merge(C, on='lead').round(4).to_string())
