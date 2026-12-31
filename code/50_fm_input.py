"""Fine-mapping input: per-locus statistics (NHL_EUR, NHL_EAS, NHL_ALL, per-variant effective N) and LD panels (1000G EUR hg38 n=489 SNVs; 1kg.v3 EUR/EAS for SuSiEx)."""
import duckdb, pandas as pd, numpy as np, subprocess, os
from config import *
O = f'{RES}/interim/finemap'; con = duckdb.connect(); con.execute('set threads=5'); con.execute('set enable_progress_bar=false'); W = f"{RES}/meta/NHL_ALL_wide.parquet"
e, a = (pd.read_csv(f'{RES}/loci/{m}_loci_w500.tsv', sep='\t') for m in ('NHL_EUR', 'NHL_ALL')); e, a = e[e.region != 'MHC'], a[a.region != 'MHC']
s = a[[not ((e.chr == r.chr) & (e.region_start < r.region_end) & (e.region_end > r.region_start)).any() for r in a.itertuples()]]
L = pd.concat([e.assign(set='primary'), s.assign(set='secondary')])[['set', 'chr', 'pos38', 'rsid', 'nearest_gene', 'P', 'I2', 'region_start', 'region_end', 'other_index']].copy()
L['gene'] = L.nearest_gene.str.split(' ').str[0].replace({'MEF2BNB-MEF2B': 'MEF2B', 'ACTA2': 'FAS'}); L['locus'] = L.gene + '_' + L.rsid; L['region_start'] = L.region_start.clip(1); L.to_csv(f'{O}/loci.tsv', sep='\t', index=False); print(L.set.value_counts().to_dict())
C = META['NHL_ALL']; ne = {c: 4 / (1 / F[c][3] + 1 / F[c][4]) for c in C}; col = lambda m: ','.join(f'{x}_{m}' for x in ('beta', 'se', 'nlp', 'af', 'I2'))
con.register('L', L[['locus', 'chr', 'region_start', 'region_end']]); nf = lambda S: '+'.join(f"(case when isfinite(beta_{c}) then {ne[c]} else 0 end)" for c in S)
d = con.execute(f"select L.locus,w.chr,pos,a,b,rsid,iref,{col('NHL_EUR')},{col('NHL_EAS')},{col('NHL_ALL')},{nf(META['NHL_EUR'])} neff_EUR,{nf(META['NHL_EAS'])} neff_EAS,{nf(C)} neff_ALL from '{W}' w join L on w.chr=L.chr and w.pos between L.region_start and L.region_end").df(); d.to_parquet(f'{O}/stats.parquet'); print(d.groupby('locus').size().describe())
rg = L.assign(n=L.locus)[['chr', 'region_start', 'region_end', 'n']]; rg.to_csv(f'{O}/ranges.txt', sep='\t', index=False, header=False)
subprocess.run([PLINK, '--bfile', f'{SW}/1000G_hg38/1KG.EUR.hg38', '--extract', 'range', f'{O}/ranges.txt', '--maf', '0.002', '--make-bed', '--memory', '6000', '--threads', '3', '--out', f'{O}/eur38'], stdout=subprocess.DEVNULL)
m = con.execute(f"select r.chr,r.pos,r.pos37,r.rsid,r.a,r.b from '{RES}/ref/ref1kg.parquet' r join L on r.chr=L.chr and r.pos between L.region_start and L.region_end where rsid like 'rs%'").df().drop_duplicates('rsid', keep=False); m.to_parquet(f'{O}/map.parquet'); m.rsid.to_csv(f'{O}/rs.txt', index=False, header=False)
for p in ('EUR', 'EAS'):
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/{p}', '--extract', f'{O}/rs.txt', '--make-bed', '--memory', '6000', '--threads', '3', '--out', f'{O}/v3_{p}'], stdout=subprocess.DEVNULL)
    b = pd.read_csv(f'{O}/v3_{p}.bim', sep='\t', header=None); print(p, 'panel variants', len(b), 'dup ids', b[1].duplicated().sum())
print(len(pd.read_csv(f'{O}/eur38.bim', sep='\t', header=None)))
