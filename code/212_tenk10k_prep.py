"""leads and r2>=0.8 proxies (1000G EUR) of the 30 loci -> interim/tenk10k/leads.tsv, proxies.tsv; NHL_EUR statistics -> gwas.parquet"""
import os, subprocess, duckdb, pandas as pd
from config import *
O = f'{RES}/interim/tenk10k'; os.makedirs(O, exist_ok=True); L = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); con = duckdb.connect(); con.execute("set threads=6; set memory_limit='6GB'"); con.register('L', L)
G = con.execute(f"select L.region,w.chr,w.pos,w.a,w.b,w.rsid,beta_NHL_EUR::double beta,se_NHL_EUR::double se,nlp_NHL_EUR::double nlp,af_NHL_EUR::double af from '{RES}/meta/NHL_ALL_wide.parquet' w join L on w.chr=L.chr and w.pos between L.start and L.end where isfinite(beta_NHL_EUR) and af_NHL_EUR>0.01 and af_NHL_EUR<0.99").df(); G.to_parquet(f'{O}/gwas.parquet')
E = pd.read_csv(f'{RES}/loci/NHL_EUR_loci_tiered.tsv', sep='\t'); R, P = [], []
for r in L.itertuples():
    g = G[G.region == r.region]; t = g.loc[g.nlp.idxmax()]; q = E[(E.chr == r.chr) & (E.pos38 >= r.start) & (E.pos38 <= r.end) & (E.region != 'MHC')].sort_values('P'); el = q.iloc[0].rsid if len(q) else ''; z = g[g.rsid == r.rsid]
    R.append(dict(region=r.region, chr=r.chr, pos=r.pos, lead=r.rsid, lead_P_EUR=10**-z.nlp.iloc[0] if len(z) else None, EUR_locus_lead=el, EUR_top=t.rsid, EUR_top_P=10**-t.nlp))
    for k, s in {'lead': r.rsid, 'EUR_lead': el}.items():
        if not s: continue
        o = f'{O}/ld_{s}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(r.chr), '--ld-snp', s, '--r2', '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.1', '--memory', '2000', '--threads', '2', '--out', o], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        d = pd.read_csv(o + '.ld', sep=r'\s+')[['SNP_B', 'R2']] if os.path.exists(o + '.ld') else pd.DataFrame(dict(SNP_B=[s], R2=[1.])); R[-1][k + '_in_panel'] = os.path.exists(o + '.ld'); P.append(d.rename(columns=dict(SNP_B='rsid', R2='r2')).assign(region=r.region, which=k))
P = pd.concat(P).merge(G[['region', 'rsid', 'chr', 'pos', 'a', 'b']], on=['region', 'rsid'], how='left'); P.to_csv(f'{O}/proxies.tsv', sep='\t', index=False); R = pd.DataFrame(R)
for k in ('lead', 'EUR_lead'): R[f'n_proxy_{k}'] = R.region.map(P[(P.which == k) & (P.r2 >= .8)].groupby('region').size())
m = P[(P.which == 'lead')].merge(R[['region', 'EUR_locus_lead']], on='region'); R['r2_leads'] = R.region.map(m[m.rsid == m.EUR_locus_lead].set_index('region').r2); R.to_csv(f'{O}/leads.tsv', sep='\t', index=False); print(R.to_string())
