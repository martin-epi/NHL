"""direction check with textbook risk alleles (positive z for the risk allele expected)."""
import duckdb, pandas as pd, os
from config import *
K = [('rs2476601','A','PTPN22','RA SLE JIA VIT GRAVES HASH T1D HYPO MG'),('rs10488631','C','IRF5/TNPO3','SLE SSc PBC RA'),('rs35677470','A','DNASE1L3','SSc RA SLE'),('rs6897932','C','IL7R','MS'),('rs1800693','C','TNFRSF1A','MS PBC'),('rs3197999','A','MST1','PSC'),('rs3184504','T','SH2B3','PSC T1D HYPO HASH PBC JIA'),('rs33980500','T','TRAF3IP2','PSO'),('rs3087243','G','CTLA4','GRAVES T1D HASH HYPO RA MG'),('rs7574865','T','STAT4','SLE RA SSc PBC JIA'),('rs2104286','T','IL2RA','MS JIA'),('rs1126809','G','TYR','VIT'),('rs34536443','G','TYK2','PSO RA SLE T1D MS'),('rs3853839','G','','')][:-1]
con = duckdb.connect(); L = []
for s, a, g, tr in K:
    for t in tr.split():
        f = f"{RES}/interim/{'mt' if t in ('RA','SLE') else 'ai'}/{t}.parquet"
        if not os.path.exists(f): continue
        for x in con.execute(f"select a,b,z from '{f}' where rsid='{s}'").fetchall():
            z = x[2] if x[1] == a else -x[2] if x[0] == a else None; L.append(dict(trait=t, gene=g, snp=s, risk_allele=a, z_risk=z, ok=None if z is None else z > 0))
d = pd.DataFrame(L).sort_values(['trait', 'snp']); d.to_csv(f'{RES}/autoimmune_pilot/qc/sign_check.tsv', sep='\t', index=False); print(d.to_string())
