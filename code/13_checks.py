"""(1) IVW implementation vs METAL (chr22, 7 cohorts); (2) r2 between unreported leads and any known lymphoid SNP within 10 Mb (EUR)."""
import subprocess, shutil, glob, duckdb, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
from loci_lib import known
con = duckdb.connect(); D = f'{RES}/interim/metal'; S = META['NHL_ALL']
cmd = ['SCHEME STDERR', 'MARKER id', 'ALLELE b a', 'EFFECT beta', 'STDERR se', 'PVALUE p', 'SEPARATOR TAB']
for s in S:
    con.execute(f"copy (select chr||':'||pos||':'||a||':'||b||':'||iref id,a,b,beta,se,power(10,-nlp) p from '{RES}/interim/qc/{s}.parquet' where chr=22 and iref='') to '{D}/{s}.txt' (format csv, delimiter '\t', header)"); cmd.append(f'PROCESS {s}.txt')
open(f'{D}/run.txt', 'w').write('\n'.join(cmd + ['OUTFILE metal_chr22_ .tbl', 'ANALYZE HETEROGENEITY', 'QUIT', '']))
exe = [x for x in glob.glob(SW + '/METAL/Windows-metal/generic-metal/*') if x.lower().endswith(('metal', 'metal.exe'))][0]; shutil.copy(exe, f'{D}/metal.exe')
r = subprocess.run([f'{D}/metal.exe', 'run.txt'], cwd=D, capture_output=True, text=True); print(r.stdout[-300:])
m = pd.read_csv(f'{D}/metal_chr22_1.tbl', sep='\t'); w = con.execute(f"select chr||':'||pos||':'||a||':'||b||':'||iref id,b,beta_NHL_ALL,se_NHL_ALL,Q_NHL_ALL from '{RES}/meta/NHL_ALL_wide.parquet' where chr=22 and iref=''").df().merge(m, left_on='id', right_on='MarkerName')
# this Windows METAL build prints HetChiSq as '.3f': Q not comparable
e = np.where(w.Allele1.str.upper() == w.b, w.Effect, -w.Effect); t = dict(n=len(w), max_abs_beta_diff=np.abs(e - w.beta_NHL_ALL).max(), max_abs_se_diff=np.abs(w.StdErr - w.se_NHL_ALL).max(), max_abs_log10P_diff=np.abs(np.log10(w['P-value'].clip(1e-300)) - np.log10((2*norm.sf(np.abs(w.beta_NHL_ALL/w.se_NHL_ALL))))).max()); print(t); pd.DataFrame([t]).to_csv(f'{RES}/qc/metal_check.tsv', sep='\t', index=False)
k = known()
for ch, rs in ((3, 'rs56278785'), (6, 'rs66867810'), (12, 'rs9668139'), (3, 'rs10511017')):
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', rs, '--chr', str(ch), '--ld-window-kb', '10000', '--ld-window', '9999999', '--ld-window-r2', '0.05', '--memory', '3000', '--out', f'{D}/ld_{rs}'], stdout=subprocess.DEVNULL)
    l = pd.read_csv(f'{D}/ld_{rs}.ld', sep=r'\s+'); h = l[l.SNP_B.isin(k.rsid)]; p = duckdb.sql(f"select pos from '{RES}/ref/ref1kg.parquet' where rsid='{rs}'").fetchone()[0]; x = k[k.chr == ch]; j = (x.pos - p).abs().idxmin(); print(rs, 'n r2>0.05', len(l), 'known in LD', h[['SNP_B', 'R2']].values.tolist(), 'nearest known', x.rsid[j], x.lab[j], round(abs(x.pos[j] - p) / 1e6, 2), 'Mb')
