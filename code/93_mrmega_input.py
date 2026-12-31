"""Export the same 7-cohort input (variants with >=5 cohorts, as tested by 06_mrmega.py) for the original MR-MEGA. One file per cohort."""
import duckdb, os
from config import *
O = f'{RES}/tools/run_mrmega'; os.makedirs(O, exist_ok=True); S = META['NHL_ALL']; P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
con = duckdb.connect(); con.execute("set enable_progress_bar=false; set threads=6; set memory_limit='8GB'")
k = '+'.join(f'(isfinite(beta_{s}) and beta_{s} is not null)::int' for s in S)
print(con.execute(f"select count(*) n, count(distinct (chr,pos,a,b,iref)) u, count(*) filter (a=b) same from {P} where {k}>=5").df())
for s in S:
    n = F[s][3] + F[s][4]
    con.execute(f"copy (select chr||':'||pos||':'||a||':'||b||':'||iref MARKERNAME, b EA, a NEA, af_{s} EAF, beta_{s} BETA, se_{s} SE, {n} N, chr CHROMOSOME, pos \"POSITION\" from {P} where {k}>=5 and isfinite(beta_{s}) order by chr,pos,a,b,iref) to '{O}/{s}.txt' (delimiter ' ', header, quote '')")
    print(s, os.path.getsize(f'{O}/{s}.txt') // 10**6, 'MB', flush=True)
open(f'{O}/mrmega.in', 'w', newline='\n').write('\n'.join(f'{s}.txt' for s in S))
pc = [l.split('\t') for l in open(f'{RES}/meta/mrmega_axes.tsv').read().splitlines()[1:]]
open(f'{O}/mrmega_ownpc.in', 'w', newline='\n').write('\n'.join(f'{a}.txt {b} {c}' for a, b, c in pc)); assert [p[0] for p in pc] == S
