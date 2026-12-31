"""Export summary statistics (effect allele = b, GRCh38): NHL_ALL, NHL_EUR, NHL_EAS, NHL_EUR_noUKB, TNK, NFL."""
import duckdb
from config import *
con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=6; set memory_limit='8GB'")
import sys
for n, f, t in [x for x in [('NHL_ALL', 'NHL_ALL', 'NHL_ALL'), ('NHL_EUR', 'NHL_ALL', 'NHL_EUR'), ('NHL_EAS', 'NHL_ALL', 'NHL_EAS'), ('NHL_EUR_noUKB', 'NHL_ALL', 'EURLOO_NHL_UKB_EUR'), ('TNK', 'TNK', 'TNK'), ('NFL', 'NFL', 'NFL')] if len(sys.argv) < 2 or x[0] in sys.argv[1:]]:
    ex = '' if t.startswith('EURLOO') else f", round(af_{t},5) EAF, round(I2_{t},2) I2, round(Q_{t},4) Q, power(10,-nlpQ_{t}) P_Q, k_{t} n_cohorts, ncase_{t}::INT n_cases"
    con.execute(f"copy (select rsid, chr, pos pos_b38, b effect_allele, a other_allele, nullif(iref,'') indel_ref, round(beta_{t},6) beta, round(se_{t},6) se, power(10,-nlp_{t}) P, round(nlp_{t},4) neglog10P{ex} from '{RES}/meta/{f}_wide.parquet' where isfinite(beta_{t}) order by chr,pos) to '{RES}/meta/{n}.tsv.gz' (format csv, delimiter '\t', header, compression gzip)")
    print(n, con.execute(f"select count(*), median(beta_{t}*beta_{t}/(se_{t}*se_{t}))/0.4549364, count(*) filter (nlp_{t}>7.30103) from '{RES}/meta/{f}_wide.parquet' where isfinite(beta_{t})").fetchone(), flush=True)
