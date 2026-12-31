"""Raw file -> normalised full parquet (no filtering). usage: 01_extract.py KEY"""
import sys, duckdb, time
from config import *
k = sys.argv[1]; path, m, anc, nca, nco, *_ = F[k]; t = time.time()
con = duckdb.connect(); con.execute("set memory_limit='3GB'; set threads=2; set preserve_insertion_order=false; "
    f"set temp_directory='{RES}/interim/tmp_{k}'")
D = lambda x: 'NULL::DOUBLE' if x == 'NULL' else f'try_cast({x} as DOUBLE)'
if m['beta'] == 'MVP':   # OR + 95% CI -> beta, SE
    b = 'case when try_cast(odds_ratio as DOUBLE)>0 then ln(try_cast(odds_ratio as DOUBLE)) end'
    s = 'case when try_cast(ci_lower as DOUBLE)>0 and try_cast(ci_upper as DOUBLE)>0 then (ln(try_cast(ci_upper as DOUBLE))-ln(try_cast(ci_lower as DOUBLE)))/(2*1.96) end'
else: b, s = D(m['beta']), D(m['se'])
n = m['nlp']
nlp = f"case when try_cast({n[2:]} as DOUBLE)>0 then -log10(try_cast({n[2:]} as DOUBLE)) end" if n.startswith('p:') else D(n)
eaf = D(m['eaf']) if m['eaf'] else f"({nca}*{D(m['afca'])}+{nco}*{D(m['afco'])})/{nca+nco}"
comp = ", compression='gzip'" if path.endswith('gz') else ''
out = f'{RES}/interim/raw/{k}.parquet'
con.execute(f"""copy (select replace(replace({m['chr']},'chr',''),'23','X') as chr, try_cast({m['pos']} as BIGINT) as pos,
 upper({m['ea']}) ea, upper({m['oa']}) oa, {eaf} eaf, {b} beta, {s} se, {nlp} nlp, {D(m['info'])} info,
 {D(m['afca'])} af_case, {D(m['afco'])} af_ctrl, ({m['fail']}) fail, {m['rsid']}::VARCHAR rsid, {D(m['ntot'])} n
 from read_csv('{ROOT}/{path}', delim='{m['delim']}', header=true, all_varchar=true, quote=''{comp}))
 to '{out}' (format parquet, compression zstd)""")
print(k, con.execute(f"select count(*) from '{out}'").fetchone()[0], round(time.time()-t), 's', flush=True)
