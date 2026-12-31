"""read the 22 METAL files of one IBD trait (read-only) into one parquet. usage: 122_ibd_read.py IBD|CD|UC"""
import sys, duckdb
from config import *
t = sys.argv[1]; con = duckdb.connect(); con.execute(f"set threads=4; set memory_limit='5GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{RES}/interim/ai/tmp_{t}'")
con.execute(f"""copy (select try_cast(CHR as int) chr, try_cast(BP as int) pos, nullif(ALT,'NA') as alt_, nullif(REF,'NA') as ref_, nullif(SNP,'NA') as rsid, MarkerName as mk, upper(Allele1) a1, upper(Allele2) a2, try_cast(Effect as double) b, try_cast(StdErr as double) s, try_cast("P.value" as double) p, Direction dir, 4-length(replace(replace(Direction,'+',''),'-','')) k, try_cast(HetISq as double) i2, try_cast(HetPVal as double) hetp, try_cast("MAF.EUR" as double) maf
 from read_csv('/path/to/public_gwas/IBD/{t}/EUR_{t}_chr*.txt.gz', delim='\t', header=true, all_varchar=true, quote='')) to '{RES}/interim/ai/raw_{t}.parquet' (compression zstd)""")
print(t, con.execute(f"select count(*), count(distinct chr), count(rsid), count(maf), min(length(dir)), max(length(dir)), median(s) from '{RES}/interim/ai/raw_{t}.parquet'").fetchall())
