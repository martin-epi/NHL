# LD-independent SNPs: 1000G EUR (GRCh37 rsID), SNPs shared with NHL_EUR_noUKB, MAF>=0.01, --indep-pairwise 200kb 1 0.3
python -c "
import duckdb;from config import *
duckdb.sql(f\"copy (select r.rsid from '{RES}/meta/NHL_ALL_wide.parquet' w join '{RES}/ref/ref1kg.parquet' r using(chr,pos,a,b) where isfinite(w.beta_EURLOO_NHL_UKB_EUR) and length(a)=1 and length(b)=1 and r.af_EUR between 0.01 and 0.99 and r.rsid like 'rs%') to '{RES}/interim/mt/snps.txt' (header false)\")"
P=/path/to/software/plink_win64_20230116/plink.exe
seq 1 22 | xargs -P 5 -I{} $P --bfile /path/to/software/1kg.v3/EUR --chr {} --extract ../interim/mt/snps.txt --indep-pairwise 200kb 1 0.3 --memory 2500 --threads 2 --out ../interim/mt/ind{} > /dev/null
cat ../interim/mt/ind*.prune.in | sort -u > ../interim/mt/indep.txt; wc -l ../interim/mt/indep.txt; grep -il error ../interim/mt/ind*.log
