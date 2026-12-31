#!/bin/bash
# After 01_extract.py for all keys and 02_ref.py: harmonise -> LDSC per file, then metas. Parallelism kept at 4.
one() { python 03_harmonize.py $1 > ../logs/03_$1.log 2>&1 || { echo "FAIL $1"; return; }
  [ -f ../qc/ldsc_$1.json ] || python 04_ldsc.py $1 > ../logs/04_$1.log 2>&1; }
export -f one
printf '%s\n' NHL_MGI_EUR NHL_MVP_AFR NHL_FINNGEN_EUR NHL_UKB_EUR NHL_MVP_EUR NHL_TPMI_EAS NHL_BBJ_EAS TNK_FINNGEN TNK_UKB MCL_FINNGEN FL_PUB DLBCL_PUB CLL_PUB MZL_PUB LPLWM_PUB NFL_FINNGEN NFL_UKB CLL_MVP_check | xargs -P 4 -I{} bash -c 'one {}'
echo QC finished; date
