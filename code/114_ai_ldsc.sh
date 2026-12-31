#!/bin/bash
# ldsc.py (Python 3 port) --rg, first trait against the rest. usage: 114_ai_ldsc.sh SUFFIX OUT T1 T2...
cd "/path/to/project/results/interim/ai"; mkdir -p ldsc; L="/path/to/software/1000G_ldscore/eur_w_ld_chr/"; x=$1; o=$2; shift 2
f=$(for t in "$@"; do printf "%s%s.sumstats.gz," $t "$x"; done); OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -W ignore ../../tools/ldsc_py3/ldsc.py --rg ${f%,} --ref-ld-chr $L --w-ld-chr $L --out ldsc/$o$x > /dev/null 2>&1; sed -n '/Summary of Genetic/,/^$/p' ldsc/$o$x.log
