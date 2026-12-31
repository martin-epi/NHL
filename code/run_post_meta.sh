#!/bin/bash
L=../logs
python 08_loci.py NHL_ALL NHL_EUR NHL_EAS TNK > $L/08_loci.log 2>&1 &
python 09_validation.py > $L/09_validation.log 2>&1 &
python 08_loci.py MRMEGA > $L/08_mrmega.log 2>&1 &
python 05_meta.py NHL_ALL --summary > $L/05_NHL_ALL_summary.log 2>&1 &
wait
python 04_ldsc.py NHL_EUR NHL_EAS SPLIT_US SPLIT_FIUK NHL_EUR_noUKB > $L/04_metas.log 2>&1 &
python 10a_asset_input.py sumstats > $L/10a_sumstats.log 2>&1 &
wait
python 05b_export.py > $L/05b.log 2>&1
