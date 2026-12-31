# MR-PRESSO for every pair, 6 at a time (rule 127); finished pairs are skipped
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
tail -n +2 ../autoimmune_mr/mr_main.tsv | awk -F'\t' '$5>=4{print $5,$1,$2,$3}' | tr -d '"\r' | sort -k1,1nr | while read n a b c; do [ -s ../autoimmune_mr/presso/${a}_${b}_${c}.tsv ] || echo "$a $b $c"; done | xargs -L1 -P6 Rscript 193_aimr_presso.R > ../interim/aimr/presso.log 2>&1
