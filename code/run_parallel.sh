#!/bin/bash
# Parallel jobs. usage: bash run_parallel.sh JOB [arguments]
# JOB: qc, post_meta, twas, coloc, ai_ldsc, mr_presso, tenk10k_download. Run from the folder that holds the scripts.

# After steps extract (all keys) and reference of 01_qc_harmonise.py: harmonise -> LDSC per file. Parallelism kept at 4.
one() { python 01_qc_harmonise.py harmonise $1 > ../logs/harmonise_$1.log 2>&1 || { echo "FAIL $1"; return; }
  [ -f ../qc/ldsc_$1.json ] || python ldsc_lib.py $1 > ../logs/ldsc_$1.log 2>&1; }
job_qc() {
  export -f one
  printf '%s\n' NHL_MGI_EUR NHL_MVP_AFR NHL_FINNGEN_EUR NHL_UKB_EUR NHL_MVP_EUR NHL_TPMI_EAS NHL_BBJ_EAS TNK_FINNGEN TNK_UKB MCL_FINNGEN FL_FINNGEN_R12 FL_PANUKB DLBCL_PUB CLL_PUB MZL_PUB LPLWM_PUB NFL_FINNGEN NFL_UKB CLL_MVP_check | xargs -P 4 -I{} bash -c 'one {}'
  echo QC finished; date
}

# After step meta (NHL_ALL, NFL, TNK) of 02_meta_loci.py, step mrmega of 04_validation_heterogeneity.py and the subtype metas of 05_subtypes.py
job_post_meta() {
  L=../logs
  python 02_meta_loci.py loci NHL_ALL NHL_EUR NHL_EAS TNK > $L/loci.log 2>&1 &
  python 04_validation_heterogeneity.py internal_replication > $L/internal_replication.log 2>&1 &
  python 02_meta_loci.py loci MRMEGA > $L/loci_mrmega.log 2>&1 &
  python 02_meta_loci.py meta NHL_ALL --summary > $L/meta_NHL_ALL_summary.log 2>&1 &
  wait
  python ldsc_lib.py NHL_EUR NHL_EAS SPLIT_US SPLIT_FIUK NHL_EUR_noUKB FL_META CLL_META > $L/ldsc_metas.log 2>&1 &
  python 05_subtypes.py asset_input sumstats > $L/asset_sumstats.log 2>&1 &
  wait
  python 02_meta_loci.py export > $L/export.log 2>&1
}

# FUSION.assoc_test.R (unmodified). arguments: SUMSTATS N OUTDIR JOBS TISSUE...   one process per tissue x chromosome
job_twas() {
  RS=Rscript; export R_LIBS_USER="/path/to/R/library"; S=$1; N=$2; O=$3; J=$4; shift 4; mkdir -p ../interim/twas/$O
  R="/path/to/project/results/interim/twas"; D=/path/to/software
  for t in "$@"; do for c in $(seq 1 22); do [ -f ../interim/twas/$O/$t.$c.dat ] || echo "$t $c"; done; done | xargs -P $J -L 1 sh -c 'cd /path/to/software/fusion_twas; "'$RS'" '$D'/fusion_twas/FUSION.assoc_test.R --sumstats "'"$R"'/'$S'.sumstats" --weights '$D'/fusion_weights/GTExv8.EUR.$0.pos --weights_dir '$D'/fusion_weights/ --ref_ld_chr '$D'/LDREF/1000G.EUR. --chr $1 --coloc_P 0.05 --GWASN '$N' --out "'"$R"'/'$O'/$0.$1.dat" > "'"$R"'/'$O'/$0.$1.log" 2>&1'
}

# run coloc for every dataset whose regions are complete. arguments: SET JOBS QTD...   (SET = loci | twas)
job_coloc() {
  R=Rscript; export S=$1; J=$2; shift 2
  for q in "$@"; do [ -f ../interim/twas/coloc_${S}_$q.tsv ] || echo $q; done | xargs -P $J -I{} sh -c "$R 08_colocalisation.R eqtl ../interim/twas/regions_$S.tsv ../interim/twas/gwas_$S.tsv.gz ../interim/twas/coloc_${S}_{}.tsv {} > ../logs/47_${S}_{}.log 2>&1"
}

# ldsc.py (Python 3 port) --rg, first trait against the rest. arguments: SUFFIX OUT T1 T2...
job_ai_ldsc() {
  cd "/path/to/project/results/interim/ai"; mkdir -p ldsc; L="/path/to/software/1000G_ldscore/eur_w_ld_chr/"; x=$1; o=$2; shift 2
  f=$(for t in "$@"; do printf "%s%s.sumstats.gz," $t "$x"; done); OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -W ignore ../../tools/ldsc_py3/ldsc.py --rg ${f%,} --ref-ld-chr $L --w-ld-chr $L --out ldsc/$o$x > /dev/null 2>&1; sed -n '/Summary of Genetic/,/^$/p' ldsc/$o$x.log
}

# MR-PRESSO for every pair, 6 at a time (rule 127); finished pairs are skipped
job_mr_presso() {
  cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  tail -n +2 ../autoimmune_mr/mr_main.tsv | awk -F'\t' '$5>=4{print $5,$1,$2,$3}' | tr -d '"\r' | sort -k1,1nr | while read n a b c; do [ -s ../autoimmune_mr/presso/${a}_${b}_${c}.tsv ] || echo "$a $b $c"; done | xargs -L1 -P6 Rscript 10_autoimmune_mr.R mr_presso > ../interim/aimr/presso.log 2>&1
}

# common_all_cis_pvalues_100kb.zip from Zenodo 18221260, 48 resumable byte ranges, 6 at a time; joined and checked against the Zenodo MD5
job_tenk10k_download() {
  D="/path/to/project/results/external/tenk10k_v2"; cd "$D" && mkdir -p parts; F=common_all_cis_pvalues_100kb.zip; SZ=16559137990; N=48; S=$(( (SZ + N - 1) / N ))
  export U=https://zenodo.org/api/records/18221260/files/$F/content SZ S
  get() { a=$(( $1 * S )); e=$(( a + S - 1 )); [ $e -ge $SZ ] && e=$(( SZ - 1 )); w=$(( e - a + 1 )); p=$(printf parts/%02d $1)
    for t in $(seq 1 60); do h=$(stat -c %s $p 2>/dev/null || echo 0); [ $h -eq $w ] && return 0; [ $h -gt $w ] && rm $p && h=0
      c=$(curl -sL --speed-limit 20000 --speed-time 60 -r $((a+h))-$e -w "%{http_code}" -o $p.new $U); [ "$c" = 206 ] && cat $p.new >> $p; rm -f $p.new; [ "$c" = 429 ] && sleep 60; sleep 2; done; echo "part $1 failed"; return 1; }
  export -f get; seq 0 $((N-1)) | xargs -P 6 -I{} bash -c 'get {}' || exit 1
  cat parts/?? > $F && md5sum $F && [ "$(md5sum < $F | cut -c1-32)" = dd54714b2effb91160ac171ccb941534 ] && rm -r parts && echo MD5_OK
}

j=$1; shift
case "$j" in qc|post_meta|twas|coloc|ai_ldsc|mr_presso|tenk10k_download) job_$j "$@";; *) sed -n 2,3p "$0"; exit 1;; esac
