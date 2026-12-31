# run coloc for every dataset whose regions are complete. usage: 47_all.sh SET JOBS QTD...   (SET = loci | twas)
R=Rscript; export S=$1; J=$2; shift 2
for q in "$@"; do [ -f ../interim/twas/coloc_${S}_$q.tsv ] || echo $q; done | xargs -P $J -I{} sh -c "$R 47_coloc.R ../interim/twas/regions_$S.tsv ../interim/twas/gwas_$S.tsv.gz ../interim/twas/coloc_${S}_{}.tsv {} > ../logs/47_${S}_{}.log 2>&1"
