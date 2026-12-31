# FUSION.assoc_test.R (unmodified). usage: 42_twas_run.sh SUMSTATS N OUTDIR JOBS TISSUE...   one process per tissue x chromosome
RS=Rscript; export R_LIBS_USER="/path/to/R/library"; S=$1; N=$2; O=$3; J=$4; shift 4; mkdir -p ../interim/twas/$O
R="/path/to/project/results/update47/interim/twas"; D=/path/to/software
for t in "$@"; do for c in $(seq 1 22); do [ -f ../interim/twas/$O/$t.$c.dat ] || echo "$t $c"; done; done | xargs -P $J -L 1 sh -c 'cd /path/to/software/fusion_twas; "'$RS'" '$D'/fusion_twas/FUSION.assoc_test.R --sumstats "'"$R"'/'$S'.sumstats" --weights '$D'/fusion_weights/GTExv8.EUR.$0.pos --weights_dir '$D'/fusion_weights/ --ref_ld_chr '$D'/LDREF/1000G.EUR. --chr $1 --coloc_P 0.05 --GWASN '$N' --out "'"$R"'/'$O'/$0.$1.dat" > "'"$R"'/'$O'/$0.$1.log" 2>&1'
