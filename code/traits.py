"""Public GWAS of auxiliary traits and autoimmune diseases: path, column map, build, cases, controls (or N). Core autoimmune regions and NHL cohort sizes used with them."""
from config import ROOT
# auxiliary traits
G = '/path/to/public_gwas/'; X = "try_cast({} as double)"
def ai(k): return f"try_cast(regexp_extract(additional_info,'{k}=([^;]+)',1) as double)"
HT = dict(chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', af='effect_allele_frequency', b='beta', s='standard_error', p='p_value', info='NULL')
BB = dict(HT, s=ai('REGENIE_SE'), info=ai('INFO'))
AUX_TRAITS = { # path, columns, build, cases, controls (or N), type, set
 'LYM': (ROOT+'/multi-trait/Lymphocyte count/GCST90002316_buildGRCh37.tsv.gz', HT, 37, 524923, None),
 'TL': (ROOT+'/multi-trait/Telomere length/GCST90165257_buildGRCh38.tsv.gz', dict(BB, b='odds_ratio'), 38, 418401, None),   # model ADD-WGR-LR: 'odds_ratio' column holds beta
 'CHIP': (ROOT+'/multi-trait/CHIP/GCST90165261_buildGRCh38.tsv.gz', dict(BB, b=ai('REGENIE_BETA')), 38, 20606, 342869),
 'RA': (ROOT+'/multi-trait/RA/GCST90132223_buildGRCh37.tsv.gz', dict(HT, af='NULL'), 37, 22350, 74823),
 'SLE': (G+'SLE/GWAS/bentham_2015_26502338_sle_efo0002690_1_gwas.sumstats.tsv.gz', dict(chr='chrom', pos='pos', ea='effect_allele', oa='other_allele', af='NULL', b='beta', s='se', p='p', info='NULL'), 37, 5201, 9066),
 'HT': (G+"Hashimoto's thyroiditis/GCST90627771.tsv", HT, None, 12023, 1331755),
 'SJ_UKB': (G+"Sjögren's syndrome/EUR/UKB/GCST90837193.tsv.gz", HT, None, 1229, 399982),
 'SJ_MVP': (G+"Sjögren's syndrome/EUR/MVP/GCST90478853.tsv.gz", dict(HT, b='ln(try_cast(odds_ratio as double))', s='(ln(try_cast(ci_upper as double))-ln(try_cast(ci_lower as double)))/3.919928', info='try_cast(r2 as double)'), None, 1080, 448272)}
def aux_neff(n): a, b = AUX_TRAITS[n][3:]; return a if b is None else 4 / (1/a + 1/b)
# autoimmune diseases
HT = dict(chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', af='effect_allele_frequency', b='beta', s='standard_error', p='p_value')
VCF = dict(chr='CHROM', pos='POS', ea='ALT', oa='REF', af='NULL', b="split_part(S,':',1)", s="split_part(S,':',2)", p="10**(-try_cast(split_part(S,':',3) as double))")
AI_TRAITS = { # path, columns, build, cases, controls
 'MS': (G+'Multiple sclerosis/GWAS/ieu-b-18.vcf.gz', VCF, 37, 14802, 26703),
 'JIA': (G+'JIA/GCST90010715_buildGRCh37.tsv', dict(chr='chromosome', pos='position', ea='alleleB', oa='alleleA', af='NULL', b='frequentist_add_beta_1', s='frequentist_add_se_1', p='p_value'), 37, 3305, 9196),
 'SSc': (G+'Systemic sclerosis/Lopez-Isac_prePMID_META_GWAS_SSc.meta.txt', dict(chr='CHR', pos='BP', ea='A1', oa="'?'", af='NULL', b='ln(try_cast("OR" as double))', s='NULL', p='P', n='N'), 37, 9095, 17584),
 'PBC': (G+'Primary biliary cholangitis/GCST90061440_buildGRCh37.tsv', dict(HT, af='NULL'), 37, 8021, 16489),
 'PSC': (G+'Primary sclerosing cholangitis/ipscsg2016.result.combined.full.with_header.txt', dict(chr='"#chr"', pos='pos', ea='allele_1', oa='allele_0', af='freq_1', b='ln(try_cast("or" as double))', s='se', p='p', info='mmm_var_info_nonmissing'), 37, 2871, 12019),
 'VIT': (G+'Vitiligo/EUR/GWAS/GWAS123chr*.gz', dict(chr='CHR', pos='BP', ea='A1', oa='A2', af='MAF', b='ln(try_cast(ORX as double))', s='NULL', p='P'), 37, 2853, 37405),
 'PSO': (G+'Psoriasis/EUR/GWAS/GCST90472771.tsv.gz', dict(HT, af='NULL', n='cum_eff_sample_size'), 37, 36466, 458078),
 # T1D: the frequency column refers to the other allele (r with 1000G = -0.998; PTPN22 and SH2B3 effect directions are right), so 1 - freq is used
 'T1D': (G+'Type 1 diabetes/EUR/GWAS/GCST90824163.tsv.gz', dict(HT, af='(1-try_cast(effect_allele_frequency as double)) ** 1', n='n'), 38, 20355, 797363),
 'GRAVES': (G+'Graves/summary_stats_finngen_R13_E4_GRAVES_STRICT.gz', dict(chr='"#chrom"', pos='pos', ea='alt', oa='ref', af='af_alt', b='beta', s='sebeta', p='pval'), 38, 4247, 495939),
 'HASH': (G+"Hashimoto's thyroiditis/ebi-a-GCST90018855.vcf.gz", dict(VCF, af="split_part(S,':',4)"), 37, 15654, 379986),
 'HYPO': (G+'Hypothyroidism/GCST90627769.tsv', dict(HT, n='n'), None, 206532, 1507357),
 'MG': (G+'Myasthenia gravis/GCST90432156.tsv', dict(HT, b='ln(try_cast(odds_ratio as double))'), None, 5708, 432028)}
# regions removed in sensitivity analyses (name, chromosome, start and end in Mb, GRCh38)
CORE = [('PTPN22',1,112.8,114.9),('TNFAIP3',6,137.0,138.9),('SH2B3/ATXN2',12,110.4,112.6),('16p11.2',16,28.0,31.4)]
MORE = [('TNFRSF14/MMEL1',1,2.0,3.2),('STAT4',2,190.5,191.7),('CTLA4/CD28',2,203.2,204.4),('BACH2',6,89.4,90.8),('IRF5/TNPO3',7,128.4,129.5),('IL2RA',10,5.5,6.6),('CLEC16A',16,10.4,11.8),('TYK2',19,9.8,10.9),('CD40',20,45.6,46.7)]
MVP, UKB, FIN, MGI = (5910, 443358), (2267, 414840), (5538, 372159), (1108, 48894)
ne = lambda a, b: 4 / (1/a + 1/b)
