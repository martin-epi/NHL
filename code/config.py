"""Shared configuration: one entry per input file. Raw data are only ever opened for reading."""
ROOT = '/path/to/project'
RES = ROOT + '/results'
SW = '/path/to/software'
CHAIN = SW + '/liftover/hg19ToHg38.over.chain.gz'
PLINK = SW + '/plink_win64_20230116/plink.exe'
MAF_MIN, INFO_MIN, MAC_CASE_MIN = 0.01, 0.6, 20

FG = dict(delim='\t', chr='"#chrom"', pos='pos', ea='alt', oa='ref', eaf='af_alt', beta='beta', se='sebeta', nlp='mlogp',
          afca='af_alt_cases', afco='af_alt_controls', info='NULL', fail='false', rsid='rsids', ntot='NULL')
UK = dict(delim='\t', chr='chr', pos='pos', ea='alt', oa='ref', eaf=None, beta='beta_EUR', se='se_EUR', nlp='neglog10_pval_EUR',
          afca='af_cases_EUR', afco='af_controls_EUR', info='NULL', fail="low_confidence_EUR='true'", rsid='NULL', ntot='NULL')
MV = dict(delim='\t', chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', eaf='effect_allele_frequency',
          beta='MVP', se='MVP', nlp='p:p_value', afca='case_af', afco='control_af', info='r2', fail='false', rsid='rsid', ntot='n')
GC = dict(delim='\t', chr='chromosome', pos='base_pair_location', ea='effect_allele', oa='other_allele', eaf='effect_allele_frequency',
          beta='beta', se='standard_error', nlp='p:p_value', afca='NULL', afco='NULL', info='NULL', fail='false', rsid='NULL', ntot='NULL')
SG = dict(chr='CHR', pos='POS', ea='Allele2', oa='Allele1', eaf='AF_Allele2', beta='BETA', se='SE', nlp='p:"p.value"', rsid='NULL')
TP = dict(SG, delim='\t', info='imputationInfo', fail="QC='FAIL'", afca='AF_case', afco='AF_ctrl', ntot='N_case::DOUBLE+N_ctrl::DOUBLE')
BB = dict(SG, delim='\t', info='Rsq', fail='false', afca='"AF.Cases"', afco='"AF.Controls"', ntot='N')
MG = dict(SG, delim='\t', info='imputationInfo', fail='false', afca='"AF.Cases"', afco='"AF.Controls"', ntot='N')

# Paths of the raw files, column maps and thresholds record the sources and settings of the harmonised input; the harmonisation code is not in this repository.
# key: path, column map, ancestry, cases, controls, expected build, role
F = {
 'NHL_MVP_EUR':   ('overall/EUR/MVP/GCST90477247.tsv.gz', MV, 'EUR', 5910, 443358, None, 'A'),
 'NHL_UKB_EUR':   ('overall/EUR/UKB/phecode-202.2-both_sexes.tsv.bgz', UK, 'EUR', 2267, 414840, 37, 'A'),
 'NHL_FINNGEN_EUR': ('overall/EUR/FinnGen/summary_stats_finngen_R13_C3_NONHODGKIN_WIDE.gz', FG, 'EUR', 5538, 372159, 38, 'A'),
 'NHL_MGI_EUR':   ('overall/EUR/MGI/X202.2.output.gz', MG, 'EUR', 1108, 48894, None, 'A'),
 'NHL_MVP_AFR':   ('overall/AFR/MVP/GCST90477246.tsv.gz', MV, 'AFR', 1038, 120379, None, 'A'),
 'NHL_TPMI_EAS':  ('overall/ASN/TPMI/202.2.saige.txt.gz', TP, 'EAS', 2566, 338011, None, 'A'),
 'NHL_BBJ_EAS':   ('overall/ASN/BBJ/hum0197.v16.NHL.BBJ.v1.txt.gz', BB, 'EAS', 736, 150462, 37, 'A'),
 'NFL_FINNGEN':   ('NFL/FinnGen/finngen_R12_CD2_NONFOLLICULAR_LYMPHOMA_EXALLC.gz', FG, 'EUR', 3500, 378749, 38, 'B'),
 'NFL_UKB':       ('NFL/Pan_UKB/icd10-C83-both_sexes.tsv.bgz', UK, 'EUR', 1092, 419439, 37, 'B'),
 'TNK_FINNGEN':   ('TNK/FinnGen/finngen_R12_CD2_TNK_LYMPHOMA_EXALLC.gz', FG, 'EUR', 440, 378749, 38, 'B'),
 'TNK_UKB':       ('TNK/FinnGen/Pan_UKB/icd10-C84-both_sexes.tsv.bgz', UK, 'EUR', 151, 420380, 37, 'B'),
 'DLBCL_PUB':     ('DLBCL/GCST90624739.tsv', GC, 'EUR', 2280, 656255, 37, 'C'),
 'CLL_PUB':       ('CLL/GCST90624738.tsv', GC, 'EUR', 4442, 1104335, 37, 'C'),
 'MZL_PUB':       ('MZL/GCST90624748.tsv', GC, 'EUR', 623, 656255, 37, 'C'),
 'LPLWM_PUB':     ('LPL_WM/GCST90624744.tsv', GC, 'EUR', 361, 656254, 37, 'C'),
 'MCL_FINNGEN':   ('MCL/finngen_R13_C3_MANTLE_CELL_LYMPHOMA_WIDE.gz', FG, 'EUR', 492, 372159, 38, 'C'),
 'CLL_MVP_check': ('CLL/MVP/GCST90475613.tsv.gz', MV, 'EUR', 2845, 448087, None, 'check'),
 'FL_FINNGEN_R12': ('results/external/finngen_R12_FL/finngen_R12_CD2_FOLLICULAR_LYMPHOMA_EXALLC.gz', FG, 'EUR', 1435, 378749, 38, 'fl'),
 'FL_PANUKB':     ('results/external/panukb_phecode_202.21/phecode-202.21-both_sexes.tsv.bgz', UK, 'EUR', 536, 414840, 37, 'fl'),
 # written by 04_subtypes.py (steps fl_meta and cll_meta) in the input format described in the README
 'FL_META':       ('results/interim/qc/FL_META.parquet', GC, 'EUR', 1971, 793589, 38, 'C'),
 'CLL_META':      ('results/interim/qc/CLL_META.parquet', GC, 'EUR', 4863, 1169477, 38, 'C'),
}
META = {
 'NHL_EUR': ['NHL_MVP_EUR', 'NHL_UKB_EUR', 'NHL_FINNGEN_EUR', 'NHL_MGI_EUR'],
 'NHL_EAS': ['NHL_TPMI_EAS', 'NHL_BBJ_EAS'],
 'NHL_ALL': ['NHL_MVP_EUR', 'NHL_UKB_EUR', 'NHL_FINNGEN_EUR', 'NHL_MGI_EUR', 'NHL_MVP_AFR', 'NHL_TPMI_EAS', 'NHL_BBJ_EAS'],
 'NFL': ['NFL_FINNGEN', 'NFL_UKB'],
 'TNK': ['TNK_FINNGEN', 'TNK_UKB'],
}
# effective N of the two subtype meta-analyses: sum over their cohorts
NEFF_SUB = {'FL_META': 7859.567826605925, 'CLL_META': 19370.004079527618}
