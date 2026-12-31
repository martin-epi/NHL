"""TWAS target enrichment restricted to the 3 primary tissues (rule 188). Runs the code of 244_v2b_enrichment.py with
only the tissue filter, the list of analyses and the output names replaced.
usage: 266_twas30_enrichment.py main3|all   (all = earlier tissue set, check only, written to interim)"""
import os, sys
mode = sys.argv[1]; here = os.path.dirname(os.path.abspath(__file__)); s = open(f'{here}/244_v2b_enrichment.py', encoding='utf8').read()
def sub(a, b):
    global s
    assert s.count(a) == 1, a; s = s.replace(a, b)
if mode == 'main3': sub("TW = TW[TW.MHC == False].copy()", "TW = TW[(TW.MHC == False) & TW.tissue.isin(['LCL', 'Spleen', 'Whole blood'])].copy()")
sub("[('TWAS', assign_locus(TWg)), ('MAGMA', assign_locus(MGg))]", "[('TWAS', assign_locus(TWg))]")
o = "{OUT}/%s_twas30" if mode == 'main3' else "{RES}/interim/twas30_check/%s_twas31"
os.makedirs(f'{here}/../interim/twas30_check', exist_ok=True)
sub("{OUT}/enrichment_v2b.tsv", o % 'enrichment_v2b' + '.tsv'); sub("{OUT}/enrichment_v2b_locus_permutation.tsv", o % 'enrichment_v2b_locus_permutation' + '.tsv'); sub("{OUT}/locus_permutation_draws.tsv.gz", o % 'locus_permutation_draws' + '.tsv.gz')
__file__ = f'{here}/244_v2b_enrichment.py'; exec(compile(s, '244_patched', 'exec'))
