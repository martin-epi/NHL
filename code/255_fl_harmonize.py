"""run the unchanged 01_extract.py + 03_harmonize.py on the two FL files with all outputs redirected to fl_rebuilt/. usage: 255_fl_harmonize.py FL_FINNGEN_R12|FL_PANUKB"""
import sys, os, time
os.chdir('/path/to/project/results/code'); import config
config.F.update(FL_FINNGEN_R12=('results/external/finngen_R12_FL/finngen_R12_CD2_FOLLICULAR_LYMPHOMA_EXALLC.gz', config.FG, 'EUR', 1435, 378749, 38, 'fl'), FL_PANUKB=('results/external/panukb_phecode_202.21/phecode-202.21-both_sexes.tsv.bgz', config.UK, 'EUR', 536, 414840, 37, 'fl'))
N = '{RES}/fl_rebuilt'
for f in ('01_extract.py', '03_harmonize.py'):
    s = open(f, encoding='utf8').read().replace('{RES}/interim', N+'/interim').replace('{RES}/qc/', N+'/qc/').replace("memory_limit='3GB'; set threads=2", "memory_limit='5GB'; set threads=5"); t = time.time()
    if f.startswith('01'): assert "path.endswith('gz')" in s
    exec(compile(s, f, 'exec'), {'__name__': '__main__'}); print(f, round(time.time()-t), 's', flush=True)
