"""r2 (1000G EUR) between the CD70 lead and the shared variants named by coloc -> interim/tenk10k/cd70_ld.tsv"""
import subprocess, pandas as pd
from config import *
o = f'{RES}/interim/tenk10k/cd70'; V = ['rs72994964', 'rs344583', 'rs2029745', 'rs344607']; open(o + '.snps', 'w').write('\n'.join(V))
subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', '19', '--extract', o + '.snps', '--r2', '--ld-window-kb', '2000', '--ld-window', '99999', '--ld-window-r2', '0', '--freq', '--memory', '2000', '--threads', '2', '--out', o], stdout=subprocess.DEVNULL)
print(pd.read_csv(o + '.ld', sep=r'\s+').to_string()); print(pd.read_csv(o + '.frq', sep=r'\s+').to_string())
pd.read_csv(o + '.ld', sep=r'\s+').to_csv(f'{RES}/interim/tenk10k/cd70_ld.tsv', sep='\t', index=False)
