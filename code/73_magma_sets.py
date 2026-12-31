"""MAGMA competitive gene-set test on step-5 NHL_EUR gene results without MHC genes (rule 44). MSigDB file."""
import subprocess, shutil, os, pandas as pd, numpy as np
from config import *
M = f'{RES}/interim/magma'; I = '/path/to/msigdb_for_magma'; S = f'{RES}/interim/annot'
for f in ('msigdb_sets.txt', 'gene_sets_info.tsv'): shutil.copy(f'{I}/{f}', f'{S}/{f}')
head = None; out = []; nd = 0
for c in range(1, 23):
    for ln in open(f'{M}/g.batch{c}_chr.genes.raw'):
        if ln.startswith('#'):
            if c == 1: out.append(ln)
            continue
        out.append(ln)
open(f'{M}/NHL_EUR.genes.raw', 'w', newline='\n').writelines(out)
X = SW + '/magma/magma.exe'; g = pd.read_csv(f'{RES}/geneprio/magma_NHL_EUR_genes.tsv', sep='\t'); g[~g.MHC].GENE.to_csv(f'{S}/nonMHC.txt', index=False, header=False)
r = subprocess.run([X, '--gene-results', f'{M}/NHL_EUR.genes.raw', '--set-annot', f'{S}/msigdb_sets.txt', '--settings', f'gene-include={S}/nonMHC.txt', '--out', f'{S}/sets'], capture_output=True, text=True); print(r.stdout[-1800:], r.stderr[-300:])
