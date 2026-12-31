"""Follow-up of Bonferroni-significant non-MHC pairs: permutation, leave-one-cohort-out, joint/conditional (FUSION.post_process.R, unmodified). Positions in the LD reference copy are GRCh38, because post_process compares them with the GRCh38 gene positions."""
import pandas as pd, numpy as np, os, subprocess, shutil, duckdb
from concurrent.futures import ThreadPoolExecutor
from config import *
I = f'{RES}/interim/twas'; F = f'{I}/follow'; os.makedirs(f'{F}/ld38', exist_ok=True); SWD = '/path/to/software'; TN = {'LCL': 'Cells_EBV-transformed_lymphocytes', 'Spleen': 'Spleen', 'Whole blood': 'Whole_Blood', 'Ileum': 'Small_Intestine_Terminal_Ileum'}
x = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False); s = x[(x.bonf == True) & ~x.MHC].copy(); print(s.groupby('tissue').size().to_dict())
os.environ['R_LIBS_USER'] = '/path/to/R/library'
def R(script, args, out):
    if os.path.exists(out): return
    z = subprocess.run(['Rscript', f'{SWD}/fusion_twas/{script}'] + args, cwd=f'{SWD}/fusion_twas', capture_output=True, text=True, stdin=subprocess.DEVNULL); open(out + '.log', 'w').write(z.stdout + z.stderr)
J = []
for (t, c), g in s.groupby(['tissue', 'CHR']):
    P = pd.read_csv(f'{SWD}/fusion_weights/GTExv8.EUR.{TN[t]}.pos', sep='\t'); P = P[P.ID.isin(g.ID)]
    for k, q in enumerate(np.array_split(P, max(1, int(np.ceil(len(P) / 2))))):
        f = f'{F}/{TN[t]}.{c}.{k}.pos'; q.to_csv(f, sep='\t', index=False)
        b = lambda ss, n: ['--sumstats', f'{I}/{ss}.sumstats', '--weights', f, '--weights_dir', f'{SWD}/fusion_weights/', '--ref_ld_chr', f'{SWD}/LDREF/1000G.EUR.', '--chr', str(int(c)), '--GWASN', str(n)]
        o = f'{F}/perm.{TN[t]}.{c}.{k}.dat'; J.append(('FUSION.assoc_test.R', b('NHL_EUR', 58509) + ['--perm', '100000', '--perm_minp', '0.05', '--out', o], o))
        for w, n in (('MVP_EUR', 35180), ('UKB_EUR', 49490), ('FINNGEN_EUR', 36682), ('MGI_EUR', 54175)): o = f'{F}/LOO_{w}.{TN[t]}.{c}.{k}.dat'; J.append(('FUSION.assoc_test.R', b(f'EURLOO_NHL_{w}', n) + ['--out', o], o))
pr = s[s.tissue != 'Ileum']; g38 = duckdb.connect().execute(f"select * from '{I}/gwas_ldref.parquet' limit 1").df(); print(g38.to_string())
M = duckdb.connect().execute(f"select rsid, pos from '{RES}/ref/ref1kg.parquet' where rsid is not null").df().drop_duplicates('rsid').set_index('rsid').pos
for c in sorted(pr.CHR.unique()):
    p = f'{F}/ld38/1000G.EUR.{c}'
    if not os.path.exists(p + '.bim'):
        for e in ('bed', 'fam'): shutil.copyfile(f'{SW}/LDREF/1000G.EUR.{c}.{e}', f'{p}.{e}')
        b = pd.read_csv(f'{SW}/LDREF/1000G.EUR.{c}.bim', sep='\t', header=None); n = b[1].map(M); print('chr', c, 'no GRCh38 position', n.isna().sum(), 'of', len(b)); b[3] = n.fillna(0).astype(int); b.to_csv(p + '.bim', sep='\t', header=False, index=False)
    q = pr[pr.CHR == c].copy(); q = q[[k for k in ['PANEL', 'FILE', 'ID', 'CHR', 'P0', 'P1', 'HSQ', 'BEST.GWAS.ID', 'BEST.GWAS.Z', 'MODEL', 'TWAS.Z', 'TWAS.P']]]; f = f'{F}/pp.{c}.input'; q.to_csv(f, sep='\t', index=False)
    J.append(('FUSION.post_process.R', ['--input', f, '--sumstats', f'{I}/NHL_EUR.sumstats', '--ref_ld_chr', f'{F}/ld38/1000G.EUR.', '--chr', str(c), '--out', f'{F}/pp.{c}', '--locus_win', '500000', '--report', '--verbose', '2'], f'{F}/pp.{c}.report'))
print(len(J)); J.sort(key=lambda j: 'post' not in j[0])
with ThreadPoolExecutor(4) as e: list(e.map(lambda j: R(*j), J))
print('done')
