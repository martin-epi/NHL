"""MAGMA gene and gene-set tests; TWAS (FUSION) input, collection and follow-up, overall and by subtype.

usage: python 06_gene_tests_twas.py STEP [arguments]
STEP: magma, magma_sets, twas_input, twas_collect, twas_followup, subtype_twas
The comment above each step gives its input, output and arguments."""
import sys, os, glob, shutil, subprocess
import duckdb, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import false_discovery_control as bh, norm
from config import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('magma', 'magma_sets', 'twas_input', 'twas_collect', 'twas_followup', 'subtype_twas'): sys.exit(__doc__)

# ---------- magma ----------
# MAGMA v1.10 SNP-wise mean gene test on NHL_EUR (EUR 1000G LD, GRCh37 rsID; gene window 35 kb up / 10 kb down). N = 4*cases*controls/(cases+controls) ~ 4*cases per SNP.
if STEP == 'magma':
    M = f'{RES}/interim/magma'; O = f'{RES}/geneprio'; os.makedirs(M, exist_ok=True); os.makedirs(O, exist_ok=True)
    X = SW + '/magma/magma.exe'; con = duckdb.connect(); con.execute("set threads=6; set memory_limit='6GB'; set enable_progress_bar=false")
    con.execute(f"""copy (select rsid SNP, greatest(power(10,-nlp_NHL_EUR),1e-300) P, (4*ncase_NHL_EUR)::INT N from '{RES}/meta/NHL_ALL_wide.parquet'
 where isfinite(beta_NHL_EUR) and rsid like 'rs%' and rsid not like '%;%' qualify count(*) over (partition by rsid)=1) to '{M}/p.txt' (format csv, delimiter '\t', header)""")
    r = subprocess.run([X, '--annotate', 'window=35,10', '--snp-loc', f'{SW}/1kg.v3/EUR.bim', '--gene-loc', f'{SW}/magma_ref/NCBI37.3.gene.loc', '--out', f'{M}/ann'], capture_output=True, text=True); print(r.stdout[-300:])
    def go(c): return subprocess.run([X, '--bfile', f'{SW}/1kg.v3/EUR', '--pval', f'{M}/p.txt', 'ncol=N', '--gene-annot', f'{M}/ann.genes.annot', '--batch', str(c), 'chr', '--out', f'{M}/g'], capture_output=True, text=True).returncode
    with ThreadPoolExecutor(4) as e: print(list(e.map(go, range(1, 23))))
    g = pd.concat(pd.read_csv(f'{M}/g.batch{c}_chr.genes.out.txt', sep=r'\s+') for c in range(1, 23))
    n = pd.read_csv(f'{SW}/magma_ref/NCBI37.3.gene.loc', sep='\t', header=None, usecols=[0, 5], names=list('abcdef')).set_axis(['GENE', 'SYMBOL'], axis=1); g = g.merge(n, on='GENE', how='left').sort_values('P')
    g['P_bonf'] = (g.P * len(g)).clip(upper=1); g['MHC'] = (g.CHR == 6) & (g.STOP > 25e6) & (g.START < 34e6); g.to_csv(f'{O}/magma_NHL_EUR_genes.tsv', sep='\t', index=False)
    s = g[(g.P_bonf < .05)]; print(len(g), len(s), 'non-MHC', (~s.MHC).sum()); print(s[~s.MHC][['SYMBOL', 'CHR', 'START', 'NSNPS', 'P']].to_string())

# ---------- magma_sets ----------
# MAGMA competitive gene-set test on step-5 NHL_EUR gene results without MHC genes (rule 44). MSigDB file.
if STEP == 'magma_sets':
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

# ---------- twas_input ----------
# FUSION sumstats (SNP A1 A2 Z N): NHL_EUR, its 4 leave-one-cohort-out metas and 5 subtypes; restricted to LDREF rsIDs, biallelic SNVs, MAF>0.01. Effect allele A1=b.
if STEP == 'twas_input':
    O = f'{RES}/interim/twas'; os.makedirs(O, exist_ok=True); con = duckdb.connect(); con.execute('set threads=6'); con.execute('set enable_progress_bar=false')
    L = pd.concat([pd.read_csv(f, sep=r'\s+', header=None, names=['c19', 'SNP', 'cm', 'p19', 'L1', 'L2']) for f in glob.glob(f'{SW}/LDREF/1000G.EUR.*.bim')]); print('LDREF', len(L), L.SNP.duplicated().sum())
    J = ['NHL_EUR'] + ['EURLOO_' + s for s in META['NHL_EUR']]; W = f'{RES}/meta/NHL_ALL_wide.parquet'
    d = con.execute(f"select w.rsid SNP,chr,pos,b A1,a A2,af_NHL_EUR af," + ','.join(f'beta_{j}/se_{j} z_{j}' for j in J) + f",ncase_NHL_EUR nca,beta_NHL_EUR beta,se_NHL_EUR se,nlp_NHL_EUR nlp from '{W}' w semi join L on w.rsid=L.SNP where isfinite(beta_NHL_EUR) and length(a)=1 and length(b)=1 and af_NHL_EUR>0.01 and af_NHL_EUR<0.99 and iref=''").df()
    print('meta rows', len(d), 'dup rsid', d.SNP.duplicated(keep=False).sum()); d = d.drop_duplicates('SNP', keep=False)
    neff = lambda l: sum(4 / (1 / F[f][3] + 1 / F[f][4]) for f in l); N = {'NHL_EUR': neff(META['NHL_EUR'])} | {'EURLOO_' + s: neff([x for x in META['NHL_EUR'] if x != s]) for s in META['NHL_EUR']}; print({k: round(v) for k, v in N.items()})
    m = d.merge(L, on='SNP'); comp = dict(zip('ACGT', 'TGCA')); ok = [({a, b} == {x, y}) or ({comp[a], comp[b]} == {x, y}) for a, b, x, y in zip(m.A1, m.A2, m.L1, m.L2)]; print('allele mismatch with LDREF', len(m) - sum(ok), 'chr mismatch', (m.chr != m.c19).sum(), 'LDREF covered', len(m) / len(L))
    for j in J: x = d[np.isfinite(d['z_' + j].astype(float))]; x = x.assign(Z=x['z_' + j], N=round(N[j])); x[['SNP', 'A1', 'A2', 'Z', 'N']].to_csv(f'{O}/{j}.sumstats', sep='\t', index=False, float_format='%.6g'); print(j, len(x))
    d.to_parquet(f'{O}/gwas_ldref.parquet')
    for t, f in (('FL', 'FL_META'), ('DLBCL', 'DLBCL_PUB'), ('CLL', 'CLL_META'), ('MZL', 'MZL_PUB'), ('LPLWM', 'LPLWM_PUB')):
        x = con.execute(f"select rsid SNP,b A1,a A2,beta_{t}/se_{t} Z from '{RES}/interim/subtypes_wide.parquet' w semi join L on w.rsid=L.SNP where isfinite(beta_{t}) and length(a)=1 and length(b)=1 and least(af,1-af)>0.01").df().drop_duplicates('SNP', keep=False); x['N'] = round(NEFF_SUB.get(f) or neff([f])); x.to_csv(f'{O}/{t}.sumstats', sep='\t', index=False, float_format='%.6g'); print(t, len(x), x.N.iloc[0], 'lambda', round(np.median(x.Z**2) / .4549, 3))

# ---------- twas_collect, subtype_twas ----------
# FUSION output reader
if STEP in ('twas_collect', 'subtype_twas'):
    PT = ['Cells_EBV-transformed_lymphocytes', 'Spleen', 'Whole_Blood']; LAB = dict(zip(PT + ['Small_Intestine_Terminal_Ileum'], ['LCL', 'Spleen', 'Whole blood', 'Ileum'])); I = f'{RES}/interim/twas'
    def load(d, ts):
        o = []
        for t in ts:
            f = [x for c in range(1, 23) for x in (f'{I}/{d}/{t}.{c}.dat', f'{I}/{d}/{t}.{c}.dat.MHC') if os.path.exists(x)]; x = pd.concat([pd.read_csv(q, sep=r'\t', engine='python', skipinitialspace=True, na_values=['NA', ' NA']) for q in f]); x.columns = x.columns.str.strip()
            for c in x.select_dtypes('object'): x[c] = x[c].astype(str).str.strip().replace({'nan': np.nan, '': np.nan, 'NA': np.nan})
            n = sum(1 for _ in open(f'{SW}/fusion_weights/GTExv8.EUR.{t}.pos')) - 1; x['tissue'] = LAB[t]; x['n_pos'] = n; o.append(x)
        x = pd.concat(o, ignore_index=True); x = x[x.ID.notna()]; 
        for c in ('TWAS.Z', 'TWAS.P', 'CHR', 'P0', 'P1'): x[c] = pd.to_numeric(x[c])
        x.loc[x.MODEL.isna(), ['TWAS.Z', 'TWAS.P']] = np.nan; x['TWAS.P'] = 2 * norm.sf(x['TWAS.Z'].abs()); x['MHC'] = (x.CHR == 6) & (x.P1 >= 25e6) & (x.P0 <= 34e6); return x
    def sym():
        s = {}
        for f in glob.glob(f'{RES}/ref/ens2sym.tsv'): s = dict(pd.read_csv(f, sep='\t').values)
        return s

# ---------- twas_collect ----------
# Collect FUSION output, add gene symbols, Bonferroni (3 primary tissues pooled), BH, MHC flag, new/known status. usage: 06_gene_tests_twas.py twas_collect
if STEP == 'twas_collect':
    x = load('NHL_EUR', LAB); m = sym(); x['gene'] = x.ID.str.split('.').str[0].map(m).fillna(x.ID); p = x[x.tissue != 'Ileum'].copy(); ok = p['TWAS.P'].notna(); n = int(ok.sum()); thr = .05 / n
    p['FDR'] = np.nan; p.loc[ok, 'FDR'] = bh(p.loc[ok, 'TWAS.P']); p['bonf'] = p['TWAS.P'] < thr; e = x[x.tissue == 'Ileum'].copy(); k = e['TWAS.P'].notna(); e['FDR'] = np.nan; e.loc[k, 'FDR'] = bh(e.loc[k, 'TWAS.P']); e['bonf'] = e['TWAS.P'] < .05 / k.sum()
    print('tested pairs', n, 'threshold', thr, 'ileum', k.sum()); print(x.groupby('tissue').agg(models=('n_pos', 'first'), rows=('ID', 'size'), tested=('TWAS.P', 'count'))); print('lambda', {t: round(np.nanmedian(g['TWAS.Z']**2) / .4549, 3) for t, g in x.groupby('tissue')})
    con = duckdb.connect(); G = con.execute(f"select rsid,chr,pos,nlp_NHL_EUR,nlp_NHL_ALL from '{RES}/meta/NHL_ALL_wide.parquet' where nlp_NHL_EUR>7.30103 or nlp_NHL_ALL>7.30103").df(); G = G[(G.nlp_NHL_EUR > 7.30103) | (G.nlp_NHL_ALL > 7.30103)]
    x = pd.concat([p, e]); x['gws_within_500kb'] = [((G.chr == r.CHR) & G.pos.between(r.P0 - 5e5, r.P1 + 5e5)).any() if r.bonf or r.FDR < .05 else np.nan for r in x.itertuples()]; x.to_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', index=False)
    s = x[x.bonf & ~x.MHC]; print('Bonferroni', x[x.bonf].groupby(['tissue', 'MHC']).size().to_dict(), 'FDR', x[(x.FDR < .05)].groupby(['tissue', 'MHC']).size().to_dict()); print(s.sort_values(['CHR', 'P0'])[['tissue', 'gene', 'CHR', 'P0', 'HSQ', 'MODEL', 'MODELCV.R2', 'NWGT', 'BEST.GWAS.ID', 'BEST.GWAS.Z', 'EQTL.ID', 'TWAS.Z', 'TWAS.P', 'COLOC.PP3', 'COLOC.PP4', 'gws_within_500kb']].to_string()); print(x[x.gene.isin(['LTBR', 'NRROS', 'CCND3'])][['tissue', 'gene', 'TWAS.Z', 'TWAS.P', 'FDR', 'MODEL', 'MODELCV.PV', 'COLOC.PP3', 'COLOC.PP4']].to_string())

# ---------- twas_followup ----------
# Follow-up of Bonferroni-significant non-MHC pairs: permutation, leave-one-cohort-out, joint/conditional (FUSION.post_process.R, unmodified). Positions in the LD reference copy are GRCh38, because post_process compares them with the GRCh38 gene positions.
if STEP == 'twas_followup':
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

# ---------- subtype_twas ----------
# Subtype TWAS (exploratory): Bonferroni within subtype over 3 tissues; MHC flagged; overlap with NHL Bonferroni pairs.
if STEP == 'subtype_twas':
    m = sym()
    S = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_significant.tsv', sep='\t'); nh = set(zip(S.ID, S.tissue)); N = pd.read_csv(f'{RES}/twas/twas_NHL_EUR_all.tsv.gz', sep='\t', low_memory=False).set_index(['ID', 'tissue'])[['TWAS.Z', 'TWAS.P']]; N = N[~N.index.duplicated()]; o, H = [], []
    for d in ('FL', 'DLBCL', 'CLL', 'MZL', 'LPLWM'):
        n = sum(os.path.exists(f'{I}/{d}/{t}.{c}.dat') for t in PT for c in range(1, 23)); 
        if n < 66: print(d, 'incomplete', n); continue
        x = load(d, PT); x['gene'] = x.ID.str.split('.').str[0].map(m).fillna(x.ID); k = x['TWAS.P'].notna(); thr = .05 / k.sum(); x['bonf'] = x['TWAS.P'] < thr; x['FDR'] = np.nan; x.loc[k, 'FDR'] = bh(x.loc[k, 'TWAS.P']); x['subtype'] = d
        b = x[x.bonf]; o.append(dict(subtype=d, tested=int(k.sum()), threshold=thr, lambda_gc=round(np.nanmedian(x['TWAS.Z']**2) / .4549, 3), bonf_nonMHC=int((~b.MHC).sum()), bonf_MHC=int(b.MHC.sum()), fdr_nonMHC=int(((x.FDR < .05) & ~x.MHC).sum()))); H.append(b[~b.MHC]); x.to_csv(f'{RES}/twas/twas_{d}_all.tsv.gz', sep='\t', index=False)
    O = pd.DataFrame(o); O.to_csv(f'{RES}/twas/subtype_summary.tsv', sep='\t', index=False); print(O.to_string()); H = pd.concat(H); H = H.join(N.rename(columns={'TWAS.Z': 'NHL_Z', 'TWAS.P': 'NHL_P'}), on=['ID', 'tissue']); H['NHL_bonf'] = [z in nh for z in zip(H.ID, H.tissue)]
    con = duckdb.connect(); L = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); H['NHL_locus'] = [next((q.region.split('_')[0] for q in L.itertuples() if q.chr == r.CHR and q.start - 5e5 <= r.P0 <= q.end + 5e5), None) for r in H.itertuples()]
    H.to_csv(f'{RES}/twas/subtype_significant.tsv', sep='\t', index=False); print(H.sort_values(['subtype', 'CHR', 'P0'])[['subtype', 'tissue', 'gene', 'CHR', 'P0', 'TWAS.Z', 'TWAS.P', 'MODELCV.R2', 'COLOC.PP3', 'COLOC.PP4', 'NHL_Z', 'NHL_P', 'NHL_bonf', 'NHL_locus']].to_string())
