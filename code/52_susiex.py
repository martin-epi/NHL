"""Cross-ancestry fine-mapping (SuSiEx static binary in WSL): NHL_EUR + NHL_EAS, primary loci with EAS lead (or r2>=0.8 proxy) P<0.05 and same direction. Compared with an EUR-only run on the same variants."""
import pandas as pd, numpy as np, os, subprocess, glob
from concurrent.futures import ThreadPoolExecutor
from config import *
O = f'{RES}/interim/finemap'; X = f'{O}/susiex'; os.makedirs(X, exist_ok=True); wp = lambda p: p; B = '/path/to/software/SuSiEx/bin_static/SuSiEx'; PL = '/path/to/software/plink_linux_x86_64_20230116/plink'
D = pd.read_parquet(f'{O}/stats.parquet'); L = pd.read_csv(f'{O}/loci.tsv', sep='\t'); V = pd.concat(pd.read_csv(f, sep='\t') for f in glob.glob(f'{O}/variants_*.tsv.gz')); M = pd.read_parquet(f'{O}/map.parquet')
for p in ('EUR', 'EAS'):      # panel positions are GRCh37 -> replaced by GRCh38 through rsID; SNP id = rsID
    b = pd.read_csv(f'{O}/v3_{p}.bim', sep='\t', header=None).merge(M[['rsid', 'pos']], left_on=1, right_on='rsid', how='left'); assert b.pos.notna().all(); b[3] = b.pos.astype(int); b[[0, 1, 2, 3, 4, 5]].to_csv(f'{X}/ref_{p}.bim', sep='\t', header=False, index=False)
    for e in ('bed', 'fam'):
        if not os.path.exists(f'{X}/ref_{p}.{e}'): open(f'{X}/ref_{p}.{e}', 'wb').write(open(f'{O}/v3_{p}.{e}', 'rb').read())
R = []; J = []
for r in L[L.set == 'primary'].itertuples():
    d = D[D.locus == r.locus].copy(); v = V[(V.locus == r.locus)][['pos', 'a', 'b', 'r2_lead', 'is_lead']]; d = d.merge(v, on=['pos', 'a', 'b'], how='left'); c = d[(d.r2_lead >= .8) | (d.is_lead == True)].sort_values('r2_lead', ascending=False); l = d[d.is_lead == True].iloc[0]
    c = c[np.isfinite(c.beta_NHL_EAS)]; o = dict(locus=r.locus, chr=r.chr, lead=r.rsid)
    if c.empty: R.append(o | dict(run=False, why='EAS 无 lead 或 r2>=0.8 代理的数据')); continue
    q = c.iloc[0]; pe = 10**-q.nlp_NHL_EAS; same = np.sign(q.beta_NHL_EAS) == np.sign(q.beta_NHL_EUR); o |= dict(tested_snp=q.rsid, beta_EUR=q.beta_NHL_EUR, beta_EAS=q.beta_NHL_EAS, P_EAS=pe, same_dir=bool(same)); ok = pe < .05 and same; R.append(o | dict(run=bool(ok), why='' if ok else 'EAS P>=0.05' if same else '方向不一致'))
    if ok: J.append((r, d))
def go(j):
    r, d = j; d = d[d.rsid.isin(M.rsid) & (d.neff_EUR >= .8 * d.neff_EUR.max())]; k = {}
    for p in ('EUR', 'EAS'):
        x = d[np.isfinite(d[f'beta_NHL_{p}'].astype(float)) & d[f'af_NHL_{p}'].between(.01, .99)]
        if p == 'EAS': x = x[x.neff_EAS >= .8 * x.neff_EAS.max()]
        pd.DataFrame(dict(CHR=r.chr, SNP=x.rsid, BP=x.pos, A1=x.b, A2=x.a, BETA=x[f'beta_NHL_{p}'], SE=x[f'se_NHL_{p}'], P=10.0**-x[f'nlp_NHL_{p}'])).to_csv(f'{X}/{r.locus}.{p}.txt', sep='\t', index=False); k[p] = round(d[f'neff_{p}'].max())
    out = {}
    for tag, ps in (('EURonly', ['EUR']), ('EUR_EAS', ['EUR', 'EAS'])):
        if os.path.exists(f'{X}/{r.locus}.{tag}.summary'): continue
        n = len(ps); f = lambda t: ','.join(t(p) for p in ps); cc = lambda i: ','.join([str(i)] * n)
        z = subprocess.run(['wsl', '-d', 'Ubuntu', '--', B, '--sst_file=' + f(lambda p: (f'{r.locus}.{p}.txt')), '--n_gwas=' + f(lambda p: str(k[p])), '--ref_file=' + f(lambda p: f'ref_{p}'), '--ld_file=' + f(lambda p: (f'{r.locus}.{tag}.LD.{p}')), '--out_dir=.', f'--out_name={r.locus}.{tag}', f'--chr={r.chr}', f'--bp={max(int(r.region_start), 1)},{int(r.region_end)}', '--chr_col=' + cc(1), '--snp_col=' + cc(2), '--bp_col=' + cc(3), '--a1_col=' + cc(4), '--a2_col=' + cc(5), '--eff_col=' + cc(6), '--se_col=' + cc(7), '--pval_col=' + cc(8), '--plink=' + PL, '--keep-ambig=True', '--maf=0.005', '--n_sig=10', '--level=0.95', '--min_purity=0.5', '--pval_thresh=1e-5', '--mult-step=True', '--threads=2'], capture_output=True, cwd=X); open(f'{X}/{r.locus}.{tag}.stdout', 'wb').write(z.stdout + z.stderr)
    return r.locus
with ThreadPoolExecutor(3) as ex: print(list(ex.map(go, J)))
R = pd.DataFrame(R); R.to_csv(f'{O}/susiex_eligibility.tsv', sep='\t', index=False); print(R.to_string())
