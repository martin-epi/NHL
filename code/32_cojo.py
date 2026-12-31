"""Exploratory COJO (GCTA 1.94.1 in WSL, NHL_EUR meta, 1000G phase 3 EUR n=503). Every index SNP other than the lead, plus tier-E ones. usage: 32_cojo.py -> loci/cojo_conditional.tsv, loci/cojo_slct.tsv"""
import duckdb, subprocess, os, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from config import *
O = f'{RES}/interim/cojo'; os.makedirs(O, exist_ok=True); W = f'{RES}/meta/NHL_ALL_wide.parquet'; con = duckdb.connect(); con.execute('set threads=4')
G = '/path/to/software/gcta-1.94.1-linux-kernel-4-x86_64/gcta64'; wp = lambda p: p      # map to a WSL path here if GCTA runs under WSL
I = pd.concat([pd.read_csv(f'{RES}/loci/{m}_index_tiered.tsv', sep='\t').assign(src=m) for m in ('NHL_ALL', 'NHL_EUR', 'NFL', 'MRMEGA')])
I = I[I.region != 'MHC']; sec = I[(~I.is_lead.astype(bool)) | (I.tier == 'E')].index_snp.unique().tolist(); allidx = I.index_snp.unique().tolist()
rep = pd.concat([pd.read_csv(f'{RES}/{d}/{m}_reported_r2.tsv', sep='\t') for d, m in (('loci', 'NHL_ALL'), ('loci', 'NHL_EUR'), ('loci', 'NFL'))]); rep['pos'] = rep.pos.astype(int)
q = lambda s: ','.join(repr(x) for x in s)
c = con.execute(f"select rsid,chr,pos,a,b,af_NHL_EUR af,beta_NHL_EUR beta,se_NHL_EUR se,nlp_NHL_EUR nlp,nlp_NHL_ALL from '{W}' where rsid in ({q(sec)})").df()
c = c.sort_values(['chr', 'pos']); reg = []; print('conditioned variants', len(c), set(sec) - set(c.rsid))
for r in c.itertuples():
    if reg and reg[-1][0] == r.chr and r.pos - reg[-1][2] < 1_000_000: reg[-1][2] = r.pos
    else: reg.append([r.chr, r.pos, r.pos])
def run(g):
    ch, a, b = g; t = f'{ch}_{a}'; C = duckdb.connect(); C.execute('set threads=2')
    d = C.execute(f"select rsid SNP, b A1, a A2, af_NHL_EUR freq, beta_NHL_EUR b, se_NHL_EUR se, power(10,-nlp_NHL_EUR::double) p, ncase_NHL_EUR nc from '{W}' where chr={ch} and pos between {a-1000000} and {b+1000000} and rsid like 'rs%' and isfinite(beta_NHL_EUR)").df().drop_duplicates('SNP', keep=False)
    d['N'] = (1 / (2 * d.freq * (1 - d.freq) * d.se**2)).round().astype(int); d['p'] = d.p.clip(1e-300)      # effective N implied by freq and SE (log-odds scale, Vp=1)
    d[['SNP', 'A1', 'A2', 'freq', 'b', 'se', 'p', 'N']].to_csv(f'{O}/{t}.ma', sep='\t', index=False); d.SNP.to_csv(f'{O}/{t}.ids', index=False, header=False)
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(ch), '--extract', f'{O}/{t}.ids', '--make-bed', '--memory', '2000', '--threads', '2', '--out', f'{O}/{t}'], stdout=subprocess.DEVNULL)
    def gcta(arg, out): 
        for e in ('.cma.cojo', '.jma.cojo'):
            if os.path.exists(f'{O}/{out}{e}'): os.remove(f'{O}/{out}{e}')
        x = subprocess.run(['wsl', '-d', 'Ubuntu', '--', G, '--bfile', wp(f'{O}/{t}'), '--cojo-file', wp(f'{O}/{t}.ma'), '--maf', '0.01', '--cojo-wind', '10000', '--threads', '2', *arg, '--out', wp(f'{O}/{out}')], capture_output=True); open(f'{O}/{out}.stdout', 'wb').write(x.stdout + x.stderr)
    gcta(['--cojo-slct', '--cojo-p', '5e-8'], t + '_slct'); S = pd.read_csv(f'{O}/{t}_slct.jma.cojo', sep='\t').assign(region=t) if os.path.exists(f'{O}/{t}_slct.jma.cojo') else pd.DataFrame()
    bim = set(pd.read_csv(f'{O}/{t}.bim', sep='\t', header=None)[1]); R = []; P = dict(zip(d.SNP, d.p)); ld = {}
    here = [s for s in allidx if s in P]; L = I[I.is_lead.astype(bool) & I.index_snp.isin(here)]
    for r in c[(c.chr == ch) & c.pos.between(a, b)].itertuples():
        src = I[I.index_snp == r.rsid]; lead = set(); 
        for x in src.itertuples(): lead |= set(I[(I.src == x.src) & (I.locus == x.locus) & I.is_lead.astype(bool)].index_snp)
        lead -= {r.rsid}; known = set(rep[(rep.chr == ch) & ((rep.pos - r.pos).abs() <= 500000)].rsid) - {r.rsid}; other = {s for s in here if P[s] < P.get(r.rsid, 1)} - {r.rsid}
        for nm, st in (('lead', lead), ('lead + all stronger index SNPs + reported SNPs', lead | other | known)):
            st = [s for s in st if s in bim]
            if not st or r.rsid not in bim: R.append(dict(snp=r.rsid, chr=ch, pos=r.pos, conditioned_on=nm, given=';'.join(st), note='SNP or conditioning set not in panel')); continue
            # prune the conditioning set (r2>0.9 among themselves) to keep COJO stable, strongest first
            st.sort(key=lambda s: P.get(s, 1)); k = f'{t}_{r.rsid}_{nm[:4]}{len(nm)}'; open(f'{O}/{k}.set', 'w').write('\n'.join(st + [r.rsid]) + '\n')
            subprocess.run([PLINK, '--bfile', f'{O}/{t}', '--extract', f'{O}/{k}.set', '--r2', 'square', '--write-snplist', '--threads', '1', '--memory', '1000', '--out', f'{O}/{k}'], stdout=subprocess.DEVNULL)
            m = pd.read_csv(f'{O}/{k}.ld', sep='\t', header=None).to_numpy(); n = [x.strip() for x in open(f'{O}/{k}.snplist')]; m = pd.DataFrame(m, n, n); keep = []
            for s in st:
                if all(m.loc[s, z] < .9 for z in keep): keep.append(s)
            mx = m.loc[r.rsid, keep].max(); keep = [s for s in keep if m.loc[r.rsid, s] < .9]; open(f'{O}/{k}.cond', 'w').write('\n'.join(keep) + '\n')
            gcta(['--cojo-cond', wp(f'{O}/{k}.cond'), '--cojo-collinear', '0.95'], k); f = f'{O}/{k}.cma.cojo'; o = dict(snp=r.rsid, chr=ch, pos=r.pos, conditioned_on=nm, given=';'.join(keep), max_r2_with_given=mx)
            if os.path.exists(f):
                y = pd.read_csv(f, sep='\t'); y = y[y.SNP == r.rsid]
                if len(y): y = y.iloc[0]; o.update(effect_allele=y.refA, freq=y.freq, freq_1000G=y.freq_geno, beta=y.b, se=y.se, P=y.p, beta_cond=y.bC, se_cond=y.bC_se, P_cond=y.pC)
            R.append(o)
    return S, R
with ThreadPoolExecutor(3) as ex: res = list(ex.map(run, reg))
S = pd.concat([s for s, _ in res]); R = pd.DataFrame([x for _, r in res for x in r]); R = R.merge(I.drop_duplicates('index_snp').set_index('index_snp')[['tier']], left_on='snp', right_index=True, how='left')
R.to_csv(f'{RES}/loci/cojo_conditional.tsv', sep='\t', index=False, float_format='%.5g'); S.to_csv(f'{RES}/loci/cojo_slct.tsv', sep='\t', index=False, float_format='%.5g')
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_colwidth', 60); print(R[[x for x in ('snp', 'tier', 'conditioned_on', 'given', 'max_r2_with_given', 'P', 'P_cond', 'beta', 'beta_cond', 'freq', 'freq_1000G', 'note') if x in R]].to_string()); print(S[['region', 'SNP', 'bp', 'freq', 'b', 'p', 'bJ', 'pJ', 'LD_r']].to_string())
