"""(rules 122-125, 129): instrument selection (plink clump r2<0.001, 10 Mb, 1000G EUR), harmonisation, both directions. No MR estimate is computed here.
Outputs autoimmune_mr/instruments.tsv (every clumped instrument with status) and autoimmune_mr/instrument_counts.tsv."""
import os, json, subprocess, duckdb, numpy as np, pandas as pd
from scipy.stats import norm
from config import *
ALT = os.environ.get('AIMR_ALT') == '1'; O = f'{RES}/autoimmune_mr' + ('/t1d_noNfilter' if ALT else ''); os.makedirs(O, exist_ok=True); I = f'{RES}/interim/aimr'; T = f'{I}/clump'; os.makedirs(T, exist_ok=True); con = duckdb.connect(); con.execute("set threads=6; set memory_limit='8GB'")
CO = ['MVP', 'UKB', 'FINNGEN', 'MGI']; CC = dict(MVP=(5910, 443358), UKB=(2267, 414840), FINNGEN=(5538, 372159), MGI=(1108, 48894)); NEFF = {k: 4 / (1/a + 1/b) for k, (a, b) in CC.items()}
VER = {'NHL_EUR': CO, 'NHL_noUKB': ['MVP', 'FINNGEN', 'MGI'], 'NHL_US': ['MVP', 'MGI'], 'NHL_MGI': ['MGI']}
PAIR = [(d, 'NHL_EUR', 'main') for d in ['RA', 'PSC', 'MS', 'PBC', 'SLE', 'JIA', 'VIT']] + [('PSO', 'NHL_noUKB', 'main'), ('T1D', 'NHL_US', 'main'), ('IBD', 'NHL_MGI', 'main'), ('IBD', 'NHL_EUR', 'descriptive')]
if ALT: PAIR = [('T1D_noN', 'NHL_US', 'sensitivity')]; VER = {'NHL_US': VER['NHL_US']}      # rule 135-136
REG = [('PTPN22',1,112.8,114.9),('TNFAIP3',6,137.0,138.9),('SH2B3/ATXN2',12,110.4,112.6),('16p11.2',16,28.0,31.4),('TNFRSF14/MMEL1',1,2.0,3.2),('STAT4',2,190.5,191.7),('CTLA4/CD28',2,203.2,204.4),('BACH2',6,89.4,90.8),('IRF5/TNPO3',7,128.4,129.5),('IL2RA',10,5.5,6.6),('CLEC16A',16,10.4,11.8),('TYK2',19,9.8,10.9),('CD40',20,45.6,46.7)]
cols = ','.join(f'beta_NHL_{c}_EUR b_{c}, se_NHL_{c}_EUR s_{c}, af_NHL_{c}_EUR f_{c}' for c in CO)
con.execute(f"create table nhl as select chr,pos,a,b,{cols} from '{RES}/meta/NHL_ALL_wide.parquet' where length(a)=1 and length(b)=1 and chr between 1 and 22 and ({' or '.join(f'se_NHL_{c}_EUR>0' for c in CO)})")
def ivw(x, cs):
    w = np.array([1 / x[f's_{c}']**2 for c in cs], float); b = np.array([x[f'b_{c}'] for c in cs], float); f = np.array([x[f'f_{c}'] for c in cs], float); ne = np.array([[NEFF[c]] for c in cs]); ok = np.isfinite(w) & np.isfinite(b) & (w > 0); w = np.where(ok, w, 0); b = np.where(ok, b, 0); s = w.sum(0); m = ok & np.isfinite(f)
    with np.errstate(all='ignore'): return (w * b).sum(0) / s, np.where(s > 0, 1 / np.sqrt(s), np.nan), (np.where(m, f, 0) * ne).sum(0) / (m * ne).sum(0), ok.sum(0)
def clump(x, tag):
    x = x.sort_values(['chr', 'pos']).drop_duplicates('rsid').reset_index(drop=True); x[['rsid', 'p']].rename(columns={'rsid': 'SNP', 'p': 'P'}).to_csv(f'{T}/{tag}.txt', sep='\t', index=False)
    for e in ('clumped',):
        if os.path.exists(f'{T}/{tag}.{e}'): os.remove(f'{T}/{tag}.{e}')
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--extract', f'{T}/{tag}.txt', '--clump', f'{T}/{tag}.txt', '--clump-p1', '5e-8', '--clump-p2', '5e-8', '--clump-r2', '0.001', '--clump-kb', '10000', '--memory', '3000', '--threads', '4', '--out', f'{T}/{tag}'], stdout=subprocess.DEVNULL)
    return x[x.rsid.isin(pd.read_csv(f'{T}/{tag}.clumped', sep=r'\s+').SNP)].copy() if os.path.exists(f'{T}/{tag}.clumped') else x.iloc[:0].copy()
def psafe(x):      # order by z where the file P underflows
    return np.where(x.p > 1e-300, x.p, np.maximum(10.0 ** np.maximum(norm.logsf(x.z.abs()) / np.log(10) + np.log10(2), -307), 1e-307))
def harm(h):       # exposure (bx,sx,fx) and outcome (by,sy,fy), both per allele b
    pal = [set(q) in ({'A', 'T'}, {'C', 'G'}) for q in zip(h.a, h.b)]; h['palindromic'] = pal; st = np.where(h.by.isna() | ~(h.sy > 0), 'missing in outcome', 'used').astype(object); u = st == 'used'
    amb = lambda f: f.isna() | f.between(.42, .58); st[u & h.palindromic & (h.fx.isna() | h.fy.isna())] = 'palindromic, no frequency'; u = st == 'used'
    st[u & h.palindromic & (amb(h.fx) | amb(h.fy) | ((h.fx > .5) != (h.fy > .5)))] = 'palindromic, ambiguous'; u = st == 'used'; st[u & ((h.fx - h.fy).abs() > .2)] = 'frequency difference >0.2'; u = st == 'used'; st[u & ~((h.bx / h.sx)**2 >= 10)] = 'F<10'; h['status'] = st; return h
A = []; C = []; done = {}
con.execute(f"create table r as select chr,pos,a,b,rsid,af_EUR from '{RES}/ref/ref1kg.parquet' where length(a)=1 and length(b)=1 and af_EUR>0.01 and af_EUR<0.99 qualify count(*) over (partition by chr,pos)=1")
RIV = {}
for v, cs in VER.items():      # reverse instruments
    x = con.execute("select n.*, r.rsid, r.af_EUR from nhl n join r using(chr,pos,a,b) where not (chr=6 and pos between 25000000 and 34000000)").df() if 'X' not in done else done['X']; done['X'] = x; x = x.copy(); x['bx'], x['sx'], x['fx'], x['k'] = ivw(x, cs); x['z'] = x.bx / x.sx; x['p'] = 2 * norm.sf(x.z.abs()); x = x[(x.p < 5e-8) & (x.fx.isna() | x.fx.between(.01, .99))]; RIV[v] = clump(x, f"rev_{v}{'_alt' if ALT else ''}"); print('reverse', v, 'GWS', len(x), 'IV', len(RIV[v]), 'k', RIV[v].k.tolist(), flush=True)
for d, v, role in PAIR:
    q = json.load(open(f'{I}/{d}.json')); x = con.execute(f"select * from '{I}/{d}.parquet' where p<5e-8 and not (chr=6 and pos between 25000000 and 34000000)").df(); x['p'] = psafe(x); iv = clump(x, f'fwd_{d}')
    con.register('iv', iv); h = con.execute("select iv.chr,iv.pos,iv.a,iv.b,iv.rsid,iv.af_EUR,iv.af fx,iv.beta bx,iv.se sx,iv.p px,n.* exclude(chr,pos,a,b) from iv left join nhl n using(chr,pos,a,b)").df(); h['by'], h['sy'], h['fy'], h['k'] = ivw(h, VER[v])
    for c in VER[v]: h[f'by_no{c}'], h[f'sy_no{c}'] = ivw(h, [z for z in VER[v] if z != c])[:2] if len(VER[v]) > 1 else (np.nan, np.nan)
    h = harm(h); h.insert(0, 'direction', 'forward'); h.insert(1, 'disease', d); h.insert(2, 'version', v); h.insert(3, 'role', role); h['nx'] = q['neff']; h['ny'] = sum(NEFF[c] for c in VER[v]); A.append(h); C.append(dict(direction='forward', disease=d, version=v, role=role, n_gws=len(x), n_clumped=len(iv), **h.status.value_counts().to_dict()))
    iv = RIV[v]; con.register('iv2', iv)
    if len(iv):
        h = con.execute(f"select iv2.*, t.beta_out as \"by\", t.se_out as sy, t.af as fy from iv2 left join '{I}/{d}.parquet' t using(chr,pos,a,b)").df().rename(columns={'p': 'px'}).drop(columns='z')
        for c in VER[v]: h[f'bx_no{c}'], h[f'sx_no{c}'] = ivw(h, [z for z in VER[v] if z != c])[:2] if len(VER[v]) > 1 else (np.nan, np.nan)
        h = harm(h); h.insert(0, 'direction', 'reverse'); h.insert(1, 'disease', d); h.insert(2, 'version', v); h.insert(3, 'role', role); h['ny'] = q['neff']; h['nx'] = sum(NEFF[c] for c in VER[v]); A.append(h)
    C.append(dict(direction='reverse', disease=d, version=v, role=role, n_clumped=len(iv), **(h.status.value_counts().to_dict() if len(iv) else {})))
A = pd.concat(A, ignore_index=True).sort_values(['direction', 'disease', 'version', 'chr', 'pos']).reset_index(drop=True); A['shared_region'] = [next((n for n, c, s, e in REG if c == ch and s * 1e6 <= p <= e * 1e6), '') for ch, p in zip(A.chr, A.pos)]; A.to_csv(f'{O}/instruments.tsv', sep='\t', index=False)
C = pd.DataFrame(C).fillna(0); C.to_csv(f'{O}/instrument_counts.tsv', sep='\t', index=False); print(C.to_string())
