"""Known / candidate-independent / new calls by r2 (not distance alone), and disease tier A-F, for every r2<0.1 index SNP (adjustments 4 and 5: reports searched within +-500 kb). usage: 31_tier.py META ... -> loci/{META}_index_tiered.tsv, loci/{META}_loci_tiered.tsv. Old tables are not modified."""
import re, subprocess, os, duckdb, numpy as np, pandas as pd
from config import *
from loci_lib import known, gene
T = f'{RES}/interim/clump'; con = duckdb.connect(); con.execute('set threads=3')
st = pd.read_csv(f'{RES}/ref/known_studies.tsv', sep='\t', dtype=str).dropna(subset=['accession']).drop_duplicates('accession').set_index('accession')
k = known().reset_index(drop=True); k['trait'] = [st.trait.get(a) if isinstance(a, str) and a in st.index else l for a, l in zip(k.accession, k.lab)]; k['anc'] = [st.ancestry.get(a, '') if isinstance(a, str) else '' for a in k.accession]
EASP = {'39707004', '23749188', '27470079', '31879220', '40465716'}   # studies with East Asian discovery samples not labelled through a Catalog accession
k['eas'] = k.anc.fillna('').str.contains('East Asian') | k.pmid.isin(EASP)
NHLS = {'FL', 'DLBCL', 'MZL', 'MCL', 'LPL-WM', 'LPL_WM', 'PTCL'}
def tier(t, pmid):
    if pmid in ('36273105', '31407831', '28112199'): return 'D'
    if t.startswith('ASSET:'): s = set(t[6:].split(',')); return 'A' if s <= NHLS else 'B' if s == {'CLL'} else 'C' if s == {'HL'} else 'D' if s & (NHLS | {'CLL', 'HL'}) else 'O'
    if pmid == '40883272': return {'CLL': 'B', 'HL': 'C', 'MM': 'O', 'MGUS': 'O', 'MM-MGUS': 'O', 'Cell-P': 'D'}.get(t, 'A' if t in NHLS else None) or ('B' if t.startswith('Chronic lymphocytic') else 'C' if t.startswith('Hodgkin') else 'A' if re.match('Follicular|Diffuse|Marginal|Lymphoplasm', t) else 'O' if re.match('Multiple|Monoclonal', t) else 'D')
    if re.search('acute|b-cell lymphoblastic|myeloma|gammopathy|^Leukemia', t, re.I): return 'O'
    if re.search(r'non-hodgkin|nhl|follicular|large b|marginal|mantle|waldenstr|lymphoplasma|central nervous|nk/t|mycosis|t-cell|natural killer|mature b', t, re.I): return 'A'
    if re.search('hodgkin', t, re.I): return 'C'
    if re.search('chronic lymph|lymphocytic leuk|lymphoid leuk', t, re.I): return 'B'
    if re.search('lymphoma', t, re.I): return 'D'      # "malignant lymphoma"/"lymphoma": HL and NHL not separated
    return '?'
k['tier'] = [tier(str(t), str(p)) for t, p in zip(k.trait, k.pmid)]; k.groupby(['tier', 'pmid', 'trait']).size().rename('n').reset_index().to_csv(f'{RES}/ref/known_tier_map.tsv', sep='\t', index=False); print(k.tier.value_counts().to_dict(), k[k.tier == '?'].trait.unique())
ref = con.execute(f"select chr,pos,rsid,af_EUR,af_EAS from '{RES}/ref/ref1kg.parquet'").df()

import sys; from concurrent.futures import ThreadPoolExecutor
ALIAS = {'6:484476': 'rs147193201'}      # T/TCTAA deletion without rsID in the meta = rs147193201 (dbSNP 6:484477 CTAACT/CT; EAS frequency 0.0595 vs 0.0599)
W = 500_000; byp = ref[ref.rsid.str.startswith('rs', na=False)]
def ld(job):      # one plink call per chromosome and panel: all index SNPs x all reported SNPs
    tag, pop, ch, idx, cand = job; o = f'{T}/tier_{tag}_{pop}_{ch}'; open(o + '.txt', 'w').write('\n'.join(sorted(set(idx) | set(cand))) + '\n'); open(o + '.idx', 'w').write('\n'.join(sorted(set(idx))) + '\n')
    for e in ('.ld', '.frq'):
        if os.path.exists(o + e): os.remove(o + e)
    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/{pop}', '--chr', str(ch), '--extract', o + '.txt', '--freq', '--r2', '--ld-snp-list', o + '.idx', '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0', '--memory', '2000', '--threads', '1', '--out', o], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    f = pd.read_csv(o + '.frq', sep=r'\s+') if os.path.exists(o + '.frq') else pd.DataFrame(dict(SNP=[], MAF=[])); d = pd.read_csv(o + '.ld', sep=r'\s+') if os.path.exists(o + '.ld') else pd.DataFrame(dict(SNP_A=[], SNP_B=[], R2=[]))
    return pop, ch, set(f[f.MAF > 0].SNP), dict(zip(zip(d.SNP_A, d.SNP_B), d.R2))
import json      # pairs whose reported variant is absent from the local panel: exact r2 from Ensembl 1000G genotypes (33_geno_r2.py), pair -> [r2_EUR, r2_EAS]
CF = f'{RES}/ref/ensembl_r2_cache.json'; CA = json.load(open(CF)) if os.path.exists(CF) else {}
TIER_NOTE = '依据 PMID 23047821：5633 例 B 细胞 NHL、7034 例对照，rs3789068 OR=1.21，P=2.21e-11，常见 B 细胞亚型效应相近；该研究是 67 个候选 SNP 的验证基因分型研究，不是全基因组扫描。本位点 I2=68%，随机效应 P=2.3e-4。'
def run(t):
    src = f'{RES}/loci/{t}_loci_w500.tsv'; od = f'{RES}/loci'; L = pd.read_csv(src, sep='\t')
    if L.empty or 'chr' not in L: print(t, 'no loci'); return
    f = 'NHL_ALL' if t.startswith('NHL') or t == 'MRMEGA' else t; bc = 'NHL_ALL' if f == 'NHL_ALL' else t; I = []
    for r in L.itertuples():
        mh = r.region == 'MHC'; ids = [r.rsid if isinstance(r.rsid, str) else r.locus] + (r.other_index.split(';') if isinstance(r.other_index, str) and not mh else [])
        for j, s in enumerate(ids): I.append(dict(locus=r.locus, region=r.region, lead_gene=r.nearest_gene, index_snp=s, is_lead=j == 0, lpos=r.pos38, lchr=r.chr))
    I = pd.DataFrame(I); pc = {'NHL_EUR': 'NHL_EUR', 'NHL_EAS': 'NHL_EAS'}.get(t, bc); cols = [c for c in {'NHL_EUR', pc} if f == 'NHL_ALL' or c == pc]
    w = con.execute(f"select rsid,chr,pos," + ','.join(f'beta_{c},power(10,-nlp_{c}::double) P_{c}' for c in cols) + f" from '{RES}/meta/{f}_wide.parquet' where rsid in ({','.join(repr(s) for s in I.index_snp)}) or (chr::varchar||':'||pos::varchar) in ({','.join(repr(s) for s in I.index_snp)})").df()
    R = []
    for r in I.itertuples():
        m = w[(w.rsid == r.index_snp) | ((w.chr.astype(str) + ':' + w.pos.astype(str)) == r.index_snp)]
        if r.is_lead: m = m[m.pos == r.lpos] if (m.pos == r.lpos).any() else m
        if m.empty: R.append(dict(chr=r.lchr, pos=r.lpos)); continue
        R.append(m.sort_values(f'P_{pc}').iloc[0].drop('rsid').to_dict())
    I = pd.concat([I.drop(columns=['lpos', 'lchr']), pd.DataFrame(R)], axis=1).astype({'chr': int, 'pos': int}); I['index_snp'] = I.index_snp.replace(ALIAS); N = {}
    for r in I[I.region != 'MHC'].itertuples():
        x = k[(k.chr == r.chr) & ((k.pos - r.pos).abs() <= W)].copy(); q = byp[(byp.chr == r.chr) & byp.pos.isin(x.pos)].groupby('pos').rsid.apply(list).to_dict()
        x['cand'] = [sorted(set(re.findall(r'rs\d+', str(s))) | set(q.get(p, []))) for s, p in zip(x.rsid, x.pos)]; N[r.Index] = x
    J = [(t, pop, c, [r.index_snp for r in g.itertuples()], [y for r in g.itertuples() for z in N[r.Index].cand for y in z]) for c, g in I[I.region != 'MHC'].groupby('chr') for pop in ('EUR', 'EAS')]
    with ThreadPoolExecutor(4) as ex: res = {(p, c): (ok, d) for p, c, ok, d in ex.map(ld, J)}
    miss = sorted({(r.index_snp, y) for r in I[I.region != 'MHC'].itertuples() for c, p in zip(N[r.Index].cand, N[r.Index].pos) if not (r.index_snp in c or p == r.pos) and not (r.index_snp in res['EUR', r.chr][0] and any(y in res['EUR', r.chr][0] for y in c)) for y in c if r.index_snp.startswith('rs')})
    new = ['|'.join(p) for p in miss if '|'.join(p) not in CA]
    if new: CA.update({p: [None, None] for p in new}); json.dump(CA, open(CF, 'w'), indent=0); print('RUN 33_geno_r2.py, then repeat: new pairs', new)
    O, D = [], []
    for r in I.itertuples():
        o = r._asdict(); o.pop('Index')
        if r.region == 'MHC': o.update(signal='MHC（单独说明）', tier='MHC'); O.append(o); continue
        x = N[r.Index]
        def r2(pop, c, p):
            if r.index_snp in c or p == r.pos: return 1.
            ok, d = res[pop, r.chr]; v = [d.get((r.index_snp, y), 0.) for y in c if y in ok and r.index_snp in ok]; return max(v) if v else np.nan
        x['r2_EUR'] = [r2('EUR', c, p) for c, p in zip(x.cand, x.pos)]; x['r2_EAS'] = [r2('EAS', c, p) if e or t == 'NHL_EAS' else np.nan for c, p, e in zip(x.cand, x.pos, x.eas)]
        def r2e(c, j=0): v = [CA.get(f'{r.index_snp}|{y}', [None, None])[j] for y in c]; v = [z for z in v if z is not None]; return max(v) if v else np.nan
        x['r2_source'] = np.where(x.r2_EUR.notna(), '1kg.v3 EUR', ''); e_ = [r2e(c) if pd.isna(z) else np.nan for c, z in zip(x.cand, x.r2_EUR)]; x.loc[pd.notna(e_), 'r2_source'] = 'Ensembl 1000G phase 3 genotypes'; x['r2_EUR'] = x.r2_EUR.fillna(pd.Series(e_, index=x.index, dtype=float))
        x['r2_EAS'] = [r2e(c, 1) if pd.isna(z) and (e or t == 'NHL_EAS') else z for c, z, e in zip(x.cand, x.r2_EAS, x.eas)]
        x['r2'] = x[['r2_EUR', 'r2_EAS']].max(axis=1); x['dist_kb'] = (x.pos - r.pos).abs() / 1000; D.append(x.assign(index_snp=r.index_snp)[['index_snp', 'rsid', 'chr', 'pos', 'dist_kb', 'trait', 'pmid', 'tier', 'eas', 'r2_EUR', 'r2_EAS', 'r2_source']])
        h = x[x.r2 >= .1]; un = x[x.r2.isna()]; ti = [y for y in 'ABCDO' if (h.tier == y).any()]
        if x.empty: sig, tt = '新位点（±500 kb 内无报道）', 'F'
        elif len(h): sig, tt = '已知信号', ti[0]
        elif len(un): sig, tt = '已知区域内，无法判断', 'E'
        else: sig, tt = '已知区域内候选独立信号', 'E'
        b = (h[h.tier == tt] if len(h) else x).sort_values('r2', ascending=False, na_position='last')
        fm = lambda z: '; '.join(f"{i.rsid} ({i.trait}; PMID {i.pmid}; r2={'NA' if pd.isna(i.r2) else format(i.r2, '.2f')}{' EAS' if pd.notna(i.r2_EAS) and not i.r2_EUR >= i.r2_EAS else ''}; {i.dist_kb:.0f} kb)" for i in z.drop_duplicates(['rsid', 'trait']).head(4).itertuples())
        o.update(signal=sig, tier=tt, tiers_r2ge0_1=''.join(ti), index_in_EUR_panel=r.index_snp in res['EUR', r.chr][0], n_reported_500kb=x.rsid.nunique(), n_r2_unknown=un.rsid.nunique(), max_r2=x.r2.max() if len(x) else np.nan, evidence=fm(b), unknown_reports=fm(un)); O.append(o)
    O = pd.DataFrame(O); O.to_csv(f'{od}/{t}_index_tiered.tsv', sep='\t', index=False, float_format='%.5g')
    if D: pd.concat(D).to_csv(f'{od}/{t}_reported_r2.tsv', sep='\t', index=False, float_format='%.4g')
    u = O[O.is_lead].set_index('locus'); S = L.copy()
    if os.path.exists(f'{RES}/loci/{t}_loci.tsv'):      # keep the old distance-only class next to the new columns
        z = pd.read_csv(f'{RES}/loci/{t}_loci.tsv', sep='\t'); S['known_class_old_rule'] = [next((y.known_class for y in z.itertuples() if y.chr == r.chr and (y.pos38 == r.pos38 or (y.region == 'MHC') == (r.region == 'MHC') and abs(y.pos38 - r.pos38) < 1e6)), '') for r in S.itertuples()]
    for c in ('signal', 'tier', 'tiers_r2ge0_1', 'max_r2', 'n_reported_500kb', 'n_r2_unknown', 'evidence', 'unknown_reports'): S[c] = S.locus.map(u[c]) if c in u else np.nan
    S['other_index_tiers'] = S.locus.map({l: '; '.join(f'{i.index_snp}:{i.tier}({i.signal})' for i in g.itertuples()) for l, g in O[~O.is_lead].groupby('locus')}); S['tier_note'] = np.where(S.rsid == 'rs6708784', TIER_NOTE, '') if t == 'NHL_ALL' else ''; S.to_csv(f'{od}/{t}_loci_tiered.tsv', sep='\t', index=False)
    O['gene'] = O.lead_gene.str.split(' ').str[0]; pd.set_option('display.width', 280, 'display.max_colwidth', 60, 'display.max_columns', 40); print('==', t, len(S), S.tier.value_counts().to_dict()); print(O[['locus', 'gene', 'index_snp', 'is_lead'] + [c for c in O if c.startswith('P_')] + ['signal', 'tier', 'tiers_r2ge0_1', 'max_r2', 'n_reported_500kb', 'n_r2_unknown']].to_string(), flush=True)
for t in sys.argv[1:]: run(t)
