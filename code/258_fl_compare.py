"""31 NHL loci and known FL loci in the current and rebuilt FL; new / lost loci. Outputs in fl_rebuilt/."""
import subprocess, os, duckdb, numpy as np, pandas as pd
from scipy.stats import binomtest
from config import *
import loci_lib
O = f'{RES}/fl_rebuilt'; W = f"'{O}/fl_meta_wide.parquet'"; con = duckdb.connect(); pd.set_option('display.width', 260, 'display.max_columns', 40)
def ld(rs, ch, kb=500, r2=0):
    t = f'{O}/clump/ld_{rs}'; subprocess.run([PLINK,'--bfile',f'{SW}/1kg.v3/EUR','--r2','in-phase','--ld-snp',rs,'--chr',str(ch),'--ld-window-kb',str(kb),'--ld-window','999999','--ld-window-r2',str(r2),'--memory','3000','--out',t], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pd.read_csv(t+'.ld', sep=r'\s+') if os.path.exists(t+'.ld') else pd.DataFrame(columns=['SNP_B','R2'])
def row(x, ea=None):
    s = 1 if ea is None or x.b == ea else -1; f = lambda v: 10**-v
    return dict(used_rsid=x.rsid, effect_allele=x.b if s == 1 else x.a, other_allele=x.a if s == 1 else x.b, beta_current=s*x.b_o, se_current=x.s_o, P_current=f(x.n_o), beta_finngen=s*x.b_f, P_finngen=f(x.n_f), beta_panukb=s*x.b_u, se_panukb=x.s_u, P_panukb=f(x.n_u), beta_implied_ukb292=s*x.b_impl, se_implied_ukb292=x.s_impl, beta_rebuilt=s*x.beta, se_rebuilt=x.se, P_rebuilt=f(x.nlp), pct_change_beta=100*(x.beta/x.b_o-1), delta_nlog10P=x.nlp-x.n_o, P_het=x.P_het, source=x.source)
L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_submission.tsv', sep='\t'); R = []
for r in L.itertuples():
    d = con.execute(f"select * from {W} where chr={r.chr} and pos between {r.pos38}-500000 and {r.pos38}+500000").df(); x = d[(d.pos == r.pos38) & (d.a == min(r.effect_allele, r.other_allele)) & (d.b == max(r.effect_allele, r.other_allele))]; how, s = 'lead', r.effect_allele; good = d[(d.source == 'both') & d.b_o.notna()]; base = dict(locus=r.locus, lead=r.rsid, nearest_gene=r.nearest_gene, NHL_beta=r.beta, NHL_P=r.P)
    if x.empty or x.index[0] not in good.index:
        q = ld(r.rsid, r.chr, r2=.8); m = good.merge(q[['SNP_B','R2']], left_on='rsid', right_on='SNP_B').sort_values('R2', ascending=False)
        if len(m): x, how, s = m.iloc[[0]], f'proxy r2={m.R2.iloc[0]:.2f}', None
        elif x.empty: R.append(base | dict(used='not available')); continue
        else: how = 'lead (' + x.source.iloc[0] + ')'
    R.append(base | dict(used=how) | row(x.iloc[0], s))
R = pd.DataFrame(R); t = .05/7; R['bonf_current'], R['bonf_rebuilt'], R['gws_current'], R['gws_rebuilt'] = R.P_current < t, R.P_rebuilt < t, R.P_current < 5e-8, R.P_rebuilt < 5e-8; R.to_csv(f'{O}/nhl31_current_vs_rebuilt.tsv', sep='\t', index=False, float_format='%.5g')
f = lambda b, s: '–' if pd.isna(b) else f'{b:+.3f}（{s:.3f}）'; g = lambda p: '–' if pd.isna(p) else f'{p:.1e}'
for r in R.itertuples(): print(f"| {r.nearest_gene} | {r.lead}{'' if r.used.startswith('lead') else '（代理 '+str(r.used_rsid)+'）'} | {r.effect_allele} | {f(r.beta_current,r.se_current)} | {g(r.P_current)} | {f(r.beta_rebuilt,r.se_rebuilt)} | {g(r.P_rebuilt)} | {f(r.beta_panukb,r.se_panukb)} | {g(r.P_het)} |{' <<bonf change' if r.bonf_current!=r.bonf_rebuilt else ''}{r.used if not r.used=='lead' else ''}")
nm = R[R.nearest_gene != 'HLA-DQB1 (1 kb)']; print('31: smaller P', (R.delta_nlog10P > 0).sum(), 'larger', (R.delta_nlog10P < 0).sum(), 'GWS cur/reb', R.gws_current.sum(), R.gws_rebuilt.sum(), 'bonf', R.bonf_current.sum(), R.bonf_rebuilt.sum(), 'same dir cur/reb', (R.beta_current*R.beta_rebuilt > 0).sum(), 'r beta', nm[['beta_current','beta_rebuilt']].corr().iloc[0,1], 'median abs pct', R.pct_change_beta.abs().median())
b = nm[nm.P_finngen < .05]; print('PanUKB same dir as FinnGen where FinnGen P<.05', (b.beta_panukb*b.beta_finngen > 0).sum(), len(b))
# known FL loci
c = pd.read_csv(f'{RES}/ref/gwas_catalog_lymphoid.tsv', sep='\t', dtype={'pmid': str}); c = c[c.efo == 'follicular lymphoma'][['chr','pos','rsid','p','pmid']]
k = pd.read_csv(f'{RES}/ref/known_paper.tsv', sep='\t', dtype={'pmid': str}); k = k[k.trait.isin(['FL','Follicular lymphoma'])][['chr','pos','rsid','p','pmid']]; K = pd.concat([c, k]); K['chr'] = pd.to_numeric(K.chr, errors='coerce'); K['pos'] = pd.to_numeric(K.pos, errors='coerce'); K = K.dropna(subset=['chr','pos']); K = K[(K.p < 5e-8) & K.chr.between(1, 22)].astype({'chr': int, 'pos': int}); K['pmid'] = K.pmid.astype(str)
K = K.sort_values('p').groupby(['chr','pos'], as_index=False).agg(rsid=('rsid','first'), report_P=('p','min'), pmids=('pmid', lambda v: ';'.join(sorted(set(v))))).sort_values(['chr','pos']).reset_index(drop=True); mh = (K.chr == 6) & K.pos.between(25e6, 34e6); K['loc'] = np.where(mh, -1, ((K.chr != K.chr.shift()) | (K.pos-K.pos.shift() >= 1e6)).cumsum())
con.register('K', K); v = con.execute(f"select K.loc,K.rsid report_rsid,K.report_P,K.pmids,w.* from K join {W} w on w.chr=K.chr and w.pos=K.pos where length(a)=1 and length(b)=1").df()
A = pd.concat([v[['loc','chr','pos','report_rsid','report_P','pmids']], pd.DataFrame([row(x) for x in v.itertuples()])], axis=1).sort_values('report_P'); A['rep'] = A.beta_current.notna() & A.beta_rebuilt.notna(); A['best_of_locus'] = False; A.loc[A[A.rep].drop_duplicates('loc').index, 'best_of_locus'] = True; A = A.sort_values(['chr','pos']); A.insert(3, 'nearest_gene', [loci_lib.gene(r.chr, r.pos) for r in A.itertuples()]); A.to_csv(f'{O}/known_fl_variants_current_vs_rebuilt.tsv', sep='\t', index=False, float_format='%.5g')
print('\nknown FL variants', len(K), 'loci', K['loc'].nunique(), 'with data', A[A.best_of_locus]['loc'].nunique()); 
for r in A[A.best_of_locus].itertuples(): print(f"| {r.chr}:{r.pos} | {r.nearest_gene} | {r.report_rsid} | {r.pmids} | {f(r.beta_current,r.se_current)} | {g(r.P_current)} | {f(r.beta_rebuilt,r.se_rebuilt)} | {g(r.P_rebuilt)} | {f(r.beta_panukb,r.se_panukb)} | {g(r.P_het)} |")
print(K[~K['loc'].isin(A[A.best_of_locus]['loc'])].to_string())
# new / lost
rd = lambda n: pd.read_csv(f'{O}/loci_{n}.tsv', sep='\t'); cu, cs, re_ = rd('current'), rd('current_shared'), rd('rebuilt'); g0 = con.execute(f"select chr,pos from {W} where n_o>7.30103").df(); g1 = con.execute(f"select chr,pos from {W} where nlp>7.30103").df(); far = lambda x, G: not ((G.chr == x.chr) & ((G.pos-x.pos).abs() <= 500000)).any()
N = re_[[far(x, g0) for x in re_.itertuples()]].assign(change='new'); X = cu[[far(x, g1) for x in cu.itertuples()]].assign(change='lost'); Y = pd.concat([N, X]); 
print('\nloci current', len(cu), 'current on shared variants', len(cs), 'rebuilt', len(re_), 'new', len(N), 'lost', len(X)); rows = []
for x in Y.itertuples():
    q = ld(x.rsid, x.chr) if isinstance(x.rsid, str) else pd.DataFrame(columns=['SNP_B','R2']); y = con.execute(f"select pos,rsid,n_o,n_f,n_u,nlp,source from {W} where chr={x.chr} and pos between {x.pos}-500000 and {x.pos}+500000").df(); s = dict(change=x.change, chr=x.chr, pos38=x.pos, rsid=x.rsid, nearest_gene=x.nearest_gene, a=x.a, b=x.b, region_min_P_current=10**-y.n_o.max(), region_min_P_rebuilt=10**-y.nlp.max(), nearest_known=x.nearest_known) | {k: v for k, v in row(x._replace(nlp=x.nlp_rebuilt)).items()}; rows.append(s); print(s)
    m = y.merge(q[q.R2 >= .6][['SNP_B','R2']], left_on='rsid', right_on='SNP_B').sort_values('R2', ascending=False); print(m.head(6).to_string())
pd.DataFrame(rows).to_csv(f'{O}/new_lost_loci.tsv', sep='\t', index=False, float_format='%.5g')
print(con.execute(f"select chr,min(pos),max(pos),count(*) n,max(n_f) nf,source from {W} where n_f>7.30103 and source='FinnGen_only' group by all order by chr").df().to_string())
