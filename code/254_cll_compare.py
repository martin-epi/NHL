"""31 NHL loci, known CLL loci, new loci and PLCO direction, before vs after. Outputs in cll_plus_plco/."""
import subprocess, os, duckdb, numpy as np, pandas as pd
from scipy.stats import norm, binomtest
from config import *
O = f'{RES}/cll_plus_plco'; W = f"'{O}/cll_meta_wide.parquet'"; con = duckdb.connect(); pd.set_option('display.width', 260, 'display.max_columns', 40)
def ld(rs, ch, kb=1000, r2=0):
    t = f'{O}/clump/ld_{rs}'; subprocess.run([PLINK,'--bfile',f'{SW}/1kg.v3/EUR','--r2','in-phase','--ld-snp',rs,'--chr',str(ch),'--ld-window-kb',str(kb),'--ld-window','999999','--ld-window-r2',str(r2),'--memory','3000','--out',t], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pd.read_csv(t+'.ld', sep=r'\s+') if os.path.exists(t+'.ld') else pd.DataFrame(columns=['SNP_A','SNP_B','R2','BP_B'])
C = "chr,pos,a,b,rsid,af_existing af,beta_existing b0,se_existing s0,nlp_existing n0,beta_plco bp,se_plco sp,P_plco pp,beta b1,se s1,nlp n1,P_het,I2,source"
def row(x, ea=None):
    s = 1 if ea is None or x.b == ea else -1
    return dict(used_rsid=x.rsid, effect_allele=x.b if s == 1 else x.a, other_allele=x.a if s == 1 else x.b, EAF=x.af if s == 1 else 1-x.af, beta_before=s*x.b0, se_before=x.s0, P_before=10**-x.n0, beta_plco=s*x.bp, se_plco=x.sp, P_plco=x.pp, beta_after=s*x.b1, se_after=x.s1, P_after=10**-x.n1, pct_change_beta=100*(x.b1/x.b0-1) if x.b0 else np.nan, delta_nlog10P=x.n1-x.n0, P_het=x.P_het, source=x.source, plco_same_dir=np.nan if x.source != 'both' else bool(x.b0*x.bp > 0))
# 1) 31 NHL loci
L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_submission.tsv', sep='\t'); R = []
for r in L.itertuples():
    d = con.execute(f"select {C} from {W} where chr={r.chr} and pos between {r.pos38}-500000 and {r.pos38}+500000").df(); x = d[(d.pos == r.pos38) & (d.a == min(r.effect_allele, r.other_allele)) & (d.b == max(r.effect_allele, r.other_allele))]; how = 'lead'; s = r.effect_allele
    base = dict(locus=r.locus, lead=r.rsid, nearest_gene=r.nearest_gene, NHL_beta=r.beta, NHL_P=r.P)
    if x.empty or x.source.iloc[0] != 'both':
        q = ld(r.rsid, r.chr, 500, .8); m = d[d.source == 'both'].merge(q[['SNP_B','R2']], left_on='rsid', right_on='SNP_B').sort_values('R2', ascending=False)
        if len(m): x, how, s = m.iloc[[0]], f'proxy r2={m.R2.iloc[0]:.2f}', None
        elif x.empty: R.append(base | dict(used='not available')); continue
        else: how = 'lead (existing only)'
    R.append(base | dict(used=how) | row(x.iloc[0], s) | dict(NHL_same_dir_after=np.nan if s is None else bool(np.sign(r.beta) == np.sign(x.b1.iloc[0]*(1 if x.b.iloc[0] == s else -1)))))
R = pd.DataFrame(R); R['gws_before'], R['gws_after'] = R.P_before < 5e-8, R.P_after < 5e-8; thr = .05/7; R['asset_bonf_before'], R['asset_bonf_after'] = R.P_before < thr, R.P_after < thr
R.to_csv(f'{O}/nhl31_before_after.tsv', sep='\t', index=False, float_format='%.5g'); print(R[['lead','nearest_gene','used','used_rsid','effect_allele','beta_before','P_before','beta_plco','P_plco','beta_after','P_after','pct_change_beta','P_het','asset_bonf_before','asset_bonf_after']].round(4).to_string())
# 2) known CLL loci: single-trait CLL reports with P<5e-8
c = pd.read_csv(f'{RES}/ref/gwas_catalog_lymphoid.tsv', sep='\t', dtype={'pmid': str}); c = c[(c.efo == 'B-cell chronic lymphocytic leukemia') & ~c.reported.str.contains('time to first')][['chr','pos','rsid','p','pmid']]
k = pd.read_csv(f'{RES}/ref/known_paper.tsv', sep='\t', dtype={'pmid': str}); k = k[k.trait.isin(['CLL','Chronic lymphocytic leukemia'])][['chr','pos','rsid','p','pmid']]
K = pd.concat([c, k]); K['chr'] = pd.to_numeric(K.chr, errors='coerce'); K['pos'] = pd.to_numeric(K.pos, errors='coerce'); K = K.dropna(subset=['chr','pos']); K = K[(K.p < 5e-8) & K.chr.between(1, 22)].astype({'chr': int, 'pos': int})
K['pmid'] = K.pmid.astype(str).str.replace('.0', '', regex=False); K = K.sort_values('p').groupby(['chr','pos'], as_index=False).agg(rsid=('rsid','first'), p=('p','min'), pmids=('pmid', lambda v: ';'.join(sorted(set(v))))).sort_values(['chr','pos']).reset_index(drop=True)
mhc = (K.chr == 6) & K.pos.between(25e6, 34e6); K['loc'] = np.where(mhc, -1, ((K.chr != K.chr.shift()) | (K.pos - K.pos.shift() >= 1_000_000)).cumsum())
con.register('K', K); v = con.execute(f"select K.loc,K.rsid report_rsid,K.p report_P,K.pmids,w.* from K join (select {C} from {W}) w on w.chr=K.chr and w.pos=K.pos").df(); v['al'] = (v.a.str.len() == 1) & (v.b.str.len() == 1); v = v[v.al]
v = v[(v.report_rsid == v.rsid) | ~v.duplicated(['chr','pos'], keep=False)]
A = pd.concat([v[['loc','chr','pos','report_rsid','report_P','pmids']].reset_index(drop=True), pd.DataFrame([row(x) for x in v.itertuples()])], axis=1); A['best_of_locus'] = ~A.sort_values('report_P').duplicated('loc').reindex(A.index)
g = __import__('loci_lib').gene; A.insert(3, 'nearest_gene', [g(r.chr, r.pos) for r in A.itertuples()]); A['only_PMID40883272'] = A.pmids == '40883272'; A = A.sort_values(['chr','pos']); A.to_csv(f'{O}/known_cll_variants_before_after.tsv', sep='\t', index=False, float_format='%.5g')
B = A[A.best_of_locus]; B.to_csv(f'{O}/known_cll_loci_before_after.tsv', sep='\t', index=False, float_format='%.5g')
print('\nknown CLL: reported variants', len(K), 'loci', K['loc'].nunique(), '| found variants', len(A), 'loci', len(B)); print(B[['chr','pos','nearest_gene','report_rsid','report_P','beta_before','P_before','beta_plco','P_plco','beta_after','P_after','P_het','source']].round(4).to_string())
bb = B[B.source == 'both']; nn = bb.P_before.pipe(np.log10)
print('known loci: GWS before/after', (B.P_before < 5e-8).sum(), (B.P_after < 5e-8).sum(), '| more significant after', (bb.delta_nlog10P > 0).sum(), 'of', len(bb), '| median %change beta', bb.pct_change_beta.median(), 'range', bb.pct_change_beta.min(), bb.pct_change_beta.max(), '| het P<.05', (bb.P_het < .05).sum())
missing = K[~K['loc'].isin(B['loc'])]; print('loci without data', missing[['chr','pos','rsid']].to_string())
# 3) direction of PLCO, descriptive
S = []
def cons(nm, b0, s0, bp, sp):
    ok = np.isfinite(b0*bp); b0, s0, bp, sp = b0[ok], s0[ok], bp[ok], sp[ok]; n = len(b0); k = int((b0*bp > 0).sum()); p1 = norm.sf(np.sign(b0)*bp/sp); w = 1/sp**2; sl = (w*b0*bp).sum()/(w*b0*b0).sum(); S.append(dict(set=nm, n=n, same_dir=k, sign_P=binomtest(k, n, .5, 'greater').pvalue, one_sided_P05=int((p1 < .05).sum()), slope_plco_on_existing=sl, slope_se=(1/(w*b0*b0).sum())**.5))
be = pd.read_csv(f'{O}/loci_before.tsv', sep='\t'); cons('existing GWS loci leads (P<5e-8, incl MHC)', *(be[x].to_numpy(float) for x in ('beta_existing','se_existing','beta_plco','se_plco')))
cons('known CLL loci', *(bb[x].to_numpy(float) for x in ('beta_before','se_before','beta_plco','se_plco'))); r31 = R[R.source == 'both']; cons('31 NHL loci', *(r31[x].to_numpy(float) for x in ('beta_before','se_before','beta_plco','se_plco')))
rb = r31[r31.P_before < .05/7]; cons('31 NHL loci, CLL P<0.05/7 before', *(rb[x].to_numpy(float) for x in ('beta_before','se_before','beta_plco','se_plco')))
S = pd.DataFrame(S); S.to_csv(f'{O}/plco_direction.tsv', sep='\t', index=False, float_format='%.4g'); print(S.to_string())
# 4) new / lost loci
af = pd.read_csv(f'{O}/loci_after.tsv', sep='\t'); G0 = con.execute(f"select chr,pos,rsid from {W} where nlp_existing>-log10(5e-8)").df(); G1 = con.execute(f"select chr,pos,rsid from {W} where nlp>-log10(5e-8)").df()
far = lambda x, G: not ((G.chr == x.chr) & ((G.pos - x.pos).abs() <= 500000)).any(); N = af[[far(x, G0) for x in af.itertuples()]]; lost = be[[far(x, G1) for x in be.itertuples()]]; print('\nloci before/after', len(be), len(af), 'new', len(N), 'lost', len(lost)); out = []
import loci_lib; KA = loci_lib.known()
for x in N.itertuples():
    q = ld(x.rsid, x.chr); r2 = dict(zip(q.SNP_B, q.R2)); y = KA[(KA.chr == x.chr) & ((KA.pos - x.pos).abs() <= 1e6)].copy(); y['r2'] = y.rsid.map(r2); y['kb'] = (y.pos - x.pos)/1000
    print(x.chr, x.pos, x.rsid, x.nearest_gene, 'n_sig', x.n_sig, 'before P', 10**-x.nlp_existing, 'after', 10**-x.nlp, 'plco', x.beta_plco, x.P_plco, 'het', x.P_het); print(y.sort_values('r2', ascending=False)[['rsid','pos','p','pmid','cls','lab','kb','r2']].head(12).to_string())
    l31 = L[(L.chr == x.chr) & ((L.pos38 - x.pos).abs() <= 1e6)]; t = [(z.rsid, z.nearest_gene, r2.get(z.rsid)) for z in l31.itertuples()]; print('  31 loci nearby', t); h = y[y.r2 >= .1].sort_values('r2', ascending=False); hc = y[y.lab.isin(['CLL']) | y.lab.str.contains('chronic lymphocytic', case=False)].sort_values('r2', ascending=False)
    w = con.execute(f"select b,a,af_existing from {W} where chr={x.chr} and pos={x.pos}").fetchone(); out.append(dict(chr=x.chr, pos38=x.pos, rsid=x.rsid, nearest_gene=x.nearest_gene, effect_allele=x.b, other_allele=x.a, EAF=w[2], beta_before=x.beta_existing, P_before=10**-x.nlp_existing, beta_plco=x.beta_plco, P_plco=x.P_plco, beta_after=x.beta_t, se_after=x.se_t, P_after=10**-x.nlp, P_het=x.P_het, n_gws_variants=x.n_sig, best_CLL_report='' if hc.empty else f'{hc.rsid.iloc[0]} P={hc.p.iloc[0]:.1e} PMID {hc.pmid.iloc[0]} r2={hc.r2.iloc[0]} {hc.kb.iloc[0]:.0f}kb', nearby_NHL_locus=str(t)))
pd.DataFrame(out).to_csv(f'{O}/new_loci.tsv', sep='\t', index=False, float_format='%.5g')
