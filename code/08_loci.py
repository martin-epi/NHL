"""Loci for each meta: effects, heterogeneity, per-cohort direction, m-values, leave-out results, novelty."""
import sys, itertools, duckdb, numpy as np, pandas as pd
from scipy.stats import norm, binomtest
from config import *
from loci_lib import *
con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=6; set memory_limit='8GB'")
def mvalue(b, s, tau=0.2, pi=0.5):
    """Han & Eskin 2012 posterior probability that the effect exists in each study (exact enumeration, N(0,tau^2) effect prior, uniform config prior)."""
    ok = np.isfinite(b); b, s = b[ok], s[ok]; n = len(b); w = 1 / s**2; num = np.zeros(n); den = 0; L = []
    for T in itertools.product([0, 1], repeat=n):
        t = np.array(T, bool); l0 = norm.logpdf(b[~t], 0, s[~t]).sum()
        if t.any():
            W = w[t].sum(); m = (w[t] * b[t]).sum() / W; l1 = norm.logpdf(b[t], m, s[t]).sum() + .5 * np.log(2 * np.pi / W) + norm.logpdf(m, 0, np.sqrt(1 / W + tau**2)); 
        else: l1 = 0
        L.append((t, l0 + l1))
    v = np.array([x[1] for x in L]); v = np.exp(v - v.max()); M = np.array([x[0] for x in L]); out = np.full(len(ok), np.nan); out[ok] = (v @ M) / v.sum(); return out
def dl(b, s):
    ok = np.isfinite(b); b, w = b[ok], 1 / s[ok]**2; m = (w*b).sum()/w.sum(); q = (w*(b-m)**2).sum(); t = max(0, (q-len(b)+1)/(w.sum()-(w**2).sum()/w.sum())); w = 1/(1/w+t); m = (w*b).sum()/w.sum(); se = w.sum()**-.5; return m, se, 2*norm.sf(abs(m/se))
JOBS = {'NHL_ALL': ('NHL_ALL', 'EUR'), 'NHL_EUR': ('NHL_ALL', 'EUR'), 'NHL_EAS': ('NHL_ALL', 'EAS'), 'TNK': ('TNK', 'EUR'), 'NFL': ('NFL', 'EUR'), 'MRMEGA': ('NHL_ALL', 'EUR')}
for t in sys.argv[1:]:
    f, pop = JOBS[t]; S = META[t] if t in META else META[f]; P = f"'{RES}/meta/{f}_wide.parquet'"
    if t == 'MRMEGA': src = f"(select w.*, m.nlp_assoc nlp, m.nlp_anc_het, m.nlp_resid_het from {P} w join '{RES}/meta/NHL_ALL_mrmega.parquet' m using (chr,pos,a,b,iref))"; t0 = 'NHL_ALL'
    else: src = f"(select *, nlp_{t} nlp from {P})"; t0 = t
    d = con.execute(f"select * from {src} where isfinite(nlp) and nlp>5").df(); L = clump(d, pop, t)
    if L.empty: print(t, 'no loci'); pd.DataFrame().to_csv(f'{RES}/loci/{t}_loci_w500.tsv', sep='\t'); continue
    L = annotate(L); O = []
    for _, r in L.iterrows():
        b = np.array([r[f'beta_{s}'] for s in S], float); s_ = np.array([r[f'se_{s}'] for s in S], float); ok = np.isfinite(b); mb = r[f'beta_{t0}']; same = np.sign(b[ok]) == np.sign(mb); m, se, p = dl(b, s_)
        o = dict(locus=f"{r.chr}:{r.pos}", region=r.region, rsid=r.rsid, chr=r.chr, pos38=r.pos, effect_allele=r.b, other_allele=r.a, nearest_gene=r.nearest_gene, EAF=r[f'af_{t0}'], beta=mb, se=r[f'se_{t0}'], OR=np.exp(mb), P=10**-r.nlp, nlog10P=r.nlp, n_cohorts=int(ok.sum()), cases=r[f'ncase_{t0}'],
                 direction=''.join('?' if not k else '+' if x > 0 else '-' for x, k in zip(b, ok)), n_same_dir=int(same.sum()), sign_P=binomtest(int(same.sum()), len(same), .5, 'greater').pvalue, I2=r[f'I2_{t0}'], Q=r[f'Q_{t0}'], P_Q=10**-r[f'nlpQ_{t0}'], P_random_DL=p, start=r.start, end=r.end, region_start=r.region_start, region_end=r.region_end, n_sig=r.n_sig, n_index=r['n_index_r2_0.1'], other_index=r.other_index)
        if t == 'MRMEGA': o['P_IVW'] = 10**-r.nlp_NHL_ALL; o['P_anc_het'] = 10**-r.nlp_anc_het; o['P_resid_het'] = 10**-r.nlp_resid_het
        o.update({c: r[c] for c in ('known_class', 'in_PMID40883272', 'nearest_known', 'known_only_MVP2024', 'known_pmids')}); mv = mvalue(b, s_)
        for i, s in enumerate(S): o.update({f'EAF_{s}': r[f'af_{s}'], f'beta_{s}': b[i], f'se_{s}': s_[i], f'P_{s}': 10**-r[f'nlp_{s}'], f'm_{s}': mv[i]})
        if t in ('NHL_ALL', 'NHL_EUR'):
            pre = 'LOO_' if t == 'NHL_ALL' else 'EURLOO_'; lo = [pre + s for s in S]; pv = np.array([r[f'nlp_{x}'] for x in lo], float); bb = np.array([r[f'beta_{x}'] for x in lo], float); pr = ok
            o['LOO_min_nlog10P'] = np.nanmin(np.where(pr, pv, np.nan)) if np.isfinite(pv[pr]).any() else np.nan; o['LOO_worst_when_dropping'] = S[int(np.nanargmin(np.where(pr & np.isfinite(pv), pv, np.inf)))]
            o['LOO_same_dir'] = bool((np.sign(bb[pr & np.isfinite(bb)]) == np.sign(mb)).all()); o['LOO_all_GWS'] = bool((pv[pr] > GWS).all())
            o['LOO_class'] = 'robust' if (pv[pr] > 5).all() and o['LOO_same_dir'] else 'single-cohort driven'
            for x in lo + (['LOA_EUR', 'LOA_EAS', 'NHL_EUR', 'NHL_EAS'] if t == 'NHL_ALL' else []): o[f'beta_{x}'] = r[f'beta_{x}']; o[f'P_{x}'] = 10**-r[f'nlp_{x}']
            if t == 'NHL_ALL': o['beta_LOA_AFR'], o['P_LOA_AFR'] = r['beta_LOO_NHL_MVP_AFR'], 10**-r['nlp_LOO_NHL_MVP_AFR']
        O.append(o)
    O = pd.DataFrame(O); O.to_csv(f'{RES}/loci/{t}_loci_w500.tsv', sep='\t', index=False, float_format='%.5g')
    show = [c for c in ('locus', 'region', 'rsid', 'nearest_gene', 'EAF', 'OR', 'P', 'direction', 'I2', 'P_Q', 'LOO_min_nlog10P', 'LOO_worst_when_dropping', 'known_class', 'in_PMID40883272', 'known_only_MVP2024') if c in O]
    pd.set_option('display.width', 260, 'display.max_columns', 40, 'display.max_colwidth', 40); print(t, len(O)); print(O[show].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
