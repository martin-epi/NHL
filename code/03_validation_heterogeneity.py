"""Internal replication, external replication in PLCO, ancestry heterogeneity (meta-regression, MR-MEGA).

usage: python 03_validation_heterogeneity.py STEP [arguments]
STEP: internal_replication, plco_read, plco_test, mrmega, mrmega_input, mrmega_check
The comment above each step gives its input, output and arguments."""
import sys, os, subprocess
import duckdb, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from scipy.optimize import minimize_scalar
from scipy.stats import binomtest, chi2, norm
from config import *
from loci_lib import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('internal_replication', 'plco_read', 'plco_test', 'mrmega', 'mrmega_input', 'mrmega_check'): sys.exit(__doc__)

# ---------- internal_replication ----------
# Pre-specified in-data replication (PRESPECIFIED_RULES.md): EUR->EAS, EUR->AFR, and the two EUR half splits.
if STEP == 'internal_replication':
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=6; set memory_limit='8GB'"); P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
    TESTS = [('NHL_EUR', ['NHL_EAS', 'NHL_MVP_AFR']), ('SPLIT_US', ['SPLIT_FIUK']), ('SPLIT_FIUK', ['SPLIT_US'])]
    def shrink(b, s, p1):      # conditional-likelihood estimate given |z|>c (Zhong & Prentice 2008)
        c = norm.isf(p1 / 2); f = lambda m: -(norm.logpdf(b, m, s) - np.log(norm.sf(c - m / s) + norm.cdf(-c - m / s))); return minimize_scalar(f, bounds=sorted((0, b)), method='bounded').x
    def proxy(r, cand, tag):   # cand: discovery variants within 500 kb present in the test set; r2>=0.8 in EUR
        cand = cand[cand.rsid.notna()]
        if pd.isna(r.rsid) or cand.empty: return None
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--threads', '3', '--out', f'{TMP}/{tag}'], stdout=subprocess.DEVNULL)
        try: ld = pd.read_csv(f'{TMP}/{tag}.ld', sep=r'\s+')
        except FileNotFoundError: return None
        c = cand.merge(ld[['SNP_B', 'R2']], left_on='rsid', right_on='SNP_B').sort_values('nlp', ascending=False); return None if c.empty else c.iloc[0]
    A = []
    for disc, tests in TESTS:
        d = con.execute(f"select *, nlp_{disc} nlp from {P} where isfinite(nlp_{disc}) and nlp_{disc}>5").df()
        for p1 in (5e-8, 1e-6):
            L = clump(d, 'EUR', f'val_{disc}_{p1}', p1)
            if L.empty: continue
            L = annotate(L)
            for te in tests:
                rows = []
                for r in L.itertuples():
                    x, how = r, 'lead'
                    if not np.isfinite(getattr(r, f'beta_{te}')):
                        q = d[(d.chr == r.chr) & ((d.pos - r.pos).abs() < 5e5) & d[f'beta_{te}'].notna()]; pr = proxy(r, q, f'px_{disc}_{te}_{r.chr}_{r.pos}')
                        if pr is None: how = 'untestable'
                        else: x, how = pr, f'proxy {pr.rsid} r2={pr.R2:.2f}'
                    o = dict(discovery=disc, test=te, p_threshold=p1, locus=f'{r.chr}:{r.pos}', region=r.region, rsid=r.rsid, nearest_gene=r.nearest_gene, known_class=r.known_class, used=how)
                    if how != 'untestable':
                        b, s, bt, st = (float(getattr(x, k)) for k in (f'beta_{disc}', f'se_{disc}', f'beta_{te}', f'se_{te}'))
                        o.update(effect_allele=x.b, EAF_disc=getattr(x, f'af_{disc}'), EAF_test=getattr(x, f'af_{te}'), beta_disc=b, P_disc=10**-x.nlp, beta_wc=shrink(b, s, p1) if x.nlp > -np.log10(p1) else b, beta_test=bt, se_test=st, P_test=2 * norm.sf(abs(bt / st)), same_dir=np.sign(b) == np.sign(bt))
                    rows.append(o)
                T = pd.DataFrame(rows); T['n_tested'] = n = int(T.used.ne('untestable').sum()); 
                if n:
                    z = norm.isf(.025 / n)
                    for e, c in (('beta_disc', 'power_bonf'), ('beta_wc', 'power_bonf_wc')): T[c] = norm.sf(z - (T[e] / T.se_test).abs())
                    T['power_nominal_wc'] = norm.sf(1.959964 - (T.beta_wc / T.se_test).abs()); sd = T.same_dir == True
                    T['verdict'] = np.select([T.used.eq('untestable'), sd & (T.P_test < .05 / n), sd & (T.P_test < .05)], ['untestable', 'replicated', 'nominal'], 'not supported')
                else: T['verdict'] = 'untestable'
                A.append(T)
    A = pd.concat(A); A.to_csv(f'{RES}/loci/internal_replication_w500.tsv', sep='\t', index=False, float_format='%.5g')
    G = A.groupby(['discovery', 'test', 'p_threshold'], sort=False); R = []
    for k, g in G:
        t = g[g.used != 'untestable']; nm = t[t.region != 'MHC']; ns = int((t.same_dir == True).sum())
        R.append(dict(zip(['discovery', 'test', 'p_threshold'], k)) | dict(n_loci=len(g), n_tested=len(t), same_dir=ns, sign_P=binomtest(ns, len(t), .5, 'greater').pvalue if len(t) else np.nan, replicated=int((g.verdict == 'replicated').sum()), nominal_only=int((g.verdict == 'nominal').sum()), expected_replicated=t.power_bonf_wc.sum(), expected_nominal=t.power_nominal_wc.sum(), replicated_nonMHC=int((nm.verdict == 'replicated').sum())))
    R = pd.DataFrame(R); R.to_csv(f'{RES}/loci/internal_replication_summary_w500.tsv', sep='\t', index=False, float_format='%.4g'); print(R.to_string())
    print(A[A.p_threshold == 5e-8][['discovery', 'test', 'locus', 'region', 'rsid', 'nearest_gene', 'used', 'EAF_disc', 'EAF_test', 'beta_disc', 'P_disc', 'beta_test', 'P_test', 'power_bonf_wc', 'verdict']].to_string(index=False, float_format=lambda v: f'{v:.3g}'))

# ---------- plco_read ----------
# PLCO j_bcell (European, both sexes) -> parquet; comparison with 1000G and NHL_EUR.
if STEP == 'plco_read':
    con = duckdb.connect(); con.execute(f"set threads=6; set memory_limit='7GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{RES}/interim/plco/tmp'"); O = f'{RES}/interim/plco/raw.parquet'
    con.execute(f"""copy (select try_cast(CHR as int) chr, try_cast(POS as int) pos, SNP snp, Tested_Allele ea, Other_Allele oa, try_cast(FREQ_European as double) af, try_cast(BETA_European_all as double) b, try_cast(SE_European_all as double) s, try_cast(P_European_all as double) p, try_cast(N_European_all as int) n, try_cast(PHet_European_all as double) phet, try_cast(BETA_European_female as double) bf, try_cast(SE_European_female as double) sf, try_cast(BETA_European_male as double) bm, try_cast(SE_European_male as double) sm
 from read_csv('{ROOT}/external/PLCO/j_bcell.tsv.gz', delim='\t', header=true, all_varchar=true, quote='') where BETA_European_all<>'NA') to '{O}' (compression zstd)""")
    q = lambda s: con.execute(s).df(); print(q(f"select count(*) n, count(distinct chr) nchr, count(*) filter(chr is null) nochr, min(n) minn, median(n) medn, max(n) maxn, count(distinct chr||':'||pos||':'||ea||':'||oa) nuniq, median((b/s)**2)/.4549364 lambda_gc, median(s*sqrt(2*af*(1-af))) filter (af between .05 and .95) k from '{O}'").to_string())
    print(q(f"select n, count(*) c from '{O}' group by 1 order by 2 desc limit 12").to_string())
    con.execute(f"create table j as select t.*, r.a, r.b rb, r.rsid, r.af_EUR, w.beta_NHL_EUR wb, w.se_NHL_EUR ws, w.beta_NHL_ALL ab, if(t.ea=r.b,1,-1) sg from '{O}' t join '{RES}/ref/ref1kg.parquet' r on t.chr=r.chr and t.pos=r.pos and least(t.ea,t.oa)=r.a and greatest(t.ea,t.oa)=r.b left join '{RES}/meta/NHL_ALL_wide.parquet' w on w.chr=r.chr and w.pos=r.pos and w.a=r.a and w.b=r.b where length(t.ea)=1 and length(t.oa)=1 and t.s>0")
    r = q("select count(*) n_match, corr(if(sg=1,af,1-af),af_EUR) af_corr, count(*) filter (abs(if(sg=1,af,1-af)-af_EUR)>.2) n_afdiff, corr(sg*b/s,wb/ws) filter (isfinite(wb/ws) and isfinite(b/s)) z_corr_all, corr(sg*b/s,wb/ws) filter (isfinite(wb/ws) and abs(wb/ws)>5.45) z_corr_gws, avg((sg*b*wb>0)::int) filter (abs(wb/ws)>5.45) same_gws, count(*) filter(abs(wb/ws)>5.45) n_gws from j"); print(r.to_string())
    print(q("select (a||rb in ('AT','CG')) pal, count(*) n, corr(if(sg=1,af,1-af),af_EUR) af_corr, avg((sg*b*wb>0)::int) filter (abs(wb/ws)>5.45) same_gws, median(s*sqrt(2*af*(1-af))) filter (af between .05 and .95) k from j group by 1").to_string())
    con.execute(f"copy (select chr,pos,a,rb b,rsid,sg*b beta,s se,p,n,phet,if(sg=1,af,1-af) af,sg*bf bf,sf,sg*bm bm,sm from j where s>0) to '{RES}/interim/plco/plco.parquet'")
    print('expected k', (2/1)*(1/(4/(1/1495+1/67500)))**.5)

# ---------- plco_test ----------
# external replication of the NHL_ALL leads in PLCO (rules 76-82).
if STEP == 'plco_test':
    O = f'{RES}/plco'; TM = f'{RES}/interim/plco'; con = duckdb.connect(); con.execute("set threads=4; set enable_progress_bar=false")
    def shrink(b, s, p1=5e-8): c = norm.isf(p1/2); f = lambda m: -(norm.logpdf(b, m, s) - np.log(norm.sf(c - m/s) + norm.cdf(-c - m/s))); return minimize_scalar(f, bounds=sorted((0, b)), method='bounded').x
    L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t'); J = f"(select w.chr,w.pos,w.a,w.b,w.rsid,w.beta_NHL_ALL b1,s.se s1,s.neglog10P nlp,p.beta b2,p.se s2,p.n,p.phet,p.af,p.bf,p.sf,p.bm,p.sm from '{RES}/meta/NHL_ALL_wide.parquet' w join '{TM}/plco.parquet' p using (chr,pos,a,b) join sm s using (chr,pos,a,b))"
    c = con.execute(f"describe select * from '{RES}/meta/NHL_ALL_wide.parquet'").df().column_name.tolist()
    con.execute(f"create table sm as select chr,pos_b38 pos,other_allele a,effect_allele b,se,neglog10P from read_csv('{RES}/meta/NHL_ALL.tsv.gz',delim='\t',header=true) where length(effect_allele)=1 and length(other_allele)=1"); R = []; PX = []
    for r in L.itertuples():
        x = con.execute(f"select * from {J} where chr={r.chr} and pos={r.pos38}").df(); how, r2 = 'lead', 1.0
        if x.empty:
            o = f'{TM}/px_{r.chr}_{r.pos38}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.5', '--memory', '3000', '--out', o], stdout=subprocess.DEVNULL)
            ld = pd.read_csv(o+'.ld', sep=r'\s+') if os.path.exists(o+'.ld') else pd.DataFrame(columns=['SNP_B', 'R2']); q = con.execute(f"select * from {J} where chr={r.chr} and pos between {r.pos38-10**6} and {r.pos38+10**6}").df().merge(ld[['SNP_B', 'R2']], left_on='rsid', right_on='SNP_B'); q['d'] = (q.pos - r.pos38).abs(); q = q.sort_values(['R2', 'd'], ascending=[False, True]); PX.append(q.assign(lead=r.rsid).head(8)); x = q[q.R2 >= .8].head(1)
            if x.empty: R.append(dict(locus=r.locus, region=r.region, gene=r.nearest_gene, lead=r.rsid, used=None, best_r2=q.R2.max() if len(q) else None)); continue
            how, r2 = 'proxy', x.R2.iloc[0]
        x = x.iloc[0]; b1, s1, b2, s2 = x.b1, x.s1, x.b2, x.s2; g = np.sign(b1); wc = shrink(b1, s1) if abs(b1/s1) > norm.isf(2.5e-8) else b1; w1, w2 = s1**-2, s2**-2; bc = (b1*w1+b2*w2)/(w1+w2); sc = (w1+w2)**-.5; Q = (b1-b2)**2/(s1**2+s2**2); Qw = (wc-b2)**2/(s1**2+s2**2)
        R.append(dict(locus=r.locus, region=r.region, gene=r.nearest_gene, lead=r.rsid, used=x.rsid, how=how, r2=r2, effect_allele=x.b if g > 0 else x.a, other_allele=x.a if g > 0 else x.b, beta_meta=abs(b1), se_meta=s1, P_meta=2*norm.sf(abs(b1/s1)), beta_wc=abs(wc), beta_plco=g*b2, se_plco=s2, P1=norm.sf(g*b2/s2), same=float(g*b2 > 0), ratio=g*b2/abs(b1), n=x.n, phet_plco=x.phet, z_female=g*x.bf/x.sf, z_male=g*x.bm/x.sm, Q=Q, P_Q=chi2.sf(Q, 1), P_Q_wc=chi2.sf(Qw, 1), beta_comb=abs(bc)*np.sign(bc*g), se_comb=sc, P_comb=2*norm.sf(abs(bc/sc))))
    D = pd.DataFrame(R); NEW = {'rs9668139', 'rs56278785', 'rs66867810'}; D['set'] = np.where(D.region == 'MHC', 'MHC', np.where(D.lead.isin(NEW), 'novel', 'known')); D['m'] = D['set'].map(dict(novel=3, known=27, MHC=1))
    D['power_nom_raw'] = norm.sf(norm.isf(.05) - D.beta_meta/D.se_plco); D['power_bonf_raw'] = norm.sf(norm.isf(.05/D.m) - D.beta_meta/D.se_plco)
    D['power_nom'] = norm.sf(norm.isf(.05) - D.beta_wc/D.se_plco); D['power_bonf'] = norm.sf(norm.isf(.05/D.m) - D.beta_wc/D.se_plco)
    D['old_class_not_used'] = np.select([D.used.isna(), D.P1 < .05/D.m, D.P1 < .05, (D.beta_plco <= 0) | (D.beta_plco < .2*D.beta_wc)], ['查不到', '外部重复', '名义支持', '未支持'], '方向一致，证据不足'); D.to_csv(f'{O}/replication.tsv', sep='\t', index=False); pd.set_option('display.width', 300); pd.set_option('display.max_columns', 50)
    print(D[['locus','gene','lead','used','r2','beta_meta','beta_wc','beta_plco','se_plco','P1','P_Q','ratio','power_nom','power_nom_raw','power_bonf','power_bonf_raw','P_meta','P_comb','old_class_not_used']].round(4).assign(P_comb=D.P_comb.map('{:.2e}'.format), P_meta=D.P_meta.map('{:.2e}'.format)).to_string())
    if PX: print(pd.concat(PX)[['lead','rsid','pos','R2','b1','nlp','b2','s2']].to_string()); pd.concat(PX).to_csv(f'{O}/proxy_candidates.tsv', sep='\t', index=False)
    S = []
    for n, d in (('30 non-MHC', D[D['set'] != 'MHC']), ('27 known', D[D['set'] == 'known']), ('3 novel', D[D['set'] == 'novel'])):
        t = d[d.used.notna()]; k = int(t.same.sum()); m = len(d); e = lambda a: norm.sf(norm.isf(a) - t.beta_wc/t.se_plco)
        S.append(dict(set=n, loci=len(d), tested=len(t), same=k, sign_P=binomtest(k, len(t), .5, 'greater').pvalue, nominal=int((t.P1 < .05).sum()), nominal_expected=e(.05).sum(), nominal_expected_raw=t.power_nom_raw.sum(), bonf_expected_raw=norm.sf(norm.isf(.05/m)-t.beta_meta/t.se_plco).sum(), nominal_binom_P=binomtest(int((t.P1 < .05).sum()), len(t), .05, 'greater').pvalue, bonf=int((t.P1 < .05/m).sum()), bonf_expected=e(.05/m).sum(), Q_sum_P=chi2.sf(((t.beta_wc-t.beta_plco)**2/t.se_plco**2).sum(), len(t))))
    S = pd.DataFrame(S); S.to_csv(f'{O}/summary.tsv', sep='\t', index=False); print(S.round(4).to_string())
    rng = np.random.default_rng(1); M = []
    def slope(x, y, sx, sy): return minimize_scalar(lambda b: (((y - b*x)**2)/(sy**2 + b*b*sx**2)).sum(), bounds=(-1, 3), method='bounded').x
    for n, d in (('30 non-MHC', D[(D['set'] != 'MHC')]), ('27 known', D[D['set'] == 'known'])):
        t = d[d.used.notna()]
        for lab, x in (('raw', t.beta_meta), ('winner-corrected', t.beta_wc)):
            a = [v.values for v in (x, t.beta_plco, t.se_meta, t.se_plco)]; bs = [slope(*[v[i] for v in a]) for i in (rng.integers(0, len(t), len(t)) for _ in range(2000))]; M.append(dict(set=n, meta_beta=lab, slope=slope(*a), lo=np.quantile(bs, .025), hi=np.quantile(bs, .975)))
    M = pd.DataFrame(M); M.to_csv(f'{O}/slope.tsv', sep='\t', index=False); print(M.round(3).to_string())

# ---------- mrmega ----------
# MR-MEGA (Magi 2017) model re-implemented in numpy: meta-regression of cohort effects on T=2 axes of genetic variation
# (classical MDS of mean squared allele-frequency differences). Needs >= T+3 = 5 cohorts per SNP. Output meta/NHL_ALL_mrmega.parquet
if STEP == 'mrmega':
    S = META['NHL_ALL']; K = len(S); T = 2; P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='8GB'")
    g = con.execute(f"select chr,pos,{','.join('af_'+s for s in S)} from {P} where " + ' and '.join(f'af_{s} between .05 and .95' for s in S) + ' and not (chr=6 and pos between 25000000 and 34000000)').df()
    g['bin'] = g.pos // 1_000_000; g = g.groupby(['chr', 'bin']).first(); X = g[['af_' + s for s in S]].to_numpy()
    D = ((X[:, :, None] - X[:, None, :])**2).mean(0)
    J = np.eye(K) - 1 / K; ev, U = np.linalg.eigh(-.5 * J @ D @ J); o = np.argsort(-ev)[:T]; PC = U[:, o] * np.sqrt(ev[o])
    print('SNPs for MDS', len(X)); print(pd.DataFrame(PC, index=S, columns=['PC1', 'PC2'])); print('eigenvalues', np.sort(ev)[::-1])
    pd.DataFrame(PC, index=S, columns=['PC1', 'PC2']).to_csv(f'{RES}/meta/mrmega_axes.tsv', sep='\t')
    A = np.column_stack([np.ones(K), PC]); w = None; lp = lambda q, df: -chi2.logsf(np.maximum(q, 0), df) / np.log(10)
    for c in range(1, 23):
        d = con.execute(f"select chr,pos,a,b,iref,{','.join(f'beta_{s},se_{s}' for s in S)} from {P} where chr={c}").df()
        B = d[['beta_' + s for s in S]].to_numpy(); W = d[['se_' + s for s in S]].to_numpy()**-2; ok = np.isfinite(B); k = ok.sum(1)
        i = np.flatnonzero(k >= T + 3); B, W, k = np.where(ok, B, 0)[i], np.where(ok, W, 0)[i], k[i]
        XtWX = np.einsum('nk,ki,kj->nij', W, A, A); XtWy = np.einsum('nk,ki,nk->ni', W, A, B)
        cond = np.linalg.cond(XtWX); g_ok = cond < 1e10; i, B, W, k, XtWX, XtWy = [z[g_ok] for z in (i, B, W, k, XtWX, XtWy)]
        al = np.linalg.solve(XtWX, XtWy[..., None])[..., 0]; tss0 = (W * B * B).sum(1); mod = (al * XtWy).sum(1); rss = tss0 - mod
        fe = (W * B).sum(1)**2 / W.sum(1); rssF = tss0 - fe
        t = pa.table(dict(chr=d.chr.values[i], pos=d.pos.values[i], a=d.a.values[i], b=d.b.values[i], iref=d.iref.values[i], k=k, chisq_assoc=mod, nlp_assoc=lp(mod, T + 1), nlp_anc_het=lp(rssF - rss, T), nlp_resid_het=lp(rss, k - T - 1)))
        if w is None: w = pq.ParquetWriter(f'{RES}/meta/NHL_ALL_mrmega.parquet', t.schema, compression='zstd')
        w.write_table(t)
    w.close()
    q = f"'{RES}/meta/NHL_ALL_mrmega.parquet'"
    print(con.execute(f"select count(*) n, median(chisq_assoc)/{chi2.ppf(.5, T+1)} lam, count(*) filter (nlp_assoc>7.30103) gws from {q}").df())

# ---------- mrmega_input ----------
# Export the same 7-cohort input (variants with >=5 cohorts, as tested by 03_validation_heterogeneity.py mrmega) for the original MR-MEGA. One file per cohort.
if STEP == 'mrmega_input':
    O = f'{RES}/tools/run_mrmega'; os.makedirs(O, exist_ok=True); S = META['NHL_ALL']; P = f"'{RES}/meta/NHL_ALL_wide.parquet'"
    con = duckdb.connect(); con.execute("set enable_progress_bar=false; set threads=6; set memory_limit='8GB'")
    k = '+'.join(f'(isfinite(beta_{s}) and beta_{s} is not null)::int' for s in S)
    print(con.execute(f"select count(*) n, count(distinct (chr,pos,a,b,iref)) u, count(*) filter (a=b) same from {P} where {k}>=5").df())
    for s in S:
        n = F[s][3] + F[s][4]
        con.execute(f"copy (select chr||':'||pos||':'||a||':'||b||':'||iref MARKERNAME, b EA, a NEA, af_{s} EAF, beta_{s} BETA, se_{s} SE, {n} N, chr CHROMOSOME, pos \"POSITION\" from {P} where {k}>=5 and isfinite(beta_{s}) order by chr,pos,a,b,iref) to '{O}/{s}.txt' (delimiter ' ', header, quote '')")
        print(s, os.path.getsize(f'{O}/{s}.txt') // 10**6, 'MB', flush=True)
    open(f'{O}/mrmega.in', 'w', newline='\n').write('\n'.join(f'{s}.txt' for s in S))
    pc = [l.split('\t') for l in open(f'{RES}/meta/mrmega_axes.tsv').read().splitlines()[1:]]
    open(f'{O}/mrmega_ownpc.in', 'w', newline='\n').write('\n'.join(f'{a}.txt {b} {c}' for a, b, c in pc)); assert [p[0] for p in pc] == S

# ---------- mrmega_check ----------
# Compare the original MR-MEGA v0.2 output with 03_validation_heterogeneity.py mrmega. usage: 03_validation_heterogeneity.py mrmega_check official|ownpc
if STEP == 'mrmega_check':
    tag = argv[1]; O = f'{RES}/tools/run_mrmega'; con = duckdb.connect(); con.execute("set enable_progress_bar=false; set threads=6; set memory_limit='10GB'")
    con.execute(f"create view o as select * from read_csv('{O}/{tag}.result', delim='\t', header=true, nullstr='NA', all_varchar=true)")
    d = con.execute(f"""select m.chr, m.pos, m.a, m.b, m.iref, m.k, m.chisq_assoc x1, m.nlp_assoc, m.nlp_anc_het, m.nlp_resid_het, o.EA=m.b ea_ok, o.Ncohort::double nco, o.chisq_association::double c1, o.chisq_ancestry_het::double c2, o.chisq_residual_het::double c3, o.ndf_residual_het::double df3, o."P-value_association"::double p1, o."P-value_ancestry_het"::double p2, o."P-value_residual_het"::double p3, o.Comments com
 from '{RES}/meta/NHL_ALL_mrmega.parquet' m full join o on o.MarkerName = m.chr||':'||m.pos||':'||m.a||':'||m.b||':'||m.iref""").df()
    print('rows', len(d), 'only official', d.chr.isna().sum(), 'only own', d.nco.isna().sum(), 'official without result', d.c1.isna().sum(), d.com.value_counts(dropna=False).to_dict(), 'EA mismatch', (d.ea_ok == False).sum(), 'k mismatch', (d.k != d.nco).sum())
    d = d.dropna(subset=['chr', 'c1']); lp = lambda x, df: -chi2.logsf(np.maximum(x, 0), df) / np.log(10)
    d['o1'], d['o2'], d['o3'] = lp(d.c1, 3), lp(d.c2, 2), lp(d.c3, d.df3)      # -log10 P from the official chi-square values (avoids rounding/underflow of printed P)
    for n, a, b, p in (('association', 'nlp_assoc', 'o1', 'p1'), ('ancestry het', 'nlp_anc_het', 'o2', 'p2'), ('residual het', 'nlp_resid_het', 'o3', 'p3')):
        e = (d[a] - d[b]).abs(); pp = d[p] > 1e-12; print(f"{n}: r={np.corrcoef(d[a], d[b])[0,1]:.8f} median|d|={e.median():.2e} 99.9%={e.quantile(.999):.3g} max={e.max():.3g} at {d.chr[e.idxmax()]:.0f}:{d.pos[e.idxmax()]:.0f}; n>0.01 {int((e > .01).sum())} n>0.1 {int((e > .1).sum())}; printed P vs chi2 max d {(-np.log10(d[p][pp]) - d[b][pp]).abs().max():.2g}; P<5e-8 own {int((d[a] > 7.30103).sum())} official {int((d[b] > 7.30103).sum())} both {int(((d[a] > 7.30103) & (d[b] > 7.30103)).sum())}")
    print('lambda own', d.x1.median() / chi2.ppf(.5, 3), 'official', d.c1.median() / chi2.ppf(.5, 3))
    d['chr'] = d.chr.astype(int); d['pos'] = d.pos.astype(int); L = pd.read_csv(f'{RES}/loci/MRMEGA_loci_w500.tsv', sep='\t'); q = L.merge(d, left_on=['chr', 'pos38', 'effect_allele', 'other_allele'], right_on=['chr', 'pos', 'b', 'a'], how='left')
    q = q.assign(P_own=10**-q.nlp_assoc, P_official=10**-q.o1, Pank_own=10**-q.nlp_anc_het, Pank_official=10**-q.o2, Pres_own=10**-q.nlp_resid_het, Pres_official=10**-q.o3)[['locus', 'rsid', 'nearest_gene', 'P_IVW', 'P_own', 'P_official', 'Pank_own', 'Pank_official', 'Pres_own', 'Pres_official']]
    q.to_csv(f'{RES}/meta/check_mrmega_loci_{tag}.tsv', sep='\t', index=False); print(q.to_string(float_format=lambda v: f'{v:.3g}'))
    if tag == 'official':
        w = con.execute(f"select * from '{RES}/meta/NHL_ALL_wide.parquet' where 1=0").df().columns; r = d[d.o1 > 5]; con.register('r', r[['chr', 'pos', 'a', 'b', 'iref', 'o1']]); x = con.execute(f"select w.chr,w.pos,w.rsid,w.a,w.b,r.o1 nlp from '{RES}/meta/NHL_ALL_wide.parquet' w join r using (chr,pos,a,b,iref)").df(); C = clump(x, 'EUR', 'MRMEGA_official'); C['locus'] = C.chr.astype(str) + ':' + C.pos.astype(str)
        print('loci official', len(C), 'own', len(L)); ov = lambda A, B, ca, cb: [((B.chr == c) & ((B[cb] - p).abs() < 1_000_000)).any() for c, p in zip(A.chr, A[ca])]
        print('official leads not in own:', C.locus[~np.array(ov(C, L, 'pos', 'pos38'))].tolist(), 'own leads not in official:', L.locus[~np.array(ov(L, C, 'pos38', 'pos'))].tolist(), 'identical leads', len(set(C.locus) & set(L.locus)), 'changed', sorted(set(L.locus) ^ set(C.locus)))
        f = d[((d.nlp_assoc > 7.30103) != (d.o1 > 7.30103))]; print('significance flips', len(f)); print(f.assign(own=10**-f.nlp_assoc, off=10**-f.o1)[['chr', 'pos', 'own', 'off']].to_string())
        d[d[['nlp_assoc', 'o1']].max(axis=1) > 5][['chr', 'pos', 'a', 'b', 'k', 'nlp_assoc', 'o1', 'nlp_anc_het', 'o2', 'nlp_resid_het', 'o3']].to_csv(f'{RES}/meta/check_mrmega_P1e-5.tsv', sep='\t', index=False)
