"""Fixed-effect meta-analysis, genomic control checks and locus definition.

usage: python 01_meta_loci.py STEP [arguments]
STEP: meta, export, loci, gc_adjust, metal_check
The comment above each step gives its input, output and arguments."""
import sys, glob, json, shutil, itertools, subprocess
import duckdb, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from scipy.stats import binomtest, chi2, norm
from config import *
from loci_lib import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('meta', 'export', 'loci', 'gc_adjust', 'metal_check'): sys.exit(__doc__)

# ---------- meta ----------
# Fixed-effect IVW meta on allele-matched GRCh38 keys + all pre-specified leave-out / split subsets. usage: 01_meta_loci.py meta NHL_ALL|NFL|TNK
# Effect allele everywhere = b. A variant enters a subset meta only when present in >=2 of its cohorts (or in all, if the subset has one cohort).
if STEP == 'meta':
    name = argv[1]; S = META[name]; K = len(S)
    sub = {name: S}
    if name == 'NHL_ALL':
        E, A = META['NHL_EUR'], META['NHL_EAS']; sub.update(NHL_EUR=E, NHL_EAS=A)
        for s in S: sub['LOO_' + s] = [x for x in S if x != s]
        for s in E: sub['EURLOO_' + s] = [x for x in E if x != s]
        sub['LOA_EUR'] = [x for x in S if not x.endswith('EUR')]; sub['LOA_EAS'] = [x for x in S if not x.endswith('EAS')]
        sub['SPLIT_US'] = ['NHL_MVP_EUR', 'NHL_MGI_EUR']; sub['SPLIT_FIUK'] = ['NHL_FINNGEN_EUR', 'NHL_UKB_EUR']
    lp = lambda z: -(norm.logsf(np.abs(z)) + np.log(2)) / np.log(10)
    def run(c):
        con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='4GB'; set threads=3")
        sel = ','.join(f"max(beta) filter (s={i}) b{i}, max(se) filter (s={i}) s{i}, max(af) filter (s={i}) f{i}, max(nlp) filter (s={i}) p{i}" for i in range(K))
        un = ' union all '.join(f"select chr,pos,a,b,iref,beta,se,af,nlp,n,rsid,{i} s from '{RES}/interim/qc/{s}.parquet' where chr={c}" for i, s in enumerate(S))
        # variants seen in one cohort only cannot be meta-analysed and are not carried forward (they remain in interim/qc)
        d = con.execute(f"select chr,pos,a,b,iref,any_value(rsid) rsid,{sel} from ({un}) group by chr,pos,a,b,iref having count(*)>1 order by pos,a,b,iref").df()
        B = d[[f'b{i}' for i in range(K)]].to_numpy(float); SE = d[[f's{i}' for i in range(K)]].to_numpy(float); AF = d[[f'f{i}' for i in range(K)]].to_numpy(float)
        ok = np.isfinite(B); W = np.where(ok, 1 / SE**2, 0); B0 = np.where(ok, B, 0); o = {}
        for t, L in sub.items():
            ix = [S.index(x) for x in L]; Wt, Bt, k = W[:, ix], B0[:, ix], ok[:, ix].sum(1); sw = Wt.sum(1); use = k >= min(2, len(ix))
            with np.errstate(all='ignore'):
                b = np.where(use, (Wt * Bt).sum(1) / sw, np.nan); se = np.where(use, sw**-.5, np.nan)
                o[f'beta_{t}'], o[f'se_{t}'], o[f'nlp_{t}'] = b, se, lp(b / se)
                if t in META or t.startswith('SPLIT'):
                    q = np.where(use, (Wt * (Bt - b[:, None])**2).sum(1), np.nan); df = k - 1; o[f'k_{t}'] = k
                    o[f'Q_{t}'] = q; o[f'nlpQ_{t}'] = -chi2.logsf(q, np.maximum(df, 1)) / np.log(10); o[f'I2_{t}'] = np.where(use, np.clip(1 - df / np.maximum(q, 1e-300), 0, 1) * 100, np.nan)
                    nc = np.array([F[x][3] for x in L], float); m = (ok[:, ix] * nc).sum(1); o[f'ncase_{t}'] = m
                    o[f'af_{t}'] = np.nansum(np.where(ok[:, ix], AF[:, ix], 0) * nc, 1) / np.maximum(m, 1)
        for i, s in enumerate(S):
            for x, y in zip('bsfp', ('beta', 'se', 'af', 'nlp')): o[f'{y}_{s}'] = d[f'{x}{i}'].to_numpy()
        t = {k: pa.array(d[k], type=ty) for k, ty in dict(chr=pa.int32(), pos=pa.int64(), a=pa.string(), b=pa.string(), iref=pa.string(), rsid=pa.string()).items()}
        t.update({k: pa.array(v, type=pa.int8() if k.startswith('k_') else pa.float32(), from_pandas=True) for k, v in o.items()}); return pa.table(t)
    if __name__ == '__main__' and '--summary' not in argv:
        from multiprocessing import Pool
        con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set memory_limit='6GB'; set threads=8"); w = None
        with Pool(4) as p:
            for c, t in enumerate(p.imap(run, range(1, 23)), 1):
                if w is None: w = pq.ParquetWriter(f'{RES}/meta/{name}_wide.parquet', t.schema, compression='zstd')
                w.write_table(t); print(name, c, t.num_rows, flush=True)
        w.close()
    if __name__ == '__main__':
        con = duckdb.connect(); con.execute("set enable_progress_bar=false; set memory_limit='6GB'; set threads=8")
        x = con.execute(f"select * exclude(rn) from (select 1 rn, " + ','.join(f"count(*) filter (isfinite(beta_{t})) n_{t}, median(beta_{t}*beta_{t}/(se_{t}*se_{t})) filter (isfinite(beta_{t}))/0.4549364 lam_{t}, count(*) filter (isfinite(nlp_{t}) and nlp_{t}>7.30103) gws_{t}" for t in sub) + f" from '{RES}/meta/{name}_wide.parquet')").df()
        r = pd.DataFrame([dict(meta=t, cohorts=';'.join(L), cases=sum(F[s][3] for s in L), controls=sum(F[s][4] for s in L), n_variants=x[f'n_{t}'][0], lambda_GC=x[f'lam_{t}'][0], n_gws=x[f'gws_{t}'][0]) for t, L in sub.items()])
        r.to_csv(f'{RES}/meta/{name}_summary.tsv', sep='\t', index=False); print(r.drop(columns='cohorts').to_string())

# ---------- export ----------
# Export summary statistics (effect allele = b, GRCh38): NHL_ALL, NHL_EUR, NHL_EAS, NHL_EUR_noUKB, TNK, NFL.
if STEP == 'export':
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=6; set memory_limit='8GB'")
    for n, f, t in [x for x in [('NHL_ALL', 'NHL_ALL', 'NHL_ALL'), ('NHL_EUR', 'NHL_ALL', 'NHL_EUR'), ('NHL_EAS', 'NHL_ALL', 'NHL_EAS'), ('NHL_EUR_noUKB', 'NHL_ALL', 'EURLOO_NHL_UKB_EUR'), ('TNK', 'TNK', 'TNK'), ('NFL', 'NFL', 'NFL')] if len(argv) < 2 or x[0] in argv[1:]]:
        ex = '' if t.startswith('EURLOO') else f", round(af_{t},5) EAF, round(I2_{t},2) I2, round(Q_{t},4) Q, power(10,-nlpQ_{t}) P_Q, k_{t} n_cohorts, ncase_{t}::INT n_cases"
        con.execute(f"copy (select rsid, chr, pos pos_b38, b effect_allele, a other_allele, nullif(iref,'') indel_ref, round(beta_{t},6) beta, round(se_{t},6) se, power(10,-nlp_{t}) P, round(nlp_{t},4) neglog10P{ex} from '{RES}/meta/{f}_wide.parquet' where isfinite(beta_{t}) order by chr,pos) to '{RES}/meta/{n}.tsv.gz' (format csv, delimiter '\t', header, compression gzip)")
        print(n, con.execute(f"select count(*), median(beta_{t}*beta_{t}/(se_{t}*se_{t}))/0.4549364, count(*) filter (nlp_{t}>7.30103) from '{RES}/meta/{f}_wide.parquet' where isfinite(beta_{t})").fetchone(), flush=True)

# ---------- loci ----------
# Loci for each meta: effects, heterogeneity, per-cohort direction, m-values, leave-out results, novelty.
if STEP == 'loci':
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
    for t in argv[1:]:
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

# ---------- gc_adjust ----------
# Lead-variant sensitivity: cohort SEs inflated by sqrt(max(1, LDSC intercept)) (lambdaGC for AFR), then re-meta. Adds P_GCadj to locus tables.
if STEP == 'gc_adjust':
    def infl(s):
        l = json.load(open(f'{RES}/qc/ldsc_{s}.json')); return max(1, l.get('ldsc_intercept') or json.load(open(f'{RES}/qc/{s}.json'))['lambda_GC_p'])
    for t in ('NHL_ALL', 'NHL_EUR'):
        p = f'{RES}/loci/{t}_loci_w500.tsv'; d = pd.read_csv(p, sep='\t'); S = META[t]; g = np.array([infl(s) for s in S]); print(dict(zip(S, g.round(3))))
        B = d[[f'beta_{s}' for s in S]].to_numpy(); W = 1 / (d[[f'se_{s}' for s in S]].to_numpy()**2 * g); z = np.nansum(W * B, 1) / np.sqrt(np.nansum(W, 1)); d['P_GCadj'] = 2 * norm.sf(abs(z))
        d.to_csv(p, sep='\t', index=False, float_format='%.6g'); print(d.loc[d.P_GCadj > 5e-8, ['locus', 'nearest_gene', 'P', 'P_GCadj', 'known_class']].to_string())

# ---------- metal_check ----------
# IVW implementation vs METAL (chr22, 7 cohorts).
if STEP == 'metal_check':
    con = duckdb.connect(); D = f'{RES}/interim/metal'; S = META['NHL_ALL']
    cmd = ['SCHEME STDERR', 'MARKER id', 'ALLELE b a', 'EFFECT beta', 'STDERR se', 'PVALUE p', 'SEPARATOR TAB']
    for s in S:
        con.execute(f"copy (select chr||':'||pos||':'||a||':'||b||':'||iref id,a,b,beta,se,power(10,-nlp) p from '{RES}/interim/qc/{s}.parquet' where chr=22 and iref='') to '{D}/{s}.txt' (format csv, delimiter '\t', header)"); cmd.append(f'PROCESS {s}.txt')
    open(f'{D}/run.txt', 'w').write('\n'.join(cmd + ['OUTFILE metal_chr22_ .tbl', 'ANALYZE HETEROGENEITY', 'QUIT', '']))
    exe = [x for x in glob.glob(SW + '/METAL/Windows-metal/generic-metal/*') if x.lower().endswith(('metal', 'metal.exe'))][0]; shutil.copy(exe, f'{D}/metal.exe')
    r = subprocess.run([f'{D}/metal.exe', 'run.txt'], cwd=D, capture_output=True, text=True); print(r.stdout[-300:])
    m = pd.read_csv(f'{D}/metal_chr22_1.tbl', sep='\t'); w = con.execute(f"select chr||':'||pos||':'||a||':'||b||':'||iref id,b,beta_NHL_ALL,se_NHL_ALL,Q_NHL_ALL from '{RES}/meta/NHL_ALL_wide.parquet' where chr=22 and iref=''").df().merge(m, left_on='id', right_on='MarkerName')
    # this Windows METAL build prints HetChiSq as '.3f': Q not comparable
    e = np.where(w.Allele1.str.upper() == w.b, w.Effect, -w.Effect); t = dict(n=len(w), max_abs_beta_diff=np.abs(e - w.beta_NHL_ALL).max(), max_abs_se_diff=np.abs(w.StdErr - w.se_NHL_ALL).max(), max_abs_log10P_diff=np.abs(np.log10(w['P-value'].clip(1e-300)) - np.log10((2*norm.sf(np.abs(w.beta_NHL_ALL/w.se_NHL_ALL))))).max()); print(t); pd.DataFrame([t]).to_csv(f'{RES}/qc/metal_check.tsv', sep='\t', index=False)
