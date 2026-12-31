"""external replication of the NHL_ALL leads in PLCO (rules 76-82)."""
import duckdb, subprocess, numpy as np, pandas as pd, os
from scipy.stats import norm, binomtest, chi2
from scipy.optimize import minimize_scalar
from config import *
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
