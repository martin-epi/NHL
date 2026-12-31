"""fixed-effect IVW meta of GCST90624738 (QC'd) + PLCO CLL; scale, direction and overlap checks. New files only, in cll_plus_plco/."""
import sys, json, duckdb, numpy as np, pandas as pd
from scipy.stats import norm, chi2
from config import *
O = f'{RES}/cll_plus_plco'; con = duckdb.connect(); con.execute(f"set threads=6; set memory_limit='8GB'; set enable_progress_bar=false; set temp_directory='{O}/tmp'")
one = lambda s: con.execute(s).fetchone(); Q = {}
# existing file: indel keys that occur once only per chr,pos,a,b (iref is '?' there, so key is already unique)
d = con.execute(f"""select c.chr,c.pos,c.a,c.b,c.rsid,c.pal,c.iref<>'' indel,c.af::double af0,c.beta::double b0,c.se::double s0,c.nlp::double n0, p.af afp,p.beta bp,p.se sp,p.p pp,p.phet phet_plco,p.n n_plco,p.low_mac
 from '{RES}/interim/qc/CLL_PUB.parquet' c left join '{O}/plco_cll_qc.parquet' p on p.chr=c.chr and p.pos=c.pos and p.a=c.a and p.b=c.b and p.indel=(c.iref<>'') order by c.chr,c.pos,c.a,c.b""").df()
Q['n_existing'] = len(d); Q['key_unique'] = bool(not d.duplicated(['chr','pos','a','b']).any()); m = d.bp.notna()
bad = m & ((d.af0 - d.afp).abs() > .2); Q['n_matched_before_af_check'] = int(m.sum()); Q['n_matched_afdiff_gt0.2_dropped_from_PLCO'] = int(bad.sum()); Q['of_which_indel'] = int((bad & d.indel).sum())
d.loc[bad, ['bp','sp','pp','afp','phet_plco','n_plco']] = np.nan; m = d.bp.notna(); d['low_mac'] = d.low_mac.fillna(False).astype(bool) & m
w0, wp = 1/d.s0**2, np.where(m, 1/d.sp**2, 0); sw = w0 + wp; d['beta'] = (w0*d.b0 + wp*d.bp.fillna(0))/sw; d['se'] = sw**-.5
lp = lambda z: -(norm.logsf(np.abs(z)) + np.log(2))/np.log(10); d['nlp'] = np.where(m, lp(d.beta/d.se), d.n0)   # PUB_only rows keep the published P
q = np.where(m, w0*(d.b0-d.beta)**2 + wp*(d.bp.fillna(0)-d.beta)**2, np.nan); d['Q'] = q; d['P_het'] = chi2.sf(q, 1); d['I2'] = np.clip(1-1/np.maximum(q, 1e-300), 0, 1)*100; d.loc[~m, 'I2'] = np.nan
d['source'] = np.where(m, 'both', 'PUB_only'); d['ncase'] = np.where(m, 4863, 4442); d['ncontrol'] = np.where(m, 1104335+65142, 1104335); lam = lambda z: float(np.median(z**2)/chi2.ppf(.5, 1))
z0, zp, z = d.b0/d.s0, d.bp/d.sp, d.beta/d.se
Q.update(n_both=int(m.sum()), n_PUB_only=int((~m).sum()), n_PLCO_only=one(f"select count(*) from '{O}/plco_cll_qc.parquet' p anti join '{RES}/interim/qc/CLL_PUB.parquet' c on p.chr=c.chr and p.pos=c.pos and p.a=c.a and p.b=c.b")[0], n_both_low_mac=int(d.low_mac.sum()),
 lambda_before_all=lam(z0), lambda_after_all=lam(z), lambda_before_shared=lam(z0[m]), lambda_after_shared=lam(z[m]), lambda_plco_shared=lam(zp[m]), n_gws_before=int((d.n0>-np.log10(5e-8)).sum()), n_gws_after=int((d.nlp>-np.log10(5e-8)).sum()), n_gws_PUB_only=int(((d.nlp>-np.log10(5e-8))&~m).sum()))
ne = lambda a, b: 4/(1/a+1/b); N0, Np = ne(4442, 1104335), ne(421, 65142); Q.update(neff_before=N0, neff_plco=Np, neff_after_sum=N0+Np, neff_after_pooled_formula=ne(4863, 1169477))
l1000 = lambda l, a, b: 1+(l-1)*(1/a+1/b)/(2/1000); Q['lambda1000_before'] = l1000(Q['lambda_before_all'], 4442, 1104335); Q['lambda1000_after'] = l1000(Q['lambda_after_all'], 4863, 1169477)
# ---- scale: SE against logistic theory; slope of PLCO on existing effects at GWS variants; allele direction
c = m & d.af0.between(.05, .95) & ~d.indel; h = np.sqrt(2*d.af0*(1-d.af0))
Q['se_ratio_to_theory_existing'] = float(np.median(d.s0[c]*h[c])/(2/np.sqrt(N0))); Q['se_ratio_to_theory_plco'] = float(np.median(d.sp[c]*h[c])/(2/np.sqrt(Np)))
g = m & (d.n0 > -np.log10(5e-8)) & ~((d.chr==6)&d.pos.between(25e6,34e6))
for nm, k in (('all', g), ('palindromic', g&d.pal), ('nonpalindromic_snv', g&~d.pal&~d.indel), ('indel', g&d.indel)): Q[f'gws_same_direction_{nm}'] = [float((np.sign(d.b0[k])==np.sign(d.bp[k])).mean()), int(k.sum())]
Q['z_corr_all'] = float(np.corrcoef(z0[m], zp[m])[0,1])
# ---- sample overlap: null (|z|<2 in both) correlation is truncated, so also use LDSC-type thinning: one HapMap3 SNP per 50 kb with |z0|<2
con.register('dd', d.loc[m & d.rsid.notna(), ['chr','pos','rsid','b0','s0','bp','sp']]); t = con.execute(f"select * from dd semi join (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) h on dd.rsid=h.SNP order by chr,pos").df()
t = t[~((t.chr==6)&t.pos.between(25e6,34e6))]; t['bin'] = t.chr*10000 + t.pos//50000; t = t.drop_duplicates('bin'); a, b = t.b0/t.s0, t.bp/t.sp; k = (a.abs()<2)&(b.abs()<2)
Q['overlap_z_corr_thinned'] = [float(np.corrcoef(a, b)[0,1]), 1/np.sqrt(len(t)), len(t)]; Q['overlap_z_corr_thinned_null'] = [float(np.corrcoef(a[k], b[k])[0,1]), 1/np.sqrt(k.sum()), int(k.sum())]
Q['overlap_implied_shared_cases_if_all_cases'] = float(max(Q['overlap_z_corr_thinned_null'][0], 0)*np.sqrt(4442*421))
d = d.rename(columns=dict(b0='beta_existing', s0='se_existing', n0='nlp_existing', af0='af_existing', bp='beta_plco', sp='se_plco', pp='P_plco', afp='af_1000G_plco_file')).drop(columns=['pal'])
con.register('out', d); con.execute(f"copy (select * from out order by chr,pos,a,b) to '{O}/cll_meta_wide.parquet' (compression zstd)")
con.execute(f"copy (select chr chromosome,pos base_pair_location,b effect_allele,a other_allele,round(beta,6) beta,round(se,6) standard_error,round(af_existing,4) effect_allele_frequency,case when nlp<300 then printf('%.4e',10.0**(-nlp)) else '0' end p_value,round(nlp,4) neg_log10_p,rsid,source,round(I2,1) I2,round(P_het,5) P_het,ncase,ncontrol,low_mac plco_case_mac_lt20 from out order by chr,pos,a,b) to '{O}/cll_plus_plco.GRCh38.tsv.gz' (format csv, delimiter '\t', header, compression gzip)")
json.dump(Q, open(f'{O}/meta_check.json','w'), indent=1, default=float); print(json.dumps(Q, indent=1, default=float))
