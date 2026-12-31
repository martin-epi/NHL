"""Subtype summary statistics (CLL with PLCO added; FL from FinnGen and Pan-UKB) and cross-subtype input.

usage: python 04_subtypes.py STEP [arguments]
STEP: plco_cll_qc, cll_meta, fl_meta, asset_input, drivers
The comment above each step gives its input, output and arguments."""
import sys, os, json
import duckdb, numpy as np, pandas as pd
from scipy.stats import chi2, norm, norm as _n
from config import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('plco_cll_qc', 'cll_meta', 'fl_meta', 'asset_input', 'drivers'): sys.exit(__doc__)

# ---------- plco_cll_qc ----------
# PLCO j_cll (European, both sexes) -> QC'd GRCh38 parquet, effect allele = b. Read-only on the download. Output cll_plus_plco/plco_cll_qc.parquet + plco_cll_qc.json
if STEP == 'plco_cll_qc':
    O = f'{RES}/cll_plus_plco'; con = duckdb.connect(); con.execute(f"set threads=6; set memory_limit='7GB'; set preserve_insertion_order=false; set enable_progress_bar=false; set temp_directory='{O}/tmp'")
    one = lambda s: con.execute(s).fetchone(); Q = {}
    con.execute(f"""create table r as select CHR c, try_cast(CHR as int) chr, try_cast(POS as bigint) pos, SNP snp, upper(Tested_Allele) ea, upper(Other_Allele) oa, try_cast(FREQ_European as double) f, try_cast(BETA_European_all as double) beta, try_cast(SE_European_all as double) se, try_cast(P_European_all as double) p, try_cast(N_European_all as int) n, try_cast(PHet_European_all as double) phet
 from read_csv('{ROOT}/external/PLCO/j_cll.tsv.gz', delim='\t', header=true, all_varchar=true, quote='')""")
    C = [('European_beta', 'beta is not null'), ('auto', 'chr between 1 and 22'), ('valid', "isfinite(beta) and isfinite(se) and se>0 and abs(beta)<20 and p is not null and f is not null and ea<>oa and regexp_full_match(ea,'[ACGT]+') and regexp_full_match(oa,'[ACGT]+')"), ('maf_gt_0.01', 'least(f,1-f)>0.01')]
    Q['n_rows'] = one('select count(*) from r')[0]
    for i in range(len(C)): Q['n_after_' + C[i][0]] = one('select count(*) from r where ' + ' and '.join(x[1] for x in C[:i+1]))[0]
    W = ' and '.join(x[1] for x in C)
    Q['N_min_med_max'] = one(f'select min(n),median(n),max(n) from r where {W}'); Q['lambda_before_maf'] = one("select median((beta/se)^2)/.4549364 from r where beta is not null and se>0 and chr between 1 and 22")[0]
    Q['lambda_from_p_site_def'] = one("select median(p) from r where beta is not null")[0]
    con.execute(f"""create table h as select chr,pos,least(ea,oa) a,greatest(ea,oa) b, case when ea>oa then f else 1-f end af, case when ea>oa then beta else -beta end beta, se,p,n,phet,snp, (length(ea)>1 or length(oa)>1) indel, least(ea,oa)||greatest(ea,oa) in ('AT','CG') pal, count(*) over (partition by chr,pos,least(ea,oa),greatest(ea,oa)) k from r where {W}""")
    Q['n_dup_key_removed'] = one('select count(*) from h where k>1')[0]
    REF = f"'{RES}/ref/ref1kg.parquet'"
    for bl, col in (('b38', 'pos'), ('b37', 'pos37')): Q['match_' + bl] = one(f"select avg((r.a is not null)::int) from (select * from h where not indel and hash(pos)%10=0 and least(af,1-af)>.05) h left join {REF} r on r.chr=h.chr and r.{col}=h.pos and r.a=h.a and r.b=h.b")[0]
    con.execute(f"create table j as select h.*, r.rsid, r.af_EUR raf from h left join {REF} r using (chr,pos,a,b) where k=1")
    Q['rsid_agree_frac'] = one("select avg((snp=rsid)::int) from j where snp like 'rs%' and rsid like 'rs%' and not indel")[0]
    Q['af_corr_1kg'], Q['n_afdiff_gt0.2'] = one('select corr(af,raf), count(*) filter (abs(af-raf)>.2) from j where not indel')
    PAL = "pal and case when raf is null then least(af,1-af)>0.4 else abs(af-raf)>0.2 or abs(af-raf)>abs(1-af-raf) end"
    Q['pal_n'], Q['pal_removed'] = one(f'select count(*) filter (pal), count(*) filter ({PAL}) from j')
    con.execute(f"copy (select chr,pos,a,b,af,beta,se,p,n,phet,snp,indel,pal,rsid,raf, 2*421*least(af,1-af)<20 low_mac from j where not ({PAL}) order by chr,pos) to '{O}/plco_cll_qc.parquet' (compression zstd)")
    F_ = f"'{O}/plco_cll_qc.parquet'"
    Q['n_final'], Q['n_indel'], Q['n_low_case_mac_lt20'], Q['lambda_GC'], Q['lambda_GC_maf5'], Q['n_gws'] = one(f"select count(*), count(*) filter (indel), count(*) filter (low_mac), median((beta/se)^2)/.4549364, median((beta/se)^2) filter (least(af,1-af)>.05)/.4549364, count(*) filter (p<5e-8) from {F_}")
    Q['se_sqrt2pq_median'] = one(f"select median(se*sqrt(2*af*(1-af))) from {F_} where af between .05 and .95")[0]; Q['se_sqrt2pq_theory_logOR'] = 2/np.sqrt(4/(1/421+1/65142))
    d = con.execute(f"select beta/se z,p from {F_} where p>0").df(); nz = -(norm.logsf(d.z.abs())+np.log(2))/np.log(10); Q['p_vs_z_corr'] = float(np.corrcoef(nz, -np.log10(d.p))[0,1]); Q['p_vs_z_n_absdiff_gt0.3_log10'] = int((abs(nz+np.log10(d.p))>.3).sum())
    Q['lambda_from_p'] = float(norm.isf(d.p.median()/2)**2/.4549364)
    Q['lambda_from_p_site_def'] = float(_n.isf(Q['lambda_from_p_site_def']/2)**2/.4549364)
    json.dump(Q, open(f'{O}/plco_cll_qc.json','w'), indent=1, default=float); print(json.dumps(Q, indent=1, default=float))

# ---------- cll_meta ----------
# fixed-effect IVW meta of GCST90624738 (QC'd) + PLCO CLL; scale, direction and overlap checks. New files only, in cll_plus_plco/.
if STEP == 'cll_meta':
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
    # ---- same table in the input format described in the README -> interim/qc/CLL_META.parquet
    con.execute(f"copy (select m.chr,m.pos,m.a,m.b,o.iref,o.af,m.beta,m.se,m.nlp,null::double info,(case when m.source='both' then 1174340 else 1108777 end)::double n,null::double af_case,null::double af_ctrl,o.rsid,o.raf,o.pal,o.pos_raw from '{O}/cll_meta_wide.parquet' m join '{RES}/interim/qc/CLL_PUB.parquet' o on o.chr=m.chr and o.pos=m.pos and o.a=m.a and o.b=m.b and (o.iref<>'')=m.indel order by m.chr,m.pos,m.a,m.b) to '{RES}/interim/qc/CLL_META.parquet' (compression zstd)")

# ---------- fl_meta ----------
# fixed-effect IVW meta of FinnGen R12 FL + Pan-UKB phecode 202.21 (EUR), variants present in both. Needs the harmonised files FL_FINNGEN_R12.parquet and FL_PANUKB.parquet in interim/qc.
# Output interim/qc/FL_META.parquet (input format described in the README), fl_meta/FL.GRCh38.tsv.gz, fl_meta/meta_check.json
if STEP == 'fl_meta':
    O = f'{RES}/fl_meta'; os.makedirs(O, exist_ok=True); con = duckdb.connect(); con.execute(f"set threads=6; set memory_limit='9GB'; set enable_progress_bar=false; set temp_directory='{O}/tmp'; set preserve_insertion_order=false"); Q = {}
    con.execute(f"create table n as select chr,pos,a,b,iref,coalesce(f.rsid,u.rsid) rsid,f.af::double af_f,f.beta::double b_f,f.se::double s_f,f.nlp::double n_f,u.af::double af_u,u.beta::double b_u,u.se::double s_u,u.nlp::double n_u from '{RES}/interim/qc/FL_FINNGEN_R12.parquet' f join '{RES}/interim/qc/FL_PANUKB.parquet' u using (chr,pos,a,b,iref) where f.beta is not null and u.beta is not null")
    d = con.execute("select *, (b_f/s_f^2+b_u/s_u^2)/(1/s_f^2+1/s_u^2) beta, 1/sqrt(1/s_f^2+1/s_u^2) se, (1435*af_f+536*af_u)/1971 af from n").df(); zz = d.beta/d.se; d['nlp'] = -(norm.logsf(zz.abs())+np.log(2))/np.log(10)
    q = (d.b_f-d.b_u)**2/(d.s_f**2+d.s_u**2); d['P_het'] = 2*norm.sf(np.sqrt(q)); d['I2'] = np.clip(1-1/q, 0, 1)*100; con.register('d', d)
    con.execute(f"copy (select chr chromosome,pos base_pair_location,b effect_allele,a other_allele,round(beta,6) beta,round(se,6) standard_error,round(af,4) effect_allele_frequency,case when nlp<300 then printf('%.4e',10.0**(-nlp)) else '0' end p_value,round(nlp,4) neg_log10_p,rsid,round(I2,1) I2,round(P_het,5) P_het,1971 ncase,793589 ncontrol from d order by chr,pos,a,b) to '{O}/FL.GRCh38.tsv.gz' (format csv, delimiter '\t', header, compression gzip)")
    con.execute(f"copy (select chr,pos,a,b,iref,af,beta,se,nlp,null::double info,795560::double n,null::double af_case,null::double af_ctrl,rsid,null::double raf,((a||b) in ('AT','TA','CG','GC')) pal,null::bigint pos_raw from d order by chr,pos,a,b) to '{RES}/interim/qc/FL_META.parquet' (compression zstd)")
    G = -np.log10(5e-8); lam = lambda b, s: float(np.nanmedian((b/s)**2)/.4549364); M = (d.chr==6)&d.pos.between(25e6,34e6); ne = lambda a, b: 4/(1/a+1/b)
    Q.update(n=len(d), neff=ne(1435, 378749)+ne(536, 414840), lambda_finngen=lam(d.b_f, d.s_f), lambda_panukb=lam(d.b_u, d.s_u), lambda_meta=lam(d.beta, d.se), n_gws=int((d.nlp>G).sum()))
    for nm, k in (('finngen_gws_noMHC', ~M&(d.n_f>G)), ('finngen_gws_MHC', M&(d.n_f>G)), ('finngen_P<1e-5_noMHC', ~M&(d.n_f>5))): Q['panukb_vs_'+nm] = dict(n=int(k.sum()), same_dir=float((np.sign(d.b_u[k])==np.sign(d.b_f[k])).mean()), slope=float((d.b_u[k]*d.b_f[k]/d.s_u[k]**2).sum()/(d.b_f[k]**2/d.s_u[k]**2).sum()))
    json.dump(Q, open(f'{O}/meta_check.json','w'), indent=1, default=float); print(json.dumps(Q, indent=1, default=float))

# ---------- asset_input ----------
# Harmonised 7-subtype matrix -> LDSC input files; NHL lead lookup for the locus-level ASSET analysis (which subtypes drive each NHL locus; no genome-wide ASSET scan).
# usage: 04_subtypes.py asset_input sumstats | loci
if STEP == 'asset_input':
    TR = {'FL': ['FL_META'], 'DLBCL': ['DLBCL_PUB'], 'CLL': ['CLL_META'], 'MZL': ['MZL_PUB'], 'LPLWM': ['LPLWM_PUB'], 'MCL': ['MCL_FINNGEN'], 'TNK': ['TNK_FINNGEN', 'TNK_UKB']}
    T = list(TR); con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute("set threads=8; set memory_limit='10GB'")
    u = ' union all '.join(f"select chr,pos,a,b,rsid,af,beta,se,'{t}' t from '{RES}/interim/qc/{f}.parquet' where iref=''" for t, l in TR.items() for f in l)
    W = f"{RES}/interim/subtypes_wide.parquet"
    if argv[1] == 'sumstats':
        import pyarrow.parquet as pq
        w = None
        for c in range(1, 23):      # per chromosome: small hash tables, no spilling
            x = con.execute(f"select chr,pos,a,b,any_value(rsid) rsid, avg(af)::FLOAT af," + ','.join(f"(sum(beta/(se*se)) filter (t='{t}')/sum(1/(se*se)) filter (t='{t}'))::FLOAT beta_{t}, (1/sqrt(sum(1/(se*se)) filter (t='{t}')))::FLOAT se_{t}" for t in T) + f" from ({u}) where chr={c} group by chr,pos,a,b order by pos").to_arrow_table()
            w = w or pq.ParquetWriter(W, x.schema, compression='zstd'); w.write_table(x); print(c, x.num_rows, flush=True)
        w.close()
        ti = pd.DataFrame([dict(trait=t, ncase=sum(F[f][3] for f in l), ncntl=sum(F[f][4] for f in l), neff=sum(NEFF_SUB.get(f) or 4/(1/F[f][3]+1/F[f][4]) for f in l)) for t, l in TR.items()]); ti.to_csv(f'{RES}/asset/traits.tsv', sep='\t', index=False); print(ti)
        for r in ti.itertuples():
            con.execute(f"copy (select rsid SNP, b A1, a A2, beta_{r.trait}/se_{r.trait} Z, {r.neff} N from '{W}' w semi join (select SNP from read_csv('{SW}/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist')) h on w.rsid=h.SNP where beta_{r.trait} is not null and not (chr=6 and pos between 25000000 and 34000000)) to '{RES}/interim/asset/{r.trait}.sumstats.gz' (format csv, delimiter '\t', header, compression gzip)")
        print(con.execute(f"select count(*)," + ','.join(f'count(beta_{t}) {t}' for t in T) + f" from '{W}'").df())
    else:   # loci: NHL lead variants (NHL_ALL + NHL_EUR), or the best r2>=0.8 EUR proxy when the lead is absent from the subtype matrix
        from loci_lib import *
        L = pd.concat([pd.read_csv(f'{RES}/loci/{t}_loci_w500.tsv', sep='\t').assign(src=t) for t in ('NHL_ALL', 'NHL_EUR')]); out = []
        for r in L.drop_duplicates('locus').itertuples():
            d = con.execute(f"select * from '{W}' where chr={r.chr} and pos between {r.pos38}-500000 and {r.pos38}+500000").df(); d['n'] = d[[f'beta_{t}' for t in T]].notna().sum(axis=1)
            a, b = sorted((r.effect_allele, r.other_allele)); x = d[(d.pos == r.pos38) & (d.a == a) & (d.b == b)]; how = 'lead'
            if x.empty or x.n.iloc[0] < 6:
                pr = None
                if isinstance(r.rsid, str):
                    subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', 'in-phase', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--out', f'{TMP}/as_{r.chr}_{r.pos38}'], stdout=subprocess.DEVNULL)
                    try:
                        ld = pd.read_csv(f'{TMP}/as_{r.chr}_{r.pos38}.ld', sep=r'\s+'); m = d.merge(ld[['SNP_B', 'R2']], left_on='rsid', right_on='SNP_B').sort_values(['n', 'R2'], ascending=False); pr = m[m.SNP_B != r.rsid]
                    except FileNotFoundError: pass
                if pr is not None and len(pr) and (x.empty or pr.n.iloc[0] > x.n.iloc[0]): x = pr; how = f'proxy {pr.rsid.iloc[0]} r2={pr.R2.iloc[0]:.2f}'
            if x.empty: print('no subtype data', r.locus, r.rsid); continue
            x = x.iloc[[0]].copy(); x.insert(0, 'id', r.locus); x['used'] = how; x['nearest_gene'] = r.nearest_gene; x['src'] = r.src; out.append(x)
        o = pd.concat(out); o.to_csv(f'{RES}/interim/asset_input.tsv.gz', sep='\t', index=False); print(o[['id', 'rsid', 'used', 'nearest_gene', 'n']].to_string())

# ---------- drivers ----------
# Merge ASSET subsets with per-subtype effects at NHL loci -> which subtypes drive each locus. asset/nhl_locus_drivers.tsv
if STEP == 'drivers':
    T = ['FL', 'DLBCL', 'CLL', 'MZL', 'LPLWM', 'MCL', 'TNK']
    a = pd.read_csv(f'{RES}/interim/asset_input.tsv.gz', sep='\t'); r = pd.read_csv(f'{RES}/asset/asset_loci_01.tsv', sep='\t'); d = a.merge(r, on='id'); thr = .05 / len(T)
    B = d[[f'beta_{t}' for t in T]].to_numpy(); S = d[[f'se_{t}' for t in T]].to_numpy(); P = 2 * norm.sf(abs(B / S))
    for i, t in enumerate(T): d[f'P_{t}'] = P[:, i]; d[f'OR_{t}'] = np.exp(B[:, i])
    d['gws_subtypes'] = [';'.join(t for t, p in zip(T, x) if p < 5e-8) for x in P]; d['nominal_bonf_subtypes'] = [';'.join(t for t, p in zip(T, x) if p < thr) for x in P]
    n = [len(x.split(';')) if x else 0 for x in d.nominal_bonf_subtypes]
    W = 1 / S**2; m = np.nansum(W * B, 1) / np.nansum(W, 1); Q = np.nansum(W * (B - m[:, None])**2, 1); d['P_het_subtypes'] = chi2.sf(Q, np.isfinite(B).sum(1) - 1)
    d['class'] = np.select([np.array(n) == 0, np.array(n) == 1], ['no subtype resolved', 'one subtype'], 'shared by >=2 subtypes')
    d.drop(columns=[c for c in d if c.startswith(('beta_', 'se_')) and c != 'beta_1sided']).to_csv(f'{RES}/asset/nhl_locus_drivers.tsv', sep='\t', index=False, float_format='%.4g')
    print(d[d.src == 'NHL_ALL'][['id', 'nearest_gene', 'nominal_bonf_subtypes', 'gws_subtypes', 'P_1sided', 'traits_1sided', 'P_2sided', 'traits_pos', 'traits_neg', 'P_het_subtypes', 'class']].to_string(index=False, float_format=lambda v: f'{v:.2g}')); print(d[d.src == 'NHL_ALL']['class'].value_counts())
