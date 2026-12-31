"""PLCO j_cll (European, both sexes) -> QC'd GRCh38 parquet, effect allele = b. Read-only on the download. Output cll_plus_plco/plco_cll_qc.parquet + plco_cll_qc.json"""
import sys, json, duckdb, numpy as np
sys.path.insert(0, '/path/to/project/results/code')
from config import *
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
from scipy.stats import norm
d = con.execute(f"select beta/se z,p from {F_} where p>0").df(); nz = -(norm.logsf(d.z.abs())+np.log(2))/np.log(10); Q['p_vs_z_corr'] = float(np.corrcoef(nz, -np.log10(d.p))[0,1]); Q['p_vs_z_n_absdiff_gt0.3_log10'] = int((abs(nz+np.log10(d.p))>.3).sum())
Q['lambda_from_p'] = float(norm.isf(d.p.median()/2)**2/.4549364)
from scipy.stats import norm as _n; Q['lambda_from_p_site_def'] = float(_n.isf(Q['lambda_from_p_site_def']/2)**2/.4549364)
json.dump(Q, open(f'{O}/plco_cll_qc.json','w'), indent=1, default=float); print(json.dumps(Q, indent=1, default=float))
