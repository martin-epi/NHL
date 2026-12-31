"""Quality control and harmonisation to GRCh38 (Methods: data sources, quality control).

usage: python 01_qc_harmonise.py STEP [arguments]
STEP: reference, extract, harmonise
The comment above each step gives its input, output and arguments."""
import sys, json, time
import duckdb, numpy as np, pandas as pd
from scipy.stats import chi2, norm
from config import *
from loci_lib import lift

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('reference', 'extract', 'harmonise'): sys.exit(__doc__)

# ---------- reference ----------
# 1000G phase3 reference (GRCh37 plink panels) -> table keyed on GRCh38 with allele frequency per ancestry.
if STEP == 'reference':
    con = duckdb.connect(); con.execute("set memory_limit='10GB'")
    q = []
    for p in ['EUR', 'EAS', 'AFR']:
        b = con.execute(f"""select column0 chr, column1 rsid, column3 pos, column4 a1, column5 a2 from
        read_csv('{SW}/1kg.v3/{p}.bim', delim='\t', header=false, all_varchar=true)""").fetch_arrow_table()
        f = pd.read_csv(f'{RES}/ref/{p}.frq', sep=r'\s+', usecols=['SNP', 'A1', 'A2', 'MAF'], dtype={'SNP': str, 'A1': str, 'A2': str}, keep_default_na=False)
        assert len(f) == b.num_rows
        d = b.to_pandas(); assert (d.rsid.values == f.SNP.values).all()
        sw = d.a1.values != f.A1.values      # plink re-labels A1 as the minor allele; take the pair as written in .frq
        assert (((d.a1.values == f.A2.values) & (d.a2.values == f.A1.values)) | ~sw).all(); print(p, 'A1/A2 swapped by plink', sw.sum())
        d['a1'], d['a2'] = f.A1.values, f.A2.values; f['MAF'] = pd.to_numeric(f.MAF, errors='coerce')
        d['maf'] = f.MAF.values; con.register('d', d)
        con.execute(f"""create table t{p} as select chr::INT chr, pos::BIGINT pos37, rsid, least(a1,a2) a, greatest(a1,a2) b,
        case when a1>a2 then maf else 1-maf end af from d where try_cast(chr as INT) between 1 and 22
        qualify count(*) over (partition by chr,pos,least(a1,a2),greatest(a1,a2))=1""")
        print(p, con.execute(f'select count(*) from t{p}').fetchone(), flush=True)
    u = con.execute("""select chr,pos37,a,b,any_value(rsid) rsid, max(af) filter (p='EUR') af_EUR, max(af) filter (p='EAS') af_EAS,
   max(af) filter (p='AFR') af_AFR from (select *,'EUR' p from tEUR union all select *,'EAS' from tEAS union all select *,'AFR' from tAFR)
   group by all""").df()
    u['pos'], st = lift(u.chr.values, u.pos37.values)
    u['strand'] = st
    print('total', len(u), 'unlifted', (u.pos < 0).sum(), 'minus strand', (st < 0).sum())
    u = u[u.pos > 0]
    con.register('u', u)
    con.execute(f"""copy (select chr,pos,pos37,rsid, case when strand>0 then a else least(ca,cb) end a, case when strand>0 then b else greatest(ca,cb) end b,
   case when strand>0 or (ca<cb) then af_EUR else 1-af_EUR end af_EUR, case when strand>0 or (ca<cb) then af_EAS else 1-af_EAS end af_EAS,
   case when strand>0 or (ca<cb) then af_AFR else 1-af_AFR end af_AFR
   from (select *, translate(a,'ACGT','TGCA') ca, translate(b,'ACGT','TGCA') cb from u) where strand>0 or (length(a)=1 and length(b)=1)
   qualify count(*) over (partition by chr,pos,
       case when strand>0 then a else least(ca,cb) end, case when strand>0 then b else greatest(ca,cb) end)=1)
   to '{RES}/ref/ref1kg.parquet' (format parquet, compression zstd)""")
    print(con.execute(f"select count(*) from '{RES}/ref/ref1kg.parquet'").fetchone())

# ---------- extract ----------
# Raw file -> normalised full parquet (no filtering). usage: 01_qc_harmonise.py extract KEY
if STEP == 'extract':
    k = argv[1]; path, m, anc, nca, nco, *_ = F[k]; t = time.time()
    con = duckdb.connect(); con.execute("set memory_limit='3GB'; set threads=2; set preserve_insertion_order=false; "
        f"set temp_directory='{RES}/interim/tmp_{k}'")
    D = lambda x: 'NULL::DOUBLE' if x == 'NULL' else f'try_cast({x} as DOUBLE)'
    if m['beta'] == 'MVP':   # OR + 95% CI -> beta, SE
        b = 'case when try_cast(odds_ratio as DOUBLE)>0 then ln(try_cast(odds_ratio as DOUBLE)) end'
        s = 'case when try_cast(ci_lower as DOUBLE)>0 and try_cast(ci_upper as DOUBLE)>0 then (ln(try_cast(ci_upper as DOUBLE))-ln(try_cast(ci_lower as DOUBLE)))/(2*1.96) end'
    else: b, s = D(m['beta']), D(m['se'])
    n = m['nlp']
    nlp = f"case when try_cast({n[2:]} as DOUBLE)>0 then -log10(try_cast({n[2:]} as DOUBLE)) end" if n.startswith('p:') else D(n)
    eaf = D(m['eaf']) if m['eaf'] else f"({nca}*{D(m['afca'])}+{nco}*{D(m['afco'])})/{nca+nco}"
    comp = ", compression='gzip'" if path.endswith('gz') else ''
    out = f'{RES}/interim/raw/{k}.parquet'
    con.execute(f"""copy (select replace(replace({m['chr']},'chr',''),'23','X') as chr, try_cast({m['pos']} as BIGINT) as pos,
 upper({m['ea']}) ea, upper({m['oa']}) oa, {eaf} eaf, {b} beta, {s} se, {nlp} nlp, {D(m['info'])} info,
 {D(m['afca'])} af_case, {D(m['afco'])} af_ctrl, ({m['fail']}) fail, {m['rsid']}::VARCHAR rsid, {D(m['ntot'])} n
 from read_csv('{ROOT}/{path}', delim='{m['delim']}', header=true, all_varchar=true, quote=''{comp}))
 to '{out}' (format parquet, compression zstd)""")
    print(k, con.execute(f"select count(*) from '{out}'").fetchone()[0], round(time.time()-t), 's', flush=True)

# ---------- harmonise ----------
# Normalised parquet -> QC'd GRCh38 parquet + QC row + build evidence. usage: 01_qc_harmonise.py harmonise KEY
if STEP == 'harmonise':
    k = argv[1]; path, m, anc, nca, nco, exp_build, role = F[k]
    con = duckdb.connect(); con.execute('set enable_progress_bar=false'); con.execute(f"set memory_limit='5GB'; set threads=4; set temp_directory='{RES}/interim/tmp_{k}'")
    RAW, REF = f"'{RES}/interim/raw/{k}.parquet'", f"'{RES}/ref/ref1kg.parquet'"
    Q = dict(file=k, path=path, ancestry=anc, role=role, cases=nca, controls=nco)
    one = lambda s: con.execute(s).fetchone()
    Q['n_raw'], Q['n_X_other'], Q['n_fail_flag'], Q['info_min'], Q['info_max'] = one(f"""select count(*), count(*) filter (try_cast(chr as INT) is null or try_cast(chr as INT) not between 1 and 22),
   count(*) filter (fail), min(info), max(info) from {RAW}""")
    # ---- reported sample size vs table
    Q['n_in_file'] = one(f"select max(n) from {RAW}")[0]
    # ---- genome build: allele-matched position hits (common SNVs) under each build, and rsID coordinates where given
    con.execute(f"""create temp table s as select chr::INT chr,pos,least(ea,oa) a,greatest(ea,oa) b, eaf, ea, rsid from {RAW}
   where try_cast(chr as INT) between 1 and 22 and length(ea)=1 and length(oa)=1 and eaf between 0.05 and 0.95 and hash(pos)%10=0""")
    Q['build_test_n'] = one('select count(*) from s')[0]
    for bld, col in ((37, 'pos37'), (38, 'pos')):
        Q[f'match_b{bld}'] = round(one(f"select count(*) from s join {REF} r on s.chr=r.chr and s.pos=r.{col} and s.a=r.a and s.b=r.b")[0] / Q['build_test_n'], 4)
        x = one(f"select count(*), count(*) filter (s.pos=r.{col}) from s join {REF} r on s.rsid=r.rsid and s.chr=r.chr") if m['rsid'] != 'NULL' else (0, 0)
        Q[f'rsid_n'] = x[0]; Q[f'rsid_match_b{bld}'] = round(x[1] / x[0], 4) if x[0] else None
    Q['build'] = 37 if Q['match_b37'] > Q['match_b38'] else 38
    assert max(Q['match_b37'], Q['match_b38']) > .8 and min(Q['match_b37'], Q['match_b38']) < .2, Q
    con.execute(f"""create temp table anchors as select '{k}' file, r.rsid, r.chr, r.pos37, r.pos pos38, count(*) filter (w.pos=r.pos37) hit37, count(*) filter (w.pos=r.pos) hit38,
   max(case when (w.pos=r.pos37 and {Q['build']}=37) or (w.pos=r.pos and {Q['build']}=38) then case when w.ea=r.b then w.eaf else 1-w.eaf end end) af_file, max(r.af_{anc}) af_1kg
   from {REF} r left join {RAW} w on w.chr=r.chr::VARCHAR and (w.pos=r.pos37 or w.pos=r.pos) and least(w.ea,w.oa)=r.a and greatest(w.ea,w.oa)=r.b
   where r.rsid in ('rs1801133','rs429358','rs1800562','rs12203592','rs4988235','rs2476601','rs3184504','rs6025','rs1800795','rs4680','rs7903146','rs1229984') group by all order by 2""")
    con.execute(f"copy anchors to '{RES}/qc/anchor_{k}.tsv' (delimiter '\t', header)")
    # ---- filters, sequential counts
    AUTO = 'try_cast(chr as INT) between 1 and 22'
    VAL = "beta is not null and isfinite(beta) and se>0 and isfinite(se) and abs(beta)<20 and nlp is not null and eaf is not null and ea<>oa and regexp_full_match(ea,'[ACGT]+') and regexp_full_match(oa,'[ACGT]+')"
    MAF = f'least(eaf,1-eaf)>={MAF_MIN}'
    INF = f'(info is null or info>={INFO_MIN})'
    MAC = f'2*{nca}*least(eaf,1-eaf)>={MAC_CASE_MIN}'
    cond = [('auto', AUTO), ('valid', VAL), ('flag', 'not coalesce(fail,false)'), ('maf', MAF), ('info', INF), ('mac', MAC)]
    cum = [' and '.join(c for _, c in cond[:i + 1]) for i in range(len(cond))]
    for (nm, _), v in zip(cond, one('select ' + ','.join(f'count(*) filter ({c})' for c in cum) + f' from {RAW}')): Q[f'n_after_{nm}'] = v
    d = con.execute(f"select chr::INT chr,pos,ea,oa,eaf,beta,se,nlp,info,af_case,af_ctrl,coalesce(n,{nca + nco}) n from {RAW} where {cum[-1]}").df()
    d['pos_raw'] = d.pos
    # TPMI: in rows where SAIGE applied SPA, the file's SE equals |BETA|/z(P) (one-sided quantile) instead of |BETA|/z(P/2); P itself agrees with Tstat/sqrt(var).
    # These SEs are too large; rebuild them from BETA and the (correct) two-sided P.
    Q['se_rebuilt'] = 0
    if k == 'NHL_TPMI_EAS':
        z0 = (d.beta / d.se).abs().values; off = d.nlp.values + (norm.logsf(z0) + np.log(2)) / np.log(10)
        fix = np.abs(off - np.log10(2)) < 2e-3; Q['se_rebuilt'] = int(fix.sum())
        d.loc[fix, 'se'] = d.beta[fix].abs() / norm.isf(10.0**-d.nlp[fix] / 2)
    if Q['build'] == 37:
        p, st = lift(d.chr.values, d.pos.values)
        ind = (d.ea.str.len() > 1) | (d.oa.str.len() > 1)
        bad = (p < 0) | ((st < 0) & ind.values)
        Q['liftover_unmapped'] = int((p < 0).sum()); Q['liftover_minus_indel'] = int(((st < 0) & ind.values).sum()); Q['liftover_minus_snv_flipped'] = int(((st < 0) & ~ind.values).sum())
        t = str.maketrans('ACGT', 'TGCA'); mi = (st < 0) & ~ind.values
        for c in ('ea', 'oa'): d.loc[mi, c] = d.loc[mi, c].str.translate(t)
        d['pos'] = p; d = d[~bad]
    else: Q['liftover_unmapped'] = Q['liftover_minus_indel'] = Q['liftover_minus_snv_flipped'] = 0
    con.register('d', d)
    # indels: A>AT and AT>A at one position are different variants, so the reference allele joins the key (iref; '?' where the file does not give it)
    REFA = "'?'" if m is GC else 'oa'
    # effect allele := b (alphabetically larger); eaf = freq(b)
    con.execute(f"""create temp table h as select chr,pos,least(ea,oa) a,greatest(ea,oa) b, case when ea>oa then eaf else 1-eaf end af, case when ea>oa then beta else -beta end beta,
   se,nlp,info,n,pos_raw, case when length(ea)>1 or length(oa)>1 then {REFA} else '' end iref, case when ea>oa then af_case else 1-af_case end af_case, case when ea>oa then af_ctrl else 1-af_ctrl end af_ctrl,
   (length(ea)=1 and length(oa)=1 and least(ea,oa)||greatest(ea,oa) in ('AT','CG')) pal,
   count(*) over (partition by chr,pos,least(ea,oa),greatest(ea,oa), case when length(ea)>1 or length(oa)>1 then {REFA} else '' end) k from d""")
    Q['n_dup_removed'] = one('select count(*) from h where k>1')[0]
    con.execute(f"create temp table j as select h.*, case when iref<>'' and abs(af-r.af_{anc})>0.2 then null else r.rsid end rsid, case when iref<>'' and abs(af-r.af_{anc})>0.2 then null else r.af_{anc} end raf from h left join {REF} r using (chr,pos,a,b) where k=1")
    Q['n_in_ref'], Q['pal_n'] = one('select count(raf), count(*) filter (pal) from j')
    # strand evidence: unambiguous frequency orientation in palindromic vs non-palindromic SNVs
    Q['pal_opposite_frac'] , Q['nonpal_opposite_frac'] = one("""select avg((abs(af-raf)>abs(1-af-raf))::INT) filter (pal and least(af,1-af)<.4), avg((abs(af-raf)>abs(1-af-raf))::INT) filter (not pal and least(af,1-af)<.4) from j where raf is not null""")
    Q['af_corr'], Q['af_mad'], Q['n_afdiff_gt0.2'] = one('select corr(af,raf), avg(abs(af-raf)), count(*) filter (abs(af-raf)>0.2) from j where raf is not null')
    PAL = "pal and case when raf is null then least(af,1-af)>0.4 else abs(af-raf)>0.2 or abs(af-raf)>abs(1-af-raf) end"
    Q['pal_removed_noref'], Q['pal_removed_ref'] = one(f'select count(*) filter ({PAL} and raf is null), count(*) filter ({PAL} and raf is not null) from j')
    OUT = f"'{RES}/interim/qc/{k}.parquet'"
    con.execute(f"copy (select chr,pos,a,b,iref,af,beta,se,nlp,info,n,af_case,af_ctrl,rsid,raf,pal,pos_raw from j where not ({PAL}) order by chr,pos) to {OUT} (format parquet, compression zstd)")
    r = con.execute(f'select beta,se,nlp from {OUT}').df(); Q['n_final'] = len(r)
    z = (r.beta / r.se).abs().values; nz = -(norm.logsf(z) + np.log(2)) / np.log(10)
    Q['lambda_GC_z'] = np.median(z**2) / chi2.ppf(.5, 1); Q['lambda_GC_p'] = np.median(chi2.isf(10.0**-np.minimum(r.nlp, 300), 1)) / chi2.ppf(.5, 1)
    ne = 4 / (1/nca + 1/nco); Q['lambda1000'] = 1 + (Q['lambda_GC_p'] - 1) * (1/nca + 1/nco) / (2/1000)
    Q['p_vs_z_corr'] = np.corrcoef(nz, r.nlp)[0, 1]; Q['p_vs_z_n_absdiff_gt0.3_log10'] = int((np.abs(nz - r.nlp) > .3).sum()); Q['p_vs_z_max_absdiff'] = float(np.abs(nz - r.nlp).max())
    Q['n_gws'] = int((r.nlp > -np.log10(5e-8)).sum()); Q['min_p_log10'] = float(r.nlp.max()); Q['median_se_x_sqrt'] = None
    json.dump(Q, open(f'{RES}/qc/{k}.json', 'w'), indent=1, default=float); print(k, 'done', Q['n_raw'], Q['n_final'], Q['build'], round(Q['lambda_GC_p'], 3), flush=True)
