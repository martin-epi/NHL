"""Fine-mapping input and tables, SuSiEx, regulatory overlap and variant annotation.

usage: python 05_finemap_annotation.py STEP [arguments]
STEP: finemap_input, susiex, regulatory, atac_peaks, annotate_credible, finalise, variant_set, variant_api, variant_api_retry, variant_api_norsid,
      variant_table
The comment above each step gives its input, output and arguments."""
import sys, os, re, glob, gzip, json, time, subprocess, urllib.request, urllib.parse
import duckdb, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
from config import *
from loci_lib import lift

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('finemap_input', 'susiex', 'regulatory', 'atac_peaks', 'annotate_credible', 'finalise', 'variant_set', 'variant_api', 'variant_api_retry', 'variant_api_norsid', 'variant_table'): sys.exit(__doc__)

# ---------- finemap_input ----------
# Fine-mapping input: per-locus statistics (NHL_EUR, NHL_EAS, NHL_ALL, per-variant effective N) and LD panels (1000G EUR hg38 n=489 SNVs; 1kg.v3 EUR/EAS for SuSiEx).
if STEP == 'finemap_input':
    O = f'{RES}/interim/finemap'; con = duckdb.connect(); con.execute('set threads=5'); con.execute('set enable_progress_bar=false'); W = f"{RES}/meta/NHL_ALL_wide.parquet"
    e, a = (pd.read_csv(f'{RES}/loci/{m}_loci_w500.tsv', sep='\t') for m in ('NHL_EUR', 'NHL_ALL')); e, a = e[e.region != 'MHC'], a[a.region != 'MHC']
    s = a[[not ((e.chr == r.chr) & (e.region_start < r.region_end) & (e.region_end > r.region_start)).any() for r in a.itertuples()]]
    L = pd.concat([e.assign(set='primary'), s.assign(set='secondary')])[['set', 'chr', 'pos38', 'rsid', 'nearest_gene', 'P', 'I2', 'region_start', 'region_end', 'other_index']].copy()
    L['gene'] = L.nearest_gene.str.split(' ').str[0].replace({'MEF2BNB-MEF2B': 'MEF2B', 'ACTA2': 'FAS'}); L['locus'] = L.gene + '_' + L.rsid; L['region_start'] = L.region_start.clip(1); L.to_csv(f'{O}/loci.tsv', sep='\t', index=False); print(L.set.value_counts().to_dict())
    C = META['NHL_ALL']; ne = {c: 4 / (1 / F[c][3] + 1 / F[c][4]) for c in C}; col = lambda m: ','.join(f'{x}_{m}' for x in ('beta', 'se', 'nlp', 'af', 'I2'))
    con.register('L', L[['locus', 'chr', 'region_start', 'region_end']]); nf = lambda S: '+'.join(f"(case when isfinite(beta_{c}) then {ne[c]} else 0 end)" for c in S)
    d = con.execute(f"select L.locus,w.chr,pos,a,b,rsid,iref,{col('NHL_EUR')},{col('NHL_EAS')},{col('NHL_ALL')},{nf(META['NHL_EUR'])} neff_EUR,{nf(META['NHL_EAS'])} neff_EAS,{nf(C)} neff_ALL from '{W}' w join L on w.chr=L.chr and w.pos between L.region_start and L.region_end").df(); d.to_parquet(f'{O}/stats.parquet'); print(d.groupby('locus').size().describe())
    rg = L.assign(n=L.locus)[['chr', 'region_start', 'region_end', 'n']]; rg.to_csv(f'{O}/ranges.txt', sep='\t', index=False, header=False)
    subprocess.run([PLINK, '--bfile', f'{SW}/1000G_hg38/1KG.EUR.hg38', '--extract', 'range', f'{O}/ranges.txt', '--maf', '0.002', '--make-bed', '--memory', '6000', '--threads', '3', '--out', f'{O}/eur38'], stdout=subprocess.DEVNULL)
    m = con.execute(f"select r.chr,r.pos,r.pos37,r.rsid,r.a,r.b from '{RES}/ref/ref1kg.parquet' r join L on r.chr=L.chr and r.pos between L.region_start and L.region_end where rsid like 'rs%'").df().drop_duplicates('rsid', keep=False); m.to_parquet(f'{O}/map.parquet'); m.rsid.to_csv(f'{O}/rs.txt', index=False, header=False)
    for p in ('EUR', 'EAS'):
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/{p}', '--extract', f'{O}/rs.txt', '--make-bed', '--memory', '6000', '--threads', '3', '--out', f'{O}/v3_{p}'], stdout=subprocess.DEVNULL)
        b = pd.read_csv(f'{O}/v3_{p}.bim', sep='\t', header=None); print(p, 'panel variants', len(b), 'dup ids', b[1].duplicated().sum())
    print(len(pd.read_csv(f'{O}/eur38.bim', sep='\t', header=None)))

# ---------- susiex ----------
# Cross-ancestry fine-mapping (SuSiEx static binary in WSL): NHL_EUR + NHL_EAS, primary loci with EAS lead (or r2>=0.8 proxy) P<0.05 and same direction. Compared with an EUR-only run on the same variants.
if STEP == 'susiex':
    O = f'{RES}/interim/finemap'; X = f'{O}/susiex'; os.makedirs(X, exist_ok=True); wp = lambda p: p; B = '/path/to/software/SuSiEx/bin_static/SuSiEx'; PL = '/path/to/software/plink_linux_x86_64_20230116/plink'
    D = pd.read_parquet(f'{O}/stats.parquet'); L = pd.read_csv(f'{O}/loci.tsv', sep='\t'); V = pd.concat(pd.read_csv(f, sep='\t') for f in glob.glob(f'{O}/variants_*.tsv.gz')); M = pd.read_parquet(f'{O}/map.parquet')
    for p in ('EUR', 'EAS'):      # panel positions are GRCh37 -> replaced by GRCh38 through rsID; SNP id = rsID
        b = pd.read_csv(f'{O}/v3_{p}.bim', sep='\t', header=None).merge(M[['rsid', 'pos']], left_on=1, right_on='rsid', how='left'); assert b.pos.notna().all(); b[3] = b.pos.astype(int); b[[0, 1, 2, 3, 4, 5]].to_csv(f'{X}/ref_{p}.bim', sep='\t', header=False, index=False)
        for e in ('bed', 'fam'):
            if not os.path.exists(f'{X}/ref_{p}.{e}'): open(f'{X}/ref_{p}.{e}', 'wb').write(open(f'{O}/v3_{p}.{e}', 'rb').read())
    R = []; J = []
    for r in L[L.set == 'primary'].itertuples():
        d = D[D.locus == r.locus].copy(); v = V[(V.locus == r.locus)][['pos', 'a', 'b', 'r2_lead', 'is_lead']]; d = d.merge(v, on=['pos', 'a', 'b'], how='left'); c = d[(d.r2_lead >= .8) | (d.is_lead == True)].sort_values('r2_lead', ascending=False); l = d[d.is_lead == True].iloc[0]
        c = c[np.isfinite(c.beta_NHL_EAS)]; o = dict(locus=r.locus, chr=r.chr, lead=r.rsid)
        if c.empty: R.append(o | dict(run=False, why='EAS 无 lead 或 r2>=0.8 代理的数据')); continue
        q = c.iloc[0]; pe = 10**-q.nlp_NHL_EAS; same = np.sign(q.beta_NHL_EAS) == np.sign(q.beta_NHL_EUR); o |= dict(tested_snp=q.rsid, beta_EUR=q.beta_NHL_EUR, beta_EAS=q.beta_NHL_EAS, P_EAS=pe, same_dir=bool(same)); ok = pe < .05 and same; R.append(o | dict(run=bool(ok), why='' if ok else 'EAS P>=0.05' if same else '方向不一致'))
        if ok: J.append((r, d))
    def go(j):
        r, d = j; d = d[d.rsid.isin(M.rsid) & (d.neff_EUR >= .8 * d.neff_EUR.max())]; k = {}
        for p in ('EUR', 'EAS'):
            x = d[np.isfinite(d[f'beta_NHL_{p}'].astype(float)) & d[f'af_NHL_{p}'].between(.01, .99)]
            if p == 'EAS': x = x[x.neff_EAS >= .8 * x.neff_EAS.max()]
            pd.DataFrame(dict(CHR=r.chr, SNP=x.rsid, BP=x.pos, A1=x.b, A2=x.a, BETA=x[f'beta_NHL_{p}'], SE=x[f'se_NHL_{p}'], P=10.0**-x[f'nlp_NHL_{p}'])).to_csv(f'{X}/{r.locus}.{p}.txt', sep='\t', index=False); k[p] = round(d[f'neff_{p}'].max())
        out = {}
        for tag, ps in (('EURonly', ['EUR']), ('EUR_EAS', ['EUR', 'EAS'])):
            if os.path.exists(f'{X}/{r.locus}.{tag}.summary'): continue
            n = len(ps); f = lambda t: ','.join(t(p) for p in ps); cc = lambda i: ','.join([str(i)] * n)
            z = subprocess.run(['wsl', '-d', 'Ubuntu', '--', B, '--sst_file=' + f(lambda p: (f'{r.locus}.{p}.txt')), '--n_gwas=' + f(lambda p: str(k[p])), '--ref_file=' + f(lambda p: f'ref_{p}'), '--ld_file=' + f(lambda p: (f'{r.locus}.{tag}.LD.{p}')), '--out_dir=.', f'--out_name={r.locus}.{tag}', f'--chr={r.chr}', f'--bp={max(int(r.region_start), 1)},{int(r.region_end)}', '--chr_col=' + cc(1), '--snp_col=' + cc(2), '--bp_col=' + cc(3), '--a1_col=' + cc(4), '--a2_col=' + cc(5), '--eff_col=' + cc(6), '--se_col=' + cc(7), '--pval_col=' + cc(8), '--plink=' + PL, '--keep-ambig=True', '--maf=0.005', '--n_sig=10', '--level=0.95', '--min_purity=0.5', '--pval_thresh=1e-5', '--mult-step=True', '--threads=2'], capture_output=True, cwd=X); open(f'{X}/{r.locus}.{tag}.stdout', 'wb').write(z.stdout + z.stderr)
        return r.locus
    with ThreadPoolExecutor(3) as ex: print(list(ex.map(go, J)))
    R = pd.DataFrame(R); R.to_csv(f'{O}/susiex_eligibility.tsv', sep='\t', index=False); print(R.to_string())

# ---------- regulatory, annotate_credible ----------
# cCRE and DNase peaks
if STEP in ('regulatory', 'annotate_credible'):
    E = ROOT + '/external'; T = f'{RES}/interim/clump'
    B = {'cCRE': pd.read_csv(f'{E}/ENCODE_cCRE_V3/GRCh38-cCREs.bed', sep='\t', header=None, usecols=[0, 1, 2, 5]), 'Bcell_DNase': pd.read_csv(f'{E}/ENCSR891VOV/ENCFF245RKH.bed.gz', sep='\t', header=None, usecols=[0, 1, 2]), 'GC_DNase': pd.read_csv(f'{E}/ENCSR000EIZ/ENCFF873DEI.bed.gz', sep='\t', header=None, usecols=[0, 1, 2])}
    B = {k: {c: g.sort_values(1).values for c, g in v.groupby(0)} for k, v in B.items()}
    def hit(k, c, p):
        g = B[k].get(f'chr{c}'); s = g[:, 1].astype(int); j = np.searchsorted(s, p, 'left') - 1      # BED 0-based half-open: s < pos <= e
        for i in range(j, max(j - 6, -1), -1):
            if s[i] < p <= g[i, 2]: return g[i, 3] if g.shape[1] > 3 else True
        return None

# ---------- regulatory ----------
# cCRE V3 / B-cell and germinal-centre DNase peaks overlapping lead SNPs and EUR r2>=0.8 proxies (GRCh38).
if STEP == 'regulatory':
    L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_w500.tsv', sep='\t')[['chr', 'pos38', 'rsid', 'nearest_gene']].rename(columns={'pos38': 'pos'}).assign(set='NHL_ALL P<5e-8')
    L = L[~((L.chr == 6) & L.pos.between(25e6, 34e6))].drop_duplicates(['chr', 'pos']); R = []; con = duckdb.connect()
    for r in L.itertuples():
        o = f'{T}/reg_{r.chr}_{r.pos}'; pr = pd.DataFrame({'rsid': [r.rsid], 'R2': [1.]})
        if isinstance(r.rsid, str):
            subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--r2', '--ld-snp', r.rsid, '--chr', str(r.chr), '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.8', '--memory', '3000', '--out', o], stdout=subprocess.DEVNULL)
            if os.path.exists(o + '.ld'): pr = pd.read_csv(o + '.ld', sep=r'\s+')[['SNP_B', 'R2']].rename(columns={'SNP_B': 'rsid'})
        q = con.execute(f"select distinct rsid,pos from '{RES}/ref/ref1kg.parquet' join pr using(rsid) where chr={r.chr}").df().merge(pr, on='rsid')
        if not (q.pos == r.pos).any(): q = pd.concat([q, pd.DataFrame([dict(rsid=r.rsid, pos=r.pos, R2=1.)])])
        for k in B: q[k] = [hit(k, r.chr, p) for p in q.pos]
        ld = q[q.pos == r.pos].iloc[0]; f = lambda k: ';'.join(q[q[k].notna()].sort_values('R2', ascending=False).rsid.astype(str).head(5)); cl = sorted({z.split(',')[0] for z in q.cCRE.dropna()})
        both = q[q.cCRE.notna() & (q.Bcell_DNase.notna() | q.GC_DNase.notna())].sort_values('R2', ascending=False)
        R.append(dict(set=r.set, chr=r.chr, pos=r.pos, rsid=r.rsid, nearest_gene=r.nearest_gene, n_proxy=len(q), lead_cCRE=ld.cCRE, lead_Bcell=bool(ld.Bcell_DNase), lead_GC=bool(ld.GC_DNase), cCRE_classes=','.join(cl), cCRE_snps=f('cCRE'), Bcell_snps=f('Bcell_DNase'), GC_snps=f('GC_DNase'), cCRE_and_B_open_snps=';'.join(both.rsid.astype(str).head(5))))
    R = pd.DataFrame(R); os.makedirs(f'{RES}/annotation', exist_ok=True); R.to_csv(f'{RES}/annotation/regulatory_overlap.tsv', sep='\t', index=False); print(R.drop(columns=['cCRE_snps', 'Bcell_snps', 'GC_snps']).to_string())

# ---------- atac_peaks ----------
# GSE118189 ATAC consensus peaks hg19 -> GRCh38 (original file kept) and per-cell-type open peaks (rule 29).
if STEP == 'atac_peaks':
    E = f'{ROOT}/external/GSE118189'; f = f'{E}/GSE118189_ATAC_counts.txt.gz'
    h = gzip.open(f, 'rt').readline().rstrip('\n').split('\t'); d = pd.read_csv(f, sep='\t', skiprows=1, header=None, index_col=0, dtype={i + 1: np.int32 for i in range(len(h))}); d.columns = h; print(d.shape)
    x = d.index.to_series().str.extract(r'^chr([^_]+(?:_[^\d_].*?)?)_(\d+)_(\d+)$'); c, s, e = x[0].values.astype(str), x[1].astype(int).values, x[2].astype(int).values; print('chromosomes', pd.Series(c).value_counts().to_dict())
    a, sa = lift(c, s + 1); b, sb = lift(c, e); L, M = e - s, np.abs(b - a) + 1; auto = np.isin(c, [str(i) for i in range(1, 23)])      # chrN_start_end treated as 0-based half-open
    un = (a < 0) | (b < 0); st = ~un & (sa != sb); ln = ~un & ~st & (np.abs(M - L) > .1 * L); ok = ~(un | st | ln)
    r = pd.DataFrame([dict(set=n, peaks=int(k.sum()), end_not_mapped=int((un & k).sum()), strand_conflict=int((st & k).sum()), length_change_gt10pct=int((ln & k).sum()), failed=int((~ok & k).sum()), failed_pct=round(100 * (~ok & k).sum() / k.sum(), 3)) for n, k in (('all', np.ones(len(d), bool)), ('chr1-22', auto))]); print(r.to_string()); r.to_csv(f'{RES}/annotation/GSE118189_liftover_summary.tsv', sep='\t', index=False)
    cpm = d.values / d.values.sum(0) * 1e6; ct = pd.Series(h).str.replace(r'^\d+-', '', regex=True); O = pd.DataFrame({'chr': 'chr' + pd.Series(c), 'start': np.minimum(a, b) - 1, 'end': np.maximum(a, b), 'hg19': d.index})
    for t in sorted(ct.unique()): O[t] = ((cpm[:, (ct == t).values] >= 2).mean(1) >= .5).astype(np.int8)
    O = O[ok & auto].sort_values(['chr', 'start']); O.to_csv(f'{RES}/annotation/GSE118189_open_peaks_GRCh38.tsv.gz', sep='\t', index=False); n = O.iloc[:, 4:].sum(); n.to_csv(f'{RES}/annotation/GSE118189_open_counts.tsv', sep='\t'); print(n.to_string())

# ---------- annotate_credible ----------
# Annotation of credible-set variants and of leads/proxies (not used in any PIP): Ensembl VEP consequence, cCRE, B/GC DNase, GSE118189 B-cell open peaks, tenk10k B-cell caQTL credible sets.
if STEP == 'annotate_credible':
    O = f'{RES}/interim/finemap'; A = f'{RES}/annotation'
    V = pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{O}/variants_*.tsv.gz'))); V['key'] = V.chr.astype(str) + ':' + V.pos.astype(str)
    # --- GSE118189: open = CPM>=2 in >=half of the samples of the cell type
    P = pd.read_csv(f'{A}/GSE118189_open_peaks_GRCh38.tsv.gz', sep='\t'); BC = [c for c in P.columns if re.match(r'(Bulk_B|Mem_B|Naive_B|Plasmablasts)-', c)]; print(BC); PB = P[P[BC].max(axis=1) > 0].copy(); PB['chr'] = PB.chr.str.replace('chr', '')
    PB['cells'] = [';'.join(np.array(BC)[r > 0]) for r in PB[BC].values]; G = {c: g.sort_values('start') for c, g in PB.groupby('chr')}
    def gse(c, p):
        g = G.get(str(c)); s = g.start.values; e = g.end.values; j = np.searchsorted(s, p, 'left'); k = [i for i in range(max(j - 8, 0), j) if s[i] < p <= e[i]]; return ';'.join(sorted({x for i in k for x in g.cells.iloc[i].split(';')})) or None
    # --- caQTL
    C = []
    for t in ('B_naive', 'B_intermediate', 'B_memory', 'Plasmablast'): x = pd.read_csv(f'{SW}/tenk10k/all_celltypes_caQTL_susie_annotated/{t}_susie_annotated.csv'); C.append(x)
    C = pd.concat(C); s = C.SNP.str.split(':', expand=True); C['key'] = s[0].str.replace('chr', '') + ':' + s[1]; C['ra'] = [''.join(sorted(z)) for z in zip(s[2], s[3])]; V['ra'] = [''.join(sorted(z)) for z in zip(V.a, V.b)]
    C = C[C.Credible_Set.notna() & (C.Credible_Set.astype(str) != '0') & (C.Credible_Set.astype(str) != '-1')]; print('caQTL CS rows', len(C), C.groupby('celltype').agg(peaks=('peak', 'nunique')).peaks.to_dict())
    m = V.merge(C, on=['key', 'ra'], how='inner', suffixes=('', '_ca')); pk = m.peak.str.extract(r'chr(\w+):(\d+)-(\d+)'); print('build check: caQTL SNP within its peak +-1Mb', ((m.pos - pk[1].astype(int)).abs() < 1.1e6).mean(), '| position+allele match rate in regions:', len(set(m.key)), 'of', V.key.nunique())
    m['proxy'] = m.is_lead | (m.r2_lead >= .8); m['in_cs95'] = m.cs95; m['snp_in_peak'] = (m.pos > pk[1].astype(int)) & (m.pos <= pk[2].astype(int))
    q = m[m.proxy | m.cs95 | (m.susie_cs > 0)][['set', 'locus', 'chr', 'pos', 'a', 'b', 'rsid', 'is_lead', 'r2_lead', 'abf_pip', 'cs95', 'susie_cs', 'celltype', 'peak', 'PIP', 'Credible_Set', 'slope', 'pval_nominal', 'snp_in_peak', 'proxy']].rename(columns={'PIP': 'caQTL_PIP'}); q['slope_allele'] = 'ALT (' + s.loc[:, 3].iloc[0:0].reindex(range(len(q))).fillna('').values + ')'; q = q.drop(columns='slope_allele'); q.to_csv(f'{A}/caqtl_overlap.tsv', sep='\t', index=False)
    L = q[q.proxy].groupby('locus').agg(cells=('celltype', lambda z: ';'.join(sorted(set(z)))), peaks=('peak', 'nunique'), best_PIP=('caQTL_PIP', 'max'), top=('rsid', 'first')); print(L.to_string())
    # --- variant table
    cs = {}      # SuSiEx credible sets
    for f in glob.glob(f'{O}/susiex/*.EUR_EAS.cs'):
        if 'CS_ID' in open(f).readline():
            for r in pd.read_csv(f, sep='\t').itertuples(): cs[(os.path.basename(f).split('.')[0], r.SNP)] = (r.CS_ID, r.OVRL_PIP)
    V['susiex_cs'] = [cs.get((l, r), (np.nan, 0))[0] for l, r in zip(V.locus, V.rsid)]; V['susiex_pip'] = [cs.get((l, r), (0, np.nan))[1] for l, r in zip(V.locus, V.rsid)]
    T = V[V.cs99 | V.cs95 | (V.susie_cs > 0) | V.susiex_cs.notna() | V.is_lead].copy(); print('variants', len(T))
    for k in B: T[k] = [hit(k, c, p) for c, p in zip(T.chr, T.pos)]
    T['GSE118189_B'] = [gse(c, p) for c, p in zip(T.chr, T.pos)]
    j = m.groupby(['locus', 'key', 'ra']).apply(lambda g: ';'.join(sorted({f'{t}|{p}|{x:.2f}' for t, p, x in zip(g.celltype, g.peak, g.PIP)})), include_groups=False).rename('caQTL').reset_index(); T = T.merge(j, on=['locus', 'key', 'ra'], how='left')
    # VEP by rsID, allele-matched
    f = f'{O}/vep.json'; J = json.load(open(f)) if os.path.exists(f) else {}; need = sorted({x for x in T.rsid.dropna() if str(x).startswith('rs')} - set(J))
    for i in range(0, len(need), 100):
        for t in range(5):
            try:
                r = urllib.request.Request('https://rest.ensembl.org/vep/homo_sapiens/id', data=json.dumps({'ids': need[i:i + 100]}).encode(), headers={'Content-Type': 'application/json', 'Accept': 'application/json'}); z = json.loads(urllib.request.urlopen(r, timeout=120).read()); break
            except Exception as e: print(e); time.sleep(5)
        for y in z: J[y['input']] = [y.get('most_severe_consequence'), [(t.get('gene_symbol') or t['gene_id'], t.get('variant_allele'), t['consequence_terms'], t.get('amino_acids'), t.get('protein_start'), t.get('sift_prediction'), t.get('polyphen_prediction')) for t in y.get('transcript_consequences', []) if t.get('biotype') == 'protein_coding']]
    json.dump(J, open(f, 'w'))
    COD = {'missense_variant', 'stop_gained', 'frameshift_variant', 'inframe_insertion', 'inframe_deletion', 'splice_acceptor_variant', 'splice_donor_variant', 'start_lost', 'stop_lost', 'synonymous_variant', 'splice_region_variant', 'protein_altering_variant'}
    def cod(r):
        if r.rsid not in J: return None
        o = {f"{g}:{'&'.join(sorted(set(c) & COD))}" + (f':{aa}{ps}' if aa and ps and '/' in aa else '') for g, al, c, aa, ps, si, po in J[r.rsid][1] if set(c) & COD and (al in (r.a, r.b) or len(r.a) != len(r.b))}; return ';'.join(sorted(o)) or None
    T['consequence'] = [J.get(x, [None])[0] for x in T.rsid]; T['coding'] = [cod(r) for r in T.itertuples()]
    T.to_csv(f'{O}/annotated.tsv', sep='\t', index=False); print('no VEP', T.consequence.isna().sum()); print(T[T.coding.notna()][['locus', 'rsid', 'abf_pip', 'cs95', 'coding']].to_string())

# ---------- finalise ----------
# Fine-mapping deliverables: finemap/credible_sets.tsv, finemap/locus_summary.tsv
if STEP == 'finalise':
    O = f'{RES}/interim/finemap'; FM = f'{RES}/finemap'; os.makedirs(FM, exist_ok=True)
    def load(): return pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{O}/variants_*.tsv.gz'))), pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{O}/summary_*.tsv'))).sort_values(['set', 'chr', 'lead_pos'])
    if __name__ == '__main__':
        V, S = load(); T = pd.read_csv(f'{O}/annotated.tsv', sep='\t'); T['coding'] = T.coding.fillna('').map(lambda s: '; '.join(sorted({re.sub(r':([A-Z*-]+/[A-Z*-]+)\d+', r':\1', z) for z in s.split(';')}))).replace('', np.nan)
        # SuSiEx
        el = pd.read_csv(f'{O}/susiex_eligibility.tsv', sep='\t').set_index('locus'); cs = {}; q = {}
        def rd(l, t):
            p = f'{O}/susiex/{l}.{t}.summary'
            if not os.path.exists(p): return None
            x = open(p).read()
            return pd.read_csv(p, sep='\t', comment='#') if 'CS_ID' in x else x.split('\n')[1][:10]
        for l in el.index[el.run]:
            e, b = rd(l, 'EURonly'), rd(l, 'EUR_EAS'); fm = lambda z: '未完成' if z is None else z if isinstance(z, str) else '; '.join(f'{r.CS_LENGTH} ({r.MAX_PIP_SNP} {r.MAX_PIP:.2f})' for r in z.itertuples()); q[l] = (fm(e), fm(b))
            p = f'{O}/susiex/{l}.EUR_EAS.cs'
            if isinstance(b, pd.DataFrame):
                for r in pd.read_csv(p, sep='\t').itertuples(): cs[(l, r.SNP)] = (r.CS_ID, r.OVRL_PIP)
        T['susiex_cs'] = [cs.get((l, r), (np.nan,) * 2)[0] for l, r in zip(T.locus, T.rsid)]; T['susiex_pip'] = [cs.get((l, r), (np.nan,) * 2)[1] for l, r in zip(T.locus, T.rsid)]
        S['suspicious'] = S.n_slalom > 0; S['i2_fail'] = S.I2 >= 50; S['multi_index'] = S.other_index.notna()
        S['checks_pass'] = S.lead_kept & ~S.suspicious & ~S.i2_fail
        S['tier'] = np.where(S.checks_pass & ((S.cs95 <= 5) | (S.max_pip >= .5)), '高可信', np.where(S.checks_pass & S.cs95.between(6, 20), '中等', '分辨率不足'))
        S['fail_reason'] = [';'.join(x for x, k in (('lead 被 Neff 过滤', not r.lead_kept), ('可疑位点', r.suspicious), ('I2>=50%', r.i2_fail), ('可信集>20', r.checks_pass and r.tier == '分辨率不足')) if k) for r in S.itertuples()]
        S['susiex_eligible'] = [el.run.get(l, False) for l in S.locus]; S['susiex_why_not'] = [el.why.get(l, '次要分析，不做') for l in S.locus]; S['susiex_EUR_only_CS'] = [q.get(l, (None,) * 2)[0] for l in S.locus]; S['susiex_EUR_EAS_CS'] = [q.get(l, (None,) * 2)[1] for l in S.locus]
        ann = T[T.cs95].groupby('locus').agg(cs95_coding=('coding', lambda z: '; '.join(sorted(set(z.dropna())))), cs95_cCRE=('cCRE', 'count'), cs95_Bcell_DNase=('Bcell_DNase', 'count'), cs95_GC_DNase=('GC_DNase', 'count'), cs95_GSE118189_B=('GSE118189_B', 'count'), cs95_B_caQTL=('caQTL', 'count')); S = S.merge(ann, on='locus', how='left')
        T['P'] = 10.0**-T.nlp; T.loc[~T.locus.isin(S[S.susie_ok].locus), ['susie_cs']] = np.nan; T['susie_ok'] = T.locus.isin(S[S.susie_ok].locus)
        T = T.sort_values(['set', 'chr', 'locus', 'abf_pip'], ascending=[True, True, True, False]).rename(columns={'b': 'effect_allele', 'a': 'other_allele', 'af': 'EAF', 'pos': 'pos_GRCh38'})[['set', 'locus', 'rsid', 'chr', 'pos_GRCh38', 'effect_allele', 'other_allele', 'EAF', 'beta', 'se', 'P', 'I2', 'neff', 'is_lead', 'r2_lead', 'abf_pip', 'cs95', 'cs99', 'susie_pip', 'susie_cs', 'susie_ok', 'susiex_pip', 'susiex_cs', 'consequence', 'coding', 'cCRE', 'Bcell_DNase', 'GC_DNase', 'GSE118189_B', 'caQTL']]
        T.to_csv(f'{FM}/credible_sets.tsv', sep='\t', index=False); S.to_csv(f'{FM}/locus_summary.tsv', sep='\t', index=False)
        print(S[['set', 'locus', 'lead', 'P', 'I2', 'n_slalom', 'cs95', 'cs99', 'max_pip', 'top', 'tier', 'fail_reason', 'susie_ok', 'susie_n_cs', 'multi_index', 'susiex_EUR_only_CS', 'susiex_EUR_EAS_CS', 'cs95_coding']].to_string()); print(S.groupby(['set', 'tier']).size()); print('variants', len(T), 'cs95', T.cs95.sum())

# ---------- variant_set ----------
# Rule 41 variant set: CS95 variants, NHL_ALL and fine-mapping leads, and their EUR r2>=0.8 proxies (GRCh38 plus hg19).
if STEP == 'variant_set':
    V = pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{RES}/interim/finemap/variants_*.tsv.gz'))); V = V[V.cs95.astype(bool) | V.is_lead | (V.r2_lead >= .8)]
    V = V[['set', 'locus', 'chr', 'pos', 'a', 'b', 'rsid', 'is_lead', 'r2_lead', 'abf_pip', 'cs95']]
    S = pd.read_csv(f'{RES}/finemap/locus_summary.tsv', sep='\t'); L = pd.read_csv(f'{RES}/geneprio/gene_priority_master.tsv', sep='\t')[['locus', 'lead_rsID']]; L[['chr', 'pos']] = L.locus.str.split(':', expand=True).astype(int)
    R = []; con = duckdb.connect(); K = con.execute(f"select rsid,chr,pos,a,b from '{RES}/ref/ref1kg.parquet'").df()
    for r in L.itertuples():
        s = S[S.chr == r.chr]; loc = s.iloc[(s.lead_pos - r.pos).abs().argmin()]; assert abs(loc.lead_pos - r.pos) < 6e5, r
        d = pd.read_csv(f'{RES}/interim/clump/reg_{r.chr}_{r.pos}.ld', sep=r'\s+')[['SNP_B', 'R2']].rename(columns={'SNP_B': 'rsid', 'R2': 'r2_all_lead'}); q = K[K.chr == r.chr].merge(d, on='rsid'); assert r.lead_rsID in set(q.rsid), r.lead_rsID
        R.append(q.assign(locus=loc.locus, set=loc['set'], master=r.locus))
    Q = pd.concat(R); T = V.merge(Q[['locus', 'chr', 'pos', 'a', 'b', 'r2_all_lead', 'rsid']].rename(columns={'rsid': 'rs2'}), on=['locus', 'chr', 'pos', 'a', 'b'], how='outer'); T['rsid'] = T.rsid.fillna(T.rs2); T['set'] = T.locus.map(S.set_index('locus')['set'])
    T['master'] = T.locus.map(Q.drop_duplicates('locus').set_index('locus').master); T['is_all_lead'] = T.rsid.isin(L.lead_rsID); T['is_lead'] = T.is_lead.fillna(False).astype(bool); T['cs95'] = T.cs95.fillna(False).astype(bool); T = T.drop(columns='rs2')
    B = pd.concat(pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 3], names=['chr', 'rsid', 'x', 'pos37', 'a1', 'a2']) if 0 else pd.read_csv(f, sep=r'\s+', header=None).iloc[:, [0, 1, 3]].set_axis(['c', 'rsid', 'pos37'], axis=1) for f in [f'{SW}/1kg.v3/EUR.bim'])
    T = T.merge(B[B.rsid.isin(T.rsid)].drop_duplicates('rsid')[['rsid', 'pos37']], on='rsid', how='left'); T['r2_max'] = T[['r2_lead', 'r2_all_lead']].max(axis=1); T.loc[T.is_lead | T.is_all_lead, 'r2_max'] = 1.; T['proxy08'] = T.r2_max >= .8
    m = T.pos37.isna(); M = pd.read_parquet(f'{RES}/interim/finemap/map.parquet').drop_duplicates('pos').set_index('pos').pos37 if m.any() else {}
    T.loc[m, 'pos37'] = T[m].pos.map(M); print('no hg19 position', T.pos37.isna().sum()); T.to_csv(f'{RES}/interim/annot/varset.tsv', sep='\t', index=False)
    print(len(T), 'rows', T.rsid.nunique(), 'rsIDs; CS95', T.cs95.sum(), 'proxy>=0.8', T.proxy08.sum(), 'loci', T.locus.nunique()); print(T.groupby('locus').agg(n=('rsid', 'size'), cs=('cs95', 'sum'), px=('proxy08', 'sum')).T.to_string())

# ---------- variant_api ----------
# Public API annotation, one source per call, cached JSON in interim/annot. usage: 05_finemap_annotation.py variant_api vep|cadd|regulome|gwas|hmm   Only rsIDs or coordinates are sent.
if STEP == 'variant_api':
    k = argv[1]; T = pd.read_csv(f'{RES}/interim/annot/varset.tsv', sep='\t'); f = f'{RES}/interim/annot/{k}.json'; J = json.load(open(f)) if os.path.exists(f) else {}; t0 = time.time()
    rs = sorted({x for x in T.rsid.dropna() if str(x).startswith('rs') and ';' not in str(x)}); snv = T[(T.a.str.len() == 1) & (T.b.str.len() == 1)]
    def get(u, data=None, n=5):
        for t in range(n):
            try:
                r = urllib.request.Request(u, data=data, headers={'Accept': 'application/json', 'Content-Type': 'application/json', 'User-Agent': 'python-urllib'}); return json.load(urllib.request.urlopen(r, timeout=60))
            except urllib.error.HTTPError as e:
                if e.code in (404, 400): return {'error': e.code}
                time.sleep(3 * (t + 1))
            except Exception: time.sleep(3 * (t + 1))
        return None
    if k == 'vep':
        P = dict(canonical=1, sift='b', polyphen='b', protein=1, symbol=1, mane=1); U = 'https://rest.ensembl.org/vep/homo_sapiens/id?' + urllib.parse.urlencode(P); c = [x for x in rs if x not in J]; keys = [c[i:i + 100] for i in range(0, len(c), 100)]
        def go(b):
            z = get(U, json.dumps({'ids': b}).encode()); return {y['input']: y for y in z} if isinstance(z, list) else {}
        W = 4
    elif k == 'cadd':
        keys = [x for x in sorted({f'{c}:{p}' for c, p in zip(snv.chr, snv.pos)}) if x not in J]; go = lambda x: (lambda z: {x: z} if z is not None else {})(get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{x}')); W = 5
    elif k == 'regulome':
        keys = [x for x in sorted({f'chr{c}:{p - 1}-{p}' for c, p in zip(snv.chr, snv.pos)}) if x not in J]
        def go(x):
            z = get('https://api.regulomedb.org/summary/?' + urllib.parse.urlencode(dict(genome='GRCh38', regions=x))); return {x: z} if z is not None and 'error' not in z else {}
        W = 5
    elif k == 'gwas':
        keys = [x for x in sorted(set(T[T.proxy08].rsid.dropna())) if str(x).startswith('rs') and ';' not in x and x not in J]
        def go(x):
            o = []; p = 0
            while True:
                z = get(f'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={x}&size=200&page={p}')
                if z is None: return {}
                a = z.get('_embedded', {}).get('associations', []); o += [dict(t=y.get('reported_trait'), e=[(q.get('efo_id'), q.get('efo_trait')) for q in y.get('efo_traits') or []], p=y.get('p_value'), acc=y.get('accession_id'), pm=y.get('pubmed_id'), au=y.get('first_author'), al=y.get('snp_effect_allele'), beta=y.get('beta'), or_=y.get('or_per_copy_num') or y.get('odds_ratio')) for y in a]; p += 1
                if p >= z.get('page', {}).get('totalPages', 1): return {x: o}
        W = 6
    elif k == 'hmm':
        g = T.groupby('chr').pos37; keys = []
        for c, q in T.dropna(subset=['pos37']).groupby(['chr', 'locus']): keys.append((c[0], int(q.pos37.min()) - 1, int(q.pos37.max())))
        keys = [x for x in keys if f'{x[0]}:{x[1]}-{x[2]}' not in J]
        def go(x):
            z = get(f'https://api.genome.ucsc.edu/getData/track?genome=hg19;track=wgEncodeBroadHmmGm12878HMM;chrom=chr{x[0]};start={x[1]};end={x[2]}'); return {f'{x[0]}:{x[1]}-{x[2]}': [(y['chromStart'], y['chromEnd'], y['name']) for y in z['wgEncodeBroadHmmGm12878HMM']]} if z and 'wgEncodeBroadHmmGm12878HMM' in z else {}
        W = 2
    with ThreadPoolExecutor(W) as e:
        for r in e.map(lambda x: go(x) if time.time() - t0 < 100 else {}, keys): J.update(r)
    json.dump(J, open(f, 'w')); print(k, 'to do', len(keys), 'cached now', len(J), round(time.time() - t0), 's')

# ---------- variant_api_retry ----------
# Fill gaps left by 05_finemap_annotation.py variant_api: CADD positions with an empty reply (single-variant and range endpoints) and RegulomeDB positions without a score in the summary endpoint (search endpoint).
if STEP == 'variant_api_retry':
    k = argv[1]; f = f'{RES}/interim/annot/{k}.json'; J = json.load(open(f)); t0 = time.time()
    def get(u):
        for t in range(3):
            try: return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'Accept': 'application/json', 'User-Agent': 'python-urllib'}), timeout=60))
            except Exception: time.sleep(2)
    if k == 'cadd':
        K = [x for x, v in J.items() if not v]
        def go(x):
            c, p = x.split(':'); z = get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{c}:{p}')
            if not z:
                y = get(f'https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/{c}:{int(p)}-{int(p) + 1}'); z = [dict(zip(y[0], r)) for r in y[1:] if r[1] == p] if y else None
            return x, z
    else:
        K = [x for x, v in J.items() if not any('regulome_score' in y for y in v.get('variants', []))]
        def go(x):
            z = get(f'https://api.regulomedb.org/search/?genome=GRCh38&regions={x}'); s = (z or {}).get('regulome_score'); v = J[x]
            if s:
                for y in v.get('variants', []): y['regulome_score'] = {'ranking': s.get('ranking'), 'probability': s.get('probability')}
            return x, v
    n = 0
    with ThreadPoolExecutor(5) as e:
        for x, z in e.map(lambda x: go(x) if time.time() - t0 < 100 else (x, None), K):
            if z: J[x] = z; n += 1
    json.dump(J, open(f, 'w')); print(k, 'gaps', len(K), 'filled/returned', n, round(time.time() - t0))

# ---------- variant_api_norsid ----------
# Variants of the set without rsID: VEP by GRCh38 coordinate and allele, hg19 position through the Ensembl map service. Adds them to vep.json (key chr:pos:a:b) and varset.tsv.
if STEP == 'variant_api_norsid':
    A = f'{RES}/interim/annot'; T = pd.read_csv(f'{A}/varset.tsv', sep='\t'); J = json.load(open(f'{A}/vep.json')); H = {'Accept': 'application/json', 'Content-Type': 'application/json'}
    get = lambda u: json.load(urllib.request.urlopen(urllib.request.Request(u, headers=H), timeout=60))
    for i in T.index[T.rsid.isna()]:
        r = T.loc[i]; ref = get(f'https://rest.ensembl.org/sequence/region/human/{r.chr}:{r.pos}..{r.pos}:1')['seq']; alt = r.b if ref == r.a else r.a; assert ref in (r.a, r.b)
        y = get(f'https://rest.ensembl.org/vep/human/region/{r.chr}:{r.pos}-{r.pos}:1/{alt}?canonical=1&sift=b&polyphen=b&mane=1')[0]; k = f'{r.chr}:{r.pos}:{r.a}:{r.b}'; J[k] = y
        m = get(f'https://rest.ensembl.org/map/human/GRCh38/{r.chr}:{r.pos}..{r.pos}:1/GRCh37')['mappings']; T.loc[i, 'pos37'] = m[0]['mapped']['start'] if m else None; ids = [c['id'] for c in y.get('colocated_variants', []) if c['id'].startswith('rs')]; T.loc[i, 'rsid_position'] = ';'.join(ids)
        print(k, 'ref', ref, y['most_severe_consequence'], ids, T.loc[i, 'pos37'], r.abf_pip, [(t['gene_symbol'], t.get('amino_acids'), t.get('protein_start'), t.get('sift_prediction'), t.get('polyphen_prediction')) for t in y.get('transcript_consequences', []) if t.get('canonical') and t.get('gene_symbol')])
    T.to_csv(f'{A}/varset.tsv', sep='\t', index=False); json.dump(J, open(f'{A}/vep.json', 'w'))
    y = J['rs12775501']; print(y['allele_string'], [(t.get('gene_symbol'), t['variant_allele'], t['consequence_terms'], t.get('amino_acids'), t.get('canonical')) for t in y.get('transcript_consequences', []) if 'missense_variant' in t['consequence_terms']][:6])

# ---------- variant_table ----------
# Variant-level annotation table and per-locus summary (rules 41-43).
if STEP == 'variant_table':
    A = f'{RES}/interim/annot'; T = pd.read_csv(f'{A}/varset.tsv', sep='\t'); J = {k: json.load(open(f'{A}/{k}.json')) for k in ('vep', 'cadd', 'regulome', 'gwas', 'hmm')}
    SEV = ['transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant', 'stop_gained', 'frameshift_variant', 'stop_lost', 'start_lost', 'inframe_insertion', 'inframe_deletion', 'missense_variant', 'protein_altering_variant']
    def vep(r):
        y = J['vep'].get(r.rsid if isinstance(r.rsid, str) else f'{r.chr}:{r.pos}:{r.a}:{r.b}')
        if not y: return pd.Series(dict(vep_consequence=None, vep_genes=None, protein_altering=None, canonical_altering=None, SIFT=None, PolyPhen=None))
        al = {r.a, r.b} | ({(r.a if len(r.a) > len(r.b) else r.b)[1:] or '-', '-'} if len(r.a) != len(r.b) else set()); q = [t for t in y.get('transcript_consequences', []) if t.get('variant_allele') in al]
        g = sorted({t['gene_symbol'] for t in q if t.get('gene_symbol') and not set(t['consequence_terms']) <= {'upstream_gene_variant', 'downstream_gene_variant'}}); pa = {}; ca = set(); si, po = set(), set()
        for t in q:
            c = set(t['consequence_terms']) & set(SEV)
            if c:
                s = f"{t.get('gene_symbol')}:{'&'.join(sorted(c))}" + (f":{t['amino_acids'].replace('/', str(t.get('protein_start')))}" if '/' in t.get('amino_acids', '') else ''); can = bool(t.get('canonical') or t.get('mane_select')); pa[s] = pa.get(s, False) or can
                if can:
                    ca.add(s)
                    if 'sift_prediction' in t: si.add(f"{t['gene_symbol']}:{t['sift_prediction']}({t['sift_score']})")
                    if 'polyphen_prediction' in t: po.add(f"{t['gene_symbol']}:{t['polyphen_prediction']}({t['polyphen_score']})")
        return pd.Series(dict(vep_consequence=y.get('most_severe_consequence'), vep_genes=';'.join(g) or None, protein_altering=';'.join(sorted(pa)) or None, canonical_altering=';'.join(sorted(ca)) or None, SIFT=';'.join(sorted(si)) or None, PolyPhen=';'.join(sorted(po)) or None))
    T = pd.concat([T, T.apply(vep, axis=1)], axis=1); T['rsid'] = T.rsid.fillna(T.rsid_position.str.split(';').str[0].replace('', np.nan))
    def cadd(r):
        if len(r.a) != 1 or len(r.b) != 1: return np.nan
        z = J['cadd'].get(f'{r.chr}:{r.pos}'); return next((float(q['PHRED']) for q in z if isinstance(q, dict) and {q['Ref'], q['Alt']} == {r.a, r.b}), np.nan) if isinstance(z, list) else np.nan
    T['CADD_PHRED'] = T.apply(cadd, axis=1); T['CADD_12.37'] = np.where(T.CADD_PHRED.isna(), None, T.CADD_PHRED >= 12.37)
    def rdb(r):
        z = J['regulome'].get(f'chr{r.chr}:{r.pos - 1}-{r.pos}'); return next((v.get('regulome_score', {}).get('ranking') for v in (z or {}).get('variants', []) if v['start'] == r.pos - 1 and {v['ref'], v['alt']} == {r.a, r.b}), None) or next((v.get('regulome_score', {}).get('ranking') for v in (z or {}).get('variants', []) if v['start'] == r.pos - 1), None)
    T['RegulomeDB'] = T.apply(rdb, axis=1)
    RM = '/path/to/roadmap'; EP = dict(E032='原代B', E034='T', E039='naive_Th', E043='Th', E062='PBMC', E029='单核')
    for e, n in EP.items():
        d = pd.read_csv(f'{RM}/{e}_15_coreMarks_dense.bed.gz', sep='\t', header=None, skiprows=1, usecols=[0, 1, 2, 3]); G = {c: g.sort_values(1).values for c, g in d.groupby(0)}
        def st(c, p):
            if not p > 0: return None
            g = G[f'chr{c}']; k = np.searchsorted(g[:, 1].astype(int), p, 'left') - 1; return g[k, 3] if k >= 0 and g[k, 1] < p <= g[k, 2] else None
        T[f'HMM_{e}_{n}'] = [st(c, p) for c, p in zip(T.chr, T.pos37)]
    H = {}
    for k, v in J['hmm'].items(): H.setdefault(int(k.split(':')[0]), []).extend(v)
    T['HMM_GM12878_LCL'] = [next((n for s, e, n in H.get(c, []) if s < p <= e), None) for c, p in zip(T.chr, T.pos37)]
    act = lambda s: bool(s) and bool(re.match(r'^(1|2|3|6|7|10|11|12)_', s)); act2 = lambda s: bool(s) and bool(re.match(r'^(1|2|4|5|6|7)_', s))
    T['HMM_active_B'] = T['HMM_E032_原代B'].map(act); T['HMM_active_LCL'] = T.HMM_GM12878_LCL.map(act2); T['HMM_active_T_mono'] = T[[c for c in T if c.startswith('HMM_E0') and 'E032' not in c and 'E062' not in c]].map(act).any(axis=1)
    T = T.sort_values(['chr', 'pos']); T.to_csv(f'{RES}/annotation/variant_annotation.tsv', sep='\t', index=False)
    print(len(T), 'missing VEP', T.vep_consequence.isna().sum(), 'CADD', T.CADD_PHRED.isna().sum(), '(non-SNV', ((T.a.str.len() > 1) | (T.b.str.len() > 1)).sum(), ') RDB', T.RegulomeDB.isna().sum(), 'HMM', T['HMM_E032_原代B'].isna().sum(), T.HMM_GM12878_LCL.isna().sum()); print(T.vep_consequence.value_counts().to_string()); print(T.RegulomeDB.value_counts().to_string()); print(T['HMM_E032_原代B'].value_counts().to_string()); print(T.HMM_GM12878_LCL.value_counts().to_string())
    print(T[T.protein_altering.notna()][['locus', 'rsid', 'r2_max', 'abf_pip', 'cs95', 'protein_altering', 'canonical_altering', 'SIFT', 'PolyPhen', 'CADD_PHRED', 'RegulomeDB']].to_string())
    # GWAS Catalog
    IM = r'arthritis|lupus|sclerosis|crohn|colitis|inflammatory bowel|celiac|coeliac|psoria|type 1 diabetes|autoimmun|thyroid|graves|hashimoto|sjogren|sjögren|vitiligo|alopecia|cholangitis|biliary|asthma|allerg|eczema|atopic|hay fever|rhinitis|ankylos|myasthenia|igg4|vasculitis|kawasaki|beh[cç]et|sarcoid|urticaria|addison'
    BL = r'cell count|leukocyte|lymphocyte|monocyte|neutrophil|eosinophil|basophil|platelet|erythrocyte|red blood|hemoglobin|haemoglobin|hematocrit|corpuscular|reticulocyte|white blood|cd4|cd8|b cell|t cell|immunoglobulin|igg|iga |igm'; LY = r'lymphoma|leukemia|leukaemia|myeloma|gammopathy|lymphoprolif|waldenstr|lymphocytosis|hodgkin'
    R = []
    for r in T[T.proxy08].itertuples():
        for y in J['gwas'].get(r.rsid, []) if isinstance(r.rsid, str) else []:
            if y['p'] is None or y['p'] >= 5e-8: continue
            s = '; '.join((y['t'] if isinstance(y['t'], list) else [str(y['t'])]) + [str(e[1]) for e in y['e']]).lower(); k = '淋巴系肿瘤' if re.search(LY, s) else '自身免疫/过敏' if re.search(IM, s) else '血细胞/免疫指标' if re.search(BL, s) else '其他'
            R.append(dict(locus=r.locus, master=r.master, rsid=r.rsid, r2=r.r2_max, cs95=r.cs95, category=k, reported_trait='; '.join(y['t']) if isinstance(y['t'], list) else y['t'], efo='; '.join(str(e[1]) for e in y['e']), p=y['p'], risk_allele=';'.join(y['al'] or []) if isinstance(y['al'], list) else y['al'], beta=y['beta'], accession=y['acc'], pmid=y['pm'], author=y['au']))
    R = pd.DataFrame(R).sort_values(['locus', 'category', 'p']); R.to_csv(f'{RES}/annotation/gwas_catalog_r2_08.tsv', sep='\t', index=False); print(len(R), R.locus.nunique()); print(R.groupby('category').agg(n=('p', 'size'), loci=('locus', 'nunique')))
    for l, g in R.groupby('locus'): print(l, '|', ' || '.join(f"{c}: " + '; '.join(q.sort_values('p').drop_duplicates('efo').efo.head(6)) for c, q in g[g.category != '其他'].groupby('category'))[:420])
