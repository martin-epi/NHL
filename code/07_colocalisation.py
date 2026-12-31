"""eQTL Catalogue and TenK10K inputs for colocalisation, and TenK10K result tables.

usage: python 07_colocalisation.py STEP [arguments]
STEP: eqtl_fetch, gwas_regions, eomes_lbf, tenk10k_extract, tenk10k_prep, tenk10k_join, tenk10k_tables
The comment above each step gives its input, output and arguments."""
import sys, os, re, glob, gzip, zlib, time, struct, hashlib, zipfile, subprocess, urllib.request
import duckdb, pandas as pd, numpy as np, pyarrow as pa, pyarrow.csv as pc, pyarrow.compute as c
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
from config import *

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('eqtl_fetch', 'gwas_regions', 'eomes_lbf', 'tenk10k_extract', 'tenk10k_prep', 'tenk10k_join', 'tenk10k_tables'): sys.exit(__doc__)

# ---------- eqtl_fetch ----------
# Region extraction from eQTL Catalogue tabix files by HTTP range requests (own .tbi/BGZF reader; no tabix needed). usage: 07_colocalisation.py eqtl_fetch regions.tsv  -> external/eQTL_Catalogue/regions/{QTD}.{region}.tsv.gz + download log
if STEP == 'eqtl_fetch':
    E = f'{ROOT}/external/eQTL_Catalogue'; os.makedirs(f'{E}/regions', exist_ok=True); os.makedirs(f'{E}/index', exist_ok=True)
    MAIN = ['QTD000221', 'QTD000326', 'QTD000356', 'QTD000474', 'QTD000608', 'QTD000606', 'QTD000607', 'QTD000623', 'QTD000073', 'QTD000080', 'QTD000110', 'QTD000539']; SEC = ['QTD000031', 'QTD000439', 'QTD000464', 'QTD000479', 'QTD000612', 'QTD000613', 'QTD000617', 'QTD000620']
    def http(u, a=None, b=None, method='GET'):
        for i in range(6):
            try:
                r = urllib.request.Request(u, method=method, headers={} if a is None else {'Range': f'bytes={a}-{b}'}); x = urllib.request.urlopen(r, timeout=120)
                if method == 'HEAD': return x.headers
                if a is not None and x.status != 206: raise IOError('no range')
                d = x.read()
                if a is not None and int(x.headers['Content-Length']) != len(d): raise IOError('short')
                return d
            except Exception as e:
                if getattr(e, 'code', 0) == 416: return b''      # piece starts after the end of the file
                err = e; time.sleep(3 * (i + 1))
        raise err
    def ranged(u, a, b, k=1500000):      # small pieces: each retried on its own
        p = [(i, min(i + k - 1, b)) for i in range(a, b + 1, k)]
        with ThreadPoolExecutor(4) as e: return b''.join(e.map(lambda q: http(u, *q), p))
    def tbi(raw):
        d = gzip.decompress(raw); assert d[:4] == b'TBI\1'; nref, fmt, cs, cb, ce, meta, skip, ln = struct.unpack('<8i', d[4:36]); names = d[36:36 + ln].decode().split('\0')[:-1]; o = 36 + ln; R = {}
        for n in names:
            nb, = struct.unpack_from('<i', d, o); o += 4; bins = {}
            for _ in range(nb): b, nc = struct.unpack_from('<Ii', d, o); o += 8; bins[b] = struct.unpack_from(f'<{2 * nc}Q', d, o); o += 16 * nc
            ni, = struct.unpack_from('<i', d, o); o += 4; lin = struct.unpack_from(f'<{ni}Q', d, o); o += 8 * ni; R[n] = (bins, lin)
        return R, cb - 1
    def bins(b, e):
        e -= 1; r = [0]
        for s, t in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)): r += range(t + (b >> s), t + (e >> s) + 1)
        return r
    def inflate(raw):
        out, o = [], 0
        while o < len(raw):
            if len(raw) - o < 18: break
            z = struct.unpack_from('<H', raw, o + 16)[0] + 1
            if o + z > len(raw): break
            out.append((o, zlib.decompress(raw[o + 18:o + z - 8], -15))); o += z
        return out
    def fetch(u, ix, c, a, b):
        R, pc = ix; bi, lin = R[str(c)] if str(c) in R else R['chr' + str(c)]; mn = lin[min(a >> 14, len(lin) - 1)]; ch = []
        for x in bins(a - 1, b):
            v = bi.get(x, ()); ch += [(v[i], v[i + 1]) for i in range(0, len(v), 2) if v[i + 1] > mn]
        if not ch: return b'', 0
        lo, hi = max(min(x[0] for x in ch), mn), max(x[1] for x in ch); raw = ranged(u, lo >> 16, (hi >> 16) + 65536); blk = inflate(raw)      # one span; the last block may be cut by EOF only
        data = b''.join(x for _, x in blk)[lo & 0xffff:]; keep = []
        for l in data.split(b'\n'):
            f = l.split(b'\t', 3) if l else None
            if f and len(f) > 3: 
                q = l.split(b'\t'); p = int(q[pc]) if q[pc].isdigit() else -1
                if a <= p <= b: keep.append(l)
                elif p > b: break
        return b'\n'.join(keep) + b'\n', len(raw)
    G = pd.read_csv(argv[1], sep='\t'); S = argv[2].split(',') if len(argv) > 2 else MAIN + SEC; T = pd.read_csv(f'{E}/tabix_ftp_paths.tsv', sep='\t').set_index('dataset_id'); lf = f'{E}/download_log.tsv'; done = {f'{E}/regions/' + x for x in pd.read_csv(lf, sep='\t').file} if os.path.exists(lf) else set()
    for q in S:
        u = T.ftp_path[q].replace('ftp://', 'https://'); h = http(u, method='HEAD'); f = f'{E}/index/{q}.all.tsv.gz.tbi'
        if not os.path.exists(f): open(f, 'wb').write(http(u + '.tbi'))
        raw = open(f, 'rb').read(); ix = tbi(raw); hd = f'{E}/index/{q}.header.txt'
        if not os.path.exists(hd): open(hd, 'wb').write(inflate(http(u, 0, 70000))[0][1].split(b'\n')[0])
        def one(r):
            o = f'{E}/regions/{q}.{r.region}.tsv.gz'
            if o in done: return None
            if os.path.exists(o): d = gzip.open(o).read().split(b'\n', 1)[1]; n = -1      # saved by an interrupted run but not logged
            else:
                d, n = fetch(u, ix, r.chr, r.start, r.end)
                with gzip.open(o + '.part', 'wb') as z: z.write(open(hd, 'rb').read() + b'\n' + d)
                os.replace(o + '.part', o)
            return dict(dataset=q, study=T.study_label[q], group=T.sample_group[q], n=T.sample_size[q], url=u, full_size=int(h['Content-Length']), last_modified=h['Last-Modified'], tbi_md5=hashlib.md5(raw).hexdigest(), region=r.region, chr=r.chr, start=r.start, end=r.end, bytes_transferred=n, rows=d.count(b'\n'), file=os.path.basename(o), md5=hashlib.md5(open(o, 'rb').read()).hexdigest())
        with ThreadPoolExecutor(5) as ex: x = [y for y in ex.map(one, list(G.itertuples())) if y]
        if x: x = pd.DataFrame(x); lf = f'{E}/download_log.tsv'; x.to_csv(lf, sep='\t', index=False, mode='a', header=not os.path.exists(lf)); print(q, T.study_label[q], T.sample_group[q], 'full GB', round(x.full_size[0] / 1e9, 1), 'regions', len(x), 'MB', round(x.bytes_transferred.sum() / 1e6), 'rows', x.rows.sum(), flush=True)

# ---------- gwas_regions ----------
# NHL_EUR statistics for coloc regions. usage: 07_colocalisation.py gwas_regions regions.tsv out.tsv.gz
if STEP == 'gwas_regions':
    con = duckdb.connect(); con.execute('set threads=4'); L = pd.read_csv(argv[1], sep='\t')
    d = con.execute(f"select L.region,w.chr,w.pos,w.a,w.b,w.rsid,beta_NHL_EUR::double beta,se_NHL_EUR::double se,nlp_NHL_EUR::double nlp,af_NHL_EUR::double af from '{RES}/meta/NHL_ALL_wide.parquet' w join L on w.chr=L.chr and w.pos between L.start and L.end where isfinite(beta_NHL_EUR) and af_NHL_EUR>0.01 and af_NHL_EUR<0.99").df(); d.to_csv(argv[2], sep='\t', index=False, float_format='%.7g'); print(d.groupby('region').size().describe())

# ---------- eomes_lbf ----------
# Stream official eQTL SuSiE lbf files in 16 MB ranges with retries; keep only EOMES (ENSG00000163508); stop after its block. Nothing else is stored.
if STEP == 'eomes_lbf':
    E = f'{ROOT}/external/eQTL_Catalogue'; T = pd.read_csv(f'{E}/tabix_ftp_paths.tsv', sep='\t').set_index('dataset_id'); q = argv[1]; u = T.ftp_lbf_path[q].replace('ftp://', 'https://'); K = 16 << 20
    def get(a, b):
        for i in range(12):
            try: d = urllib.request.urlopen(urllib.request.Request(u, headers={'Range': f'bytes={a}-{b}'}), timeout=60).read(); assert len(d) == b - a + 1; return d
            except Exception as e: err = e; time.sleep(3 + 3 * i)
        raise err
    for i in range(10):
        try: N = int(urllib.request.urlopen(urllib.request.Request(u, method='HEAD'), timeout=60).headers['Content-Length']); break
        except Exception as e: time.sleep(5)
    P = [(a, min(a + K, N) - 1) for a in range(0, N, K)]; z = zlib.decompressobj(31); tail = b''; keep = []; head = None; done = False; t = time.time(); print(q, u, N, len(P), flush=True)
    with ThreadPoolExecutor(3) as ex:
        for i in range(0, len(P), 3):
            for d in ex.map(lambda p: get(*p), P[i:i + 3]):
                out = b''
                while d:
                    out += z.decompress(d); d = z.unused_data
                    if z.eof: z = zlib.decompressobj(31)
                    else: break
                l = (tail + out).split(b'\n'); tail = l.pop()
                if head is None: head = l[0]; print(head[:120], l[1][:60], flush=True)
                k = [x for x in l if x.startswith(b'ENSG00000163508')]; keep += k
                if keep and not k: done = True
            if i % 30 == 0: print(i, len(P), l[-1][:40] if l else '', len(keep), round(time.time() - t), flush=True)
            if done: break
    gzip.open(f'{E}/credible_sets/{q}.EOMES.lbf.tsv.gz', 'wb').write(b'\n'.join([head] + keep) + b'\n'); print('rows', len(keep), 'complete' if done or i + 3 >= len(P) else '?')

# ---------- tenk10k_extract ----------
# stream the 30 loci (lead +-500 kb) out of the TenK10K v2 zip files without unpacking them. usage: 07_colocalisation.py tenk10k_extract [n_processes] -> interim/tenk10k/{celltype}.parquet, sizes.tsv
if STEP == 'tenk10k_extract':
    Z = f'{RES}/external/tenk10k_v2'; O = f'{RES}/interim/tenk10k'; os.makedirs(O, exist_ok=True); L = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t')
    KEEP = ['CHR', 'POS', 'MarkerID', 'Allele1', 'Allele2', 'AF_Allele2', 'BETA', 'SE', 'p.value', 'p.value.NA', 'Is.SPA', 'N', 'gene']
    def read(zf, name):
        with zipfile.ZipFile(zf) as z, z.open(name) as f:
            head = f.peek(4000)[:4000].split(b'\n')[0].decode(); d = '\t' if '\t' in head else ','; miss = [k for k in KEEP if k not in head.replace('"', '').strip().split(d)]; assert not miss, (name, miss, head)
            R, n, genes = [], 0, set(); t = {k: pa.string() for k in KEEP}
            for b in pc.open_csv(f, read_options=pc.ReadOptions(block_size=1 << 25), parse_options=pc.ParseOptions(delimiter=d), convert_options=pc.ConvertOptions(include_columns=KEEP, column_types=t)):
                n += b.num_rows; pos = c.cast(c.cast(b['POS'], pa.float64()), pa.int64()); ch = b['CHR']; m = None
                for r in L.itertuples():
                    q = c.and_(c.equal(ch, str(r.chr)), c.and_(c.greater_equal(pos, r.start), c.less_equal(pos, r.end))); m = q if m is None else c.or_(m, q)
                x = b.filter(m)
                if x.num_rows: R.append(x.to_pandas())
        return pd.concat(R, ignore_index=True) if R else pd.DataFrame(columns=KEEP), n
    def one(a):
        zf, name, ct, src = a; d, n = read(zf, name); d.insert(0, 'celltype', ct); d['source'] = src; return d, dict(celltype=ct, source=src, rows=n, kept=len(d), genes=d.gene.nunique())
    def main_job(a): d, s = one(a); d.to_parquet(f'{O}/main_{a[2]}.parquet'); return s
    if __name__ == '__main__':
        lst = lambda f, p: [(f'{Z}/{f}', i.filename, re.sub(p, '', os.path.basename(i.filename))) for i in zipfile.ZipFile(f'{Z}/{f}').infolist() if re.search(p, i.filename) and '__MACOSX' not in i.filename]
        S = []; R = []
        for a in lst('results_iscovariateoffset_true.zip', r'_common_all_cis_raw_pvalues.*'): d, s = one((*a, 'rerun')); R.append(d); S.append(s)
        pd.concat(R).to_parquet(f'{O}/rerun.parquet'); m = lst('common_all_cis_pvalues_100kb.zip', r'_common_all_cis_raw_pvalues.*') if '--rerun-only' not in argv else []; print(len(m), 'main files', m[:2])
        with Pool(int(argv[1])) as p: S += list(p.imap_unordered(main_job, [(*a, 'main') for a in m], chunksize=1))
        S = pd.DataFrame(S); S.to_csv(f'{O}/sizes.tsv', sep='\t', index=False); print(S.to_string())

# ---------- tenk10k_prep ----------
# leads and r2>=0.8 proxies (1000G EUR) of the 30 loci -> interim/tenk10k/leads.tsv, proxies.tsv; NHL_EUR statistics -> gwas.parquet
if STEP == 'tenk10k_prep':
    O = f'{RES}/interim/tenk10k'; os.makedirs(O, exist_ok=True); L = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); con = duckdb.connect(); con.execute("set threads=6; set memory_limit='6GB'"); con.register('L', L)
    G = con.execute(f"select L.region,w.chr,w.pos,w.a,w.b,w.rsid,beta_NHL_EUR::double beta,se_NHL_EUR::double se,nlp_NHL_EUR::double nlp,af_NHL_EUR::double af from '{RES}/meta/NHL_ALL_wide.parquet' w join L on w.chr=L.chr and w.pos between L.start and L.end where isfinite(beta_NHL_EUR) and af_NHL_EUR>0.01 and af_NHL_EUR<0.99").df(); G.to_parquet(f'{O}/gwas.parquet')
    E = pd.read_csv(f'{RES}/loci/NHL_EUR_loci_tiered.tsv', sep='\t'); R, P = [], []
    for r in L.itertuples():
        g = G[G.region == r.region]; t = g.loc[g.nlp.idxmax()]; q = E[(E.chr == r.chr) & (E.pos38 >= r.start) & (E.pos38 <= r.end) & (E.region != 'MHC')].sort_values('P'); el = q.iloc[0].rsid if len(q) else ''; z = g[g.rsid == r.rsid]
        R.append(dict(region=r.region, chr=r.chr, pos=r.pos, lead=r.rsid, lead_P_EUR=10**-z.nlp.iloc[0] if len(z) else None, EUR_locus_lead=el, EUR_top=t.rsid, EUR_top_P=10**-t.nlp))
        for k, s in {'lead': r.rsid, 'EUR_lead': el}.items():
            if not s: continue
            o = f'{O}/ld_{s}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(r.chr), '--ld-snp', s, '--r2', '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0.1', '--memory', '2000', '--threads', '2', '--out', o], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            d = pd.read_csv(o + '.ld', sep=r'\s+')[['SNP_B', 'R2']] if os.path.exists(o + '.ld') else pd.DataFrame(dict(SNP_B=[s], R2=[1.])); R[-1][k + '_in_panel'] = os.path.exists(o + '.ld'); P.append(d.rename(columns=dict(SNP_B='rsid', R2='r2')).assign(region=r.region, which=k))
    P = pd.concat(P).merge(G[['region', 'rsid', 'chr', 'pos', 'a', 'b']], on=['region', 'rsid'], how='left'); P.to_csv(f'{O}/proxies.tsv', sep='\t', index=False); R = pd.DataFrame(R)
    for k in ('lead', 'EUR_lead'): R[f'n_proxy_{k}'] = R.region.map(P[(P.which == k) & (P.r2 >= .8)].groupby('region').size())
    m = P[(P.which == 'lead')].merge(R[['region', 'EUR_locus_lead']], on='region'); R['r2_leads'] = R.region.map(m[m.rsid == m.EUR_locus_lead].set_index('region').r2); R.to_csv(f'{O}/leads.tsv', sep='\t', index=False); print(R.to_string())

# ---------- tenk10k_join ----------
# TenK10K x NHL_EUR shared variants per cell type (rerun version replaces the first run where it exists) -> interim/tenk10k/join_{ct}.tsv.gz. usage: 07_colocalisation.py tenk10k_join [celltype ...]
if STEP == 'tenk10k_join':
    O = f'{RES}/interim/tenk10k'; G = pd.read_parquet(f'{O}/gwas.parquet').rename(columns=dict(beta='gb', se='gs', nlp='gnlp', af='gaf')); G['k'] = [f'{p}:{min(a, b)}:{max(a, b)}' for p, a, b in zip(G.pos, G.a, G.b)]; dg = G.duplicated(['region', 'k'], keep=False); print('GWAS duplicates dropped', dg.sum()); G = G[~dg]
    P = pd.read_csv(f'{O}/proxies.tsv', sep='\t'); P = P[P.r2 >= .8]; cov = {w: set(zip(q.region, q.rsid)) for w, q in P.groupby('which')}; RR = pd.read_parquet(f'{O}/rerun.parquet'); st = []
    for ct in argv[1:] or [os.path.basename(f)[5:-8] for f in glob.glob(f'{O}/main_*.parquet')]:
        d = pd.read_parquet(f'{O}/main_{ct}.parquet'); r = RR[RR.celltype == ct]; ov = set(r.gene) & set(d.gene); d = pd.concat([d[~d.gene.isin(ov)], r]); n0 = len(d)
        for c in ('POS', 'AF_Allele2', 'BETA', 'SE', 'p.value', 'p.value.NA', 'N'): d[c] = pd.to_numeric(d[c], errors='coerce')
        d['pos'] = d.POS.astype(int); d['maf'] = np.minimum(d.AF_Allele2, 1 - d.AF_Allele2); d = d[(d.maf > .01) & (d.SE > 0) & np.isfinite(d.BETA)]; d['k'] = [f'{p}:{min(a, b)}:{max(a, b)}' for p, a, b in zip(d.pos, d.Allele1, d.Allele2)]; dup = d.duplicated(['gene', 'k']).sum(); d = d[~d.duplicated(['gene', 'k'], keep=False)]; d['chr'] = d.CHR.astype(int)
        j = d[['chr', 'gene', 'k', 'pos', 'Allele1', 'Allele2', 'AF_Allele2', 'maf', 'BETA', 'SE', 'p.value', 'p.value.NA', 'Is.SPA', 'N', 'source']].merge(G[['region', 'chr', 'k', 'rsid', 'a', 'b', 'gb', 'gs', 'gnlp', 'gaf']], on=['chr', 'k']); j['gb_alt'] = np.where(j.Allele2 == j.b, j.gb, -j.gb); j['gaf_alt'] = np.where(j.Allele2 == j.b, j.gaf, 1 - j.gaf)
        bad = (j.AF_Allele2 - j.gaf_alt).abs() > .2; assert not [w for w in cov if any((a, b) in cov[w] for a, b in zip(j[bad].region, j[bad].rsid))]; nb = bad.mean(); j = j[~bad].copy()      # rule 156
        for w in ('lead', 'EUR_lead'): j['cov_' + w] = [int((a, b) in cov[w]) for a, b in zip(j.region, j.rsid)]
        j.drop(columns=['a', 'b', 'gb', 'gaf']).to_csv(f'{O}/join_{ct}.tsv.gz', sep='\t', index=False, float_format='%.8g', compression=dict(method='gzip', compresslevel=1))
        z = 2 * __import__('scipy.stats', fromlist=['norm']).norm.sf(abs(d.BETA / d.SE)); f = d['p.value'] > 1e-250; dl = (np.log10(z[f]) - np.log10(d['p.value'][f])).abs(); st.append(dict(celltype=ct, rows=n0, genes=d.gene.nunique(), rerun_genes=r.gene.nunique(), dup=dup, joined=len(j), AF_r=np.corrcoef(j.AF_Allele2, j.gaf_alt)[0, 1], AF_diff_gt20_dropped=nb, logP_diff_median=dl.median(), logP_diff_gt05=(dl > .5).mean(), logP_diff_max=dl.max(), SPA=(d['Is.SPA'].astype(str).str.lower() == 'true').mean(), N=int(d.N.median())))
    S = pd.DataFrame(st); print(S.to_string()); S.to_csv(f"{O}/join_qc_{argv[1] if len(argv) > 1 else 'all'}.tsv", sep='\t', index=False)

# ---------- tenk10k_tables ----------
# final tables. twas/tenk10k_coloc_all.tsv.gz, tenk10k_coloc_hits.tsv, tenk10k_locus_summary.tsv, tenk10k_susie_overlap.tsv, tenk10k_not_testable.tsv, tenk10k_vs_step6.tsv
if STEP == 'tenk10k_tables':
    O = f'{RES}/interim/tenk10k'; W = f'{RES}/twas'; B = ['B_naive', 'B_intermediate', 'B_memory', 'Plasmablast']; WEAK = ['CASP8', 'TERT', 'CCND3', 'RPS26', 'ATXN2', 'KLF2', 'MEF2B']
    ge = pd.read_csv(f'{RES}/ref/ensembl_genes.tsv', sep='\t', dtype=str).drop_duplicates('id').set_index('id'); s6 = pd.read_csv(f'{W}/eqtl_coloc_all.tsv.gz', sep='\t'); s6['gid'] = s6.gene_id.str.split('.').str[0]; nm = ge.sym.dropna().to_dict(); nm.update({a: b for a, b in zip(s6.gid, s6.gene) if isinstance(b, str) and a not in nm})
    L = pd.read_csv(f'{O}/leads.tsv', sep='\t').set_index('region'); d = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(f'{O}/coloc_*.tsv')], ignore_index=True); d['gene'] = d.gene_id.map(nm).fillna(d.gene_id); d['locus'] = d.region.str.split('_').str[0].replace('NRROS', '3q29').replace('IL27', '16p11.2'); d['panel'] = np.where(d.celltype.isin(B), '主要（B 细胞系）', '次要'); d['EUR_signal'] = np.where(d.locus.isin(WEAK), 'NHL_EUR 未达 5e-8', '')
    def lab(x):
        if not np.isfinite(x.PP4): return '共有变异少于 50 个，未做' if x.note == '<50' else 'coloc 出错'
        if x.covers_lead != 1: return '窗口不覆盖信号，不能判断'
        if x.PP4 >= .8: return '支持' + ('' if x.PP4_p5e6 >= .8 else '（先验敏感）')
        if x.PP4 >= .5: return '提示'
        if x.PP3 >= .5: return '有 eQTL 但不是同一信号'
        if x.PP0 + x.PP1 >= .5: return '没有可检出的 eQTL，不能判断'
        return '不确定' + ('（GWAS 信号弱）' if x.PP2 >= .3 else '')
    d['判断'] = [lab(x) for x in d.itertuples()]; LD = pd.read_csv(f'{O}/proxies.tsv', sep='\t'); ld = {w: LD[LD.which == w].drop_duplicates(['region', 'rsid']).set_index(['region', 'rsid']).r2.to_dict() for w in ('lead', 'EUR_lead')}      # r2>=0.1 only
    for w in ld: d[f'best_shared_r2_{w}'] = [ld[w].get((a, b), '<0.1 或不在参考面板') if isinstance(b, str) else ('' if not np.isfinite(p) else '无 rsID') for a, b, p in zip(d.region, d.best_shared_snp, d.PP4)]
    d = d.sort_values(['region', 'panel', 'PP4'], ascending=[True, False, False]); d.insert(0, 'locus', d.pop('locus')); d.insert(3, 'gene', d.pop('gene')); d.to_csv(f'{W}/tenk10k_coloc_all.tsv.gz', sep='\t', index=False, float_format='%.6g')
    H = d[d.判断.str.startswith(('支持', '提示'))]; H.to_csv(f'{W}/tenk10k_coloc_hits.tsv', sep='\t', index=False, float_format='%.4g'); print(d.groupby('panel').判断.value_counts().to_string()); print(len(d), d.gene_id.nunique())
    # failed genes, genes not tested in B-lineage cells
    g = pd.read_csv(f'{O}/gene_level.tsv.gz', sep='\t', dtype=str); R0 = pd.read_csv(f'{RES}/interim/twas/regions_loci.tsv', sep='\t'); rr = pd.read_parquet(f'{O}/rerun.parquet')[['celltype', 'gene']].drop_duplicates(); rr = set(zip(rr.celltype, rr.gene)); F = []
    have = set(zip(d.celltype, d.gene_id)); g['s'] = pd.to_numeric(g.gene.map(ge.start)); g['e'] = pd.to_numeric(g.gene.map(ge.end)); g['c'] = g.gene.map(ge.chr); raw = {(r.region, x.gene) for r in R0.itertuples() for x in g[(g.c == str(r.chr)) & (g.s <= r.end) & (g.e >= r.start)].drop_duplicates('gene').itertuples()} | set(zip(d.region, d.gene_id))
    fl = g[g.ACAT_p == 'convergence_failure']
    for r, q in raw:
        for c in fl[fl.gene == q].ct: F.append(dict(region=r, gene=nm.get(q, q), gene_id=q, celltype=c, rerun_available=(c, q) in rr, 说明='重跑后可用' if (c, q) in rr else '没收敛，不能判断'))
    F = pd.DataFrame(F).drop_duplicates().sort_values(['region', 'gene']); F.to_csv(f'{W}/tenk10k_not_testable.tsv', sep='\t', index=False); print(F.to_string())
    print('rerun genes used:', d[d.source == 'rerun'][['region', 'gene', 'celltype', 'PP4', '判断']].to_string())
    # SuSiE overlap
    P = pd.read_csv(f'{O}/proxies.tsv', sep='\t'); P = P[(P.r2 >= .8) & P.pos.notna()]; P['k'] = [f'{int(c)}:{int(p)}:{min(a, b)}:{max(a, b)}' for c, p, a, b in zip(P.chr, P.pos, P.a, P.b)]; z = zipfile.ZipFile(f'{RES}/external/tenk10k_v2/susie_summary.zip'); S = []
    for n in z.namelist():
        if not n.endswith('.tsv') or '__' in n: continue
        s = pd.read_csv(z.open(n)); v = s.SNP.str.split(':', n=3, expand=True); s['k'] = v[0] + ':' + v[1] + ':' + np.minimum(v[2], v[3]) + ':' + np.maximum(v[2], v[3]); s['cs_size'] = s.groupby(['gene', 'Credible_Set']).SNP.transform('size'); S.append(s[s.k.isin(P.k)])
    S = pd.concat(S).merge(P[['region', 'which', 'rsid', 'r2', 'k']], on='k'); S['gene_name'] = S.gene.map(nm).fillna(S.gene); S = S.sort_values('PIP', ascending=False).drop_duplicates(['region', 'which', 'gene', 'celltype', 'Credible_Set'])[['region', 'which', 'gene_name', 'gene', 'celltype', 'Credible_Set', 'cs_size', 'rsid', 'r2', 'PIP']].merge(d[['region', 'gene_id', 'celltype', 'PP4', '判断']], left_on=['region', 'gene', 'celltype'], right_on=['region', 'gene_id', 'celltype'], how='left').drop(columns='gene_id').sort_values(['region', 'gene_name', 'celltype']); S.to_csv(f'{W}/tenk10k_susie_overlap.tsv', sep='\t', index=False, float_format='%.4g'); print('susie', S.shape)
    # one row per locus
    def top(q): return '；'.join(f"{a}{'↑' if (x.direction > 0).all() else '↓' if (x.direction < 0).all() else '方向不一'}（{'、'.join(f'{c} {p:.2f}' + ('†' if p >= .8 and q5 < .8 else '') for c, p, q5 in zip(x.celltype, x.PP4, x.PP4_p5e6))}）" for a, x in sorted(q.groupby('gene'), key=lambda t: -t[1].PP4.max())) or '–'
    Q = []
    for r, l in L.iterrows():
        x = d[d.region == r]; c = x[x.covers_lead == 1]; b = c[c.celltype.isin(B)]; o = c[~c.celltype.isin(B)]; y = b.loc[b.PP4.idxmax()] if b.PP4.notna().any() else None; w = c.loc[c.PP4.idxmax()] if c.PP4.notna().any() else None
        Q.append(dict(region=r, locus=x.locus.iloc[0], lead=l.lead, lead_P_EUR=f'{l.lead_P_EUR:.1e}', EUR信号=x.EUR_signal.iloc[0], EUR_lead=l.EUR_locus_lead, 基因数=x.gene_id.nunique(), 窗口覆盖lead的基因数=c.gene_id.nunique(), 覆盖的基因细胞对数=int(c.PP4.notna().sum()), B细胞系_支持=top(b[b.PP4 >= .8]), B细胞系_提示=top(b[(b.PP4 >= .5) & (b.PP4 < .8)]), 其他细胞_支持=top(o[o.PP4 >= .8]), 其他细胞_提示=top(o[(o.PP4 >= .5) & (o.PP4 < .8)]), B细胞系最高=f'{y.gene} {y.celltype} {y.PP4:.2f}' if y is not None else '–', 全部最高=f'{w.gene} {w.celltype} {w.PP4:.2f}' if w is not None else '–'))
    NT = {'LTBR': 'B 细胞中证据不足，作用的细胞类型仍待确认；4 种 B 细胞因表达过低未检验 LTBR，不是阴性', 'FAS': 'FAS 在 27 种细胞中都不支持（最高 0.37），CD14 单核细胞没收敛，不能判断；靶基因尚不能确定', 'CD70': '12 种支持的细胞中 11 种来自同一位点的另一信号 rs344583（与 lead 的 r2=0.07），不用来解释 lead；只有 dnT 指向 lead', 'CASP8': 'CASP8 基因只有 T/NK 细胞支持；B 细胞支持的是非编码基因 ENSG00000289698', 'DNAJB4': 'DNAJB4 与 FUBP1 并列'}      # rule 159
    Q = pd.DataFrame(Q); Q['说明'] = Q.locus.map(NT).fillna(''); Q.to_csv(f'{W}/tenk10k_locus_summary.tsv', sep='\t', index=False); print(Q[['locus', '窗口覆盖lead的基因数', '覆盖的基因细胞对数', 'B细胞系_支持', '其他细胞_支持', '全部最高']].to_string())
    # comparison with step 6 (max PP4 per locus x gene x group)
    s6 = s6[s6.region.isin(L.index)]; s6['grp'] = np.where(s6.study.str.contains('T-cell|CD4|CD8|NK|Treg|Tfh'), 'T/NK', 'B/LCL/组织'); T = ['CD4', 'CD8', 'NK', 'Treg', 'MAIT', 'gdT', 'dnT', 'ILC']; c = d[(d.covers_lead == 1) & d.PP4.notna()].copy(); f = lambda q: q.loc[q.groupby(['region', 'gid']).PP4.idxmax()].set_index(['region', 'gid']); c['gid'] = c.gene_id; A = f(s6); C = f(c); M = A[['gene', 'study', 'PP4', 'PP3', 'direction']].join(C[['celltype', 'PP4', 'PP3', 'direction', '判断']], rsuffix='_10k', how='outer'); M['gene'] = [nm.get(i[1], i[1]) for i in M.index]
    un = {(a, b) for a, b in zip(d.region, d.gene_id)}; M['比较'] = ['两边都支持' + ('' if a.direction == a.direction_10k else '，方向不同') if a.PP4 >= .8 and a.PP4_10k >= .8 else '第 6 步支持，TenK10K 不支持' if a.PP4 >= .8 and np.isfinite(a.PP4_10k) else ('第 6 步支持，TenK10K 窗口不覆盖信号' if i in un else '第 6 步支持，TenK10K 没有检验') if a.PP4 >= .8 else 'TenK10K 支持，第 6 步不支持' if a.PP4_10k >= .8 and np.isfinite(a.PP4) else 'TenK10K 支持，第 6 步没有数据' if a.PP4_10k >= .8 else '' for i, a in zip(M.index, M.itertuples())]
    M = M[M.比较 != ''].reset_index().sort_values(['region', 'gene']); M.to_csv(f'{W}/tenk10k_vs_step6.tsv', sep='\t', index=False, float_format='%.4g'); print(M.比较.value_counts().to_string()); print(M[['region', 'gene', 'study', 'PP4', 'celltype', 'PP4_10k', '判断', '比较']].to_string())
