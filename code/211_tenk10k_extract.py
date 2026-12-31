"""stream the 30 loci (lead +-500 kb) out of the TenK10K v2 zip files without unpacking them. usage: 211_tenk10k_extract.py [n_processes] -> interim/tenk10k/{celltype}.parquet, sizes.tsv"""
import sys, os, re, zipfile, pandas as pd, pyarrow as pa, pyarrow.csv as pc, pyarrow.compute as c, pyarrow.parquet as pq
from multiprocessing import Pool
from config import *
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
    pd.concat(R).to_parquet(f'{O}/rerun.parquet'); m = lst('common_all_cis_pvalues_100kb.zip', r'_common_all_cis_raw_pvalues.*') if '--rerun-only' not in sys.argv else []; print(len(m), 'main files', m[:2])
    with Pool(int(sys.argv[1])) as p: S += list(p.imap_unordered(main_job, [(*a, 'main') for a in m], chunksize=1))
    S = pd.DataFrame(S); S.to_csv(f'{O}/sizes.tsv', sep='\t', index=False); print(S.to_string())
