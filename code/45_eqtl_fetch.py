"""Region extraction from eQTL Catalogue tabix files by HTTP range requests (own .tbi/BGZF reader; no tabix needed). usage: 45_eqtl_fetch.py regions.tsv  -> external/eQTL_Catalogue/regions/{QTD}.{region}.tsv.gz + download log"""
import sys, os, zlib, struct, gzip, hashlib, time, urllib.request, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
from config import *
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
if __name__ == '__main__':
    G = pd.read_csv(sys.argv[1], sep='\t'); S = sys.argv[2].split(',') if len(sys.argv) > 2 else MAIN + SEC; T = pd.read_csv(f'{E}/tabix_ftp_paths.tsv', sep='\t').set_index('dataset_id'); lf = f'{E}/download_log.tsv'; done = {f'{E}/regions/' + x for x in pd.read_csv(lf, sep='\t').file} if os.path.exists(lf) else set()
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
