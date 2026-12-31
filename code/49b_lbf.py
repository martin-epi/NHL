"""Stream official eQTL SuSiE lbf files in 16 MB ranges with retries; keep only EOMES (ENSG00000163508); stop after its block. Nothing else is stored."""
import urllib.request, zlib, gzip, sys, pandas as pd, time
from concurrent.futures import ThreadPoolExecutor
from config import *
E = f'{ROOT}/external/eQTL_Catalogue'; T = pd.read_csv(f'{E}/tabix_ftp_paths.tsv', sep='\t').set_index('dataset_id'); q = sys.argv[1]; u = T.ftp_lbf_path[q].replace('ftp://', 'https://'); K = 16 << 20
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
