"""Vectorised hg19 -> hg38 lift using the UCSC chain (same-chromosome hits only). Returns (pos38 or -1, strand)."""
import gzip, numpy as np
from config import CHAIN
_B = None
def _load():
    global _B; _B = {}
    for ln in gzip.open(CHAIN, 'rt'):
        s = ln.split()
        if not s: continue
        if s[0] == 'chain':
            tn, qn, qs, qst = s[2], s[7], int(s[8]), s[9]; t, q = int(s[5]), int(s[10]); score = int(s[1])
        else:
            n = int(s[0]); _B.setdefault(tn, []).append((t, t + n, q, qs, 1 if qst == '+' else -1, qn == tn, score))
            if len(s) == 3: t += n + int(s[1]); q += n + int(s[2])
    for c in _B:
        b = sorted(_B[c]); _B[c] = [np.array(x) for x in zip(*b)]
        assert (_B[c][0][1:] >= _B[c][1][:-1]).all(), 'overlapping chain blocks'
def lift(chrom, pos):
    if _B is None: _load()
    chrom = np.asarray(chrom).astype(str); p0 = np.asarray(pos, dtype=np.int64) - 1
    out = np.full(len(p0), -1, np.int64); st = np.zeros(len(p0), np.int8)
    for c in np.unique(chrom):
        if 'chr' + c not in _B: continue
        ix = np.flatnonzero(chrom == c); s, e, q, qs, sd, same, _ = _B['chr' + c]
        j = np.searchsorted(s, p0[ix], 'right') - 1
        ok = (j >= 0) & (p0[ix] < e[j]) & same[j]; i = ix[ok]; j = j[ok]
        r = q[j] + p0[i] - s[j]
        out[i] = np.where(sd[j] > 0, r, qs[j] - 1 - r) + 1; st[i] = sd[j]
    return out, st
if __name__ == '__main__':   # agreement with pyliftover on random positions
    from pyliftover import LiftOver
    lo = LiftOver(CHAIN); rng = np.random.default_rng(1); ch = rng.integers(1, 23, 20000); ps = rng.integers(1, 48_000_000, 20000)
    a, s = lift(ch, ps); bad = 0
    for c, p, x, t in zip(ch, ps, a, s):
        r = lo.convert_coordinate(f'chr{c}', int(p) - 1); r = [y for y in (r or []) if y[0] == f'chr{c}']
        y = (r[0][1] + 1) if r else -1; bad += (y != x)
    print('lift vs pyliftover mismatches', bad, 'of', len(ch), 'unmapped', (a < 0).sum())
