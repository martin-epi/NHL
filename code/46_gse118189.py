"""GSE118189 ATAC consensus peaks hg19 -> GRCh38 (original file kept) and per-cell-type open peaks (rule 29)."""
import gzip, re, numpy as np, pandas as pd
from config import *
from lift import lift
E = f'{ROOT}/external/GSE118189'; f = f'{E}/GSE118189_ATAC_counts.txt.gz'
h = gzip.open(f, 'rt').readline().rstrip('\n').split('\t'); d = pd.read_csv(f, sep='\t', skiprows=1, header=None, index_col=0, dtype={i + 1: np.int32 for i in range(len(h))}); d.columns = h; print(d.shape)
x = d.index.to_series().str.extract(r'^chr([^_]+(?:_[^\d_].*?)?)_(\d+)_(\d+)$'); c, s, e = x[0].values.astype(str), x[1].astype(int).values, x[2].astype(int).values; print('chromosomes', pd.Series(c).value_counts().to_dict())
a, sa = lift(c, s + 1); b, sb = lift(c, e); L, M = e - s, np.abs(b - a) + 1; auto = np.isin(c, [str(i) for i in range(1, 23)])      # chrN_start_end treated as 0-based half-open
un = (a < 0) | (b < 0); st = ~un & (sa != sb); ln = ~un & ~st & (np.abs(M - L) > .1 * L); ok = ~(un | st | ln)
r = pd.DataFrame([dict(set=n, peaks=int(k.sum()), end_not_mapped=int((un & k).sum()), strand_conflict=int((st & k).sum()), length_change_gt10pct=int((ln & k).sum()), failed=int((~ok & k).sum()), failed_pct=round(100 * (~ok & k).sum() / k.sum(), 3)) for n, k in (('all', np.ones(len(d), bool)), ('chr1-22', auto))]); print(r.to_string()); r.to_csv(f'{RES}/annotation/GSE118189_liftover_summary.tsv', sep='\t', index=False)
cpm = d.values / d.values.sum(0) * 1e6; ct = pd.Series(h).str.replace(r'^\d+-', '', regex=True); O = pd.DataFrame({'chr': 'chr' + pd.Series(c), 'start': np.minimum(a, b) - 1, 'end': np.maximum(a, b), 'hg19': d.index})
for t in sorted(ct.unique()): O[t] = ((cpm[:, (ct == t).values] >= 2).mean(1) >= .5).astype(np.int8)
O = O[ok & auto].sort_values(['chr', 'start']); O.to_csv(f'{RES}/annotation/GSE118189_open_peaks_GRCh38.tsv.gz', sep='\t', index=False); n = O.iloc[:, 4:].sum(); n.to_csv(f'{RES}/annotation/GSE118189_open_counts.tsv', sep='\t'); print(n.to_string())
