"""Partitioned LD scores for GSE118189 immune ATAC annotations (rule 46): 1000G EUR Phase3 (489), hg19, 1 cM window, all SNPs in the .bim, regression SNPs = baseline SNP list. usage: 80_sldsc_ld.py CHR..."""
import sys, gzip, numpy as np, pandas as pd, os, time
from config import *
L = SW + '/1000G_ldscore/sldsc_ref'; O = f'{RES}/interim/sldsc'; os.makedirs(O, exist_ok=True); E = ROOT + '/external'
def peaks():
    f = f'{E}/GSE118189/GSE118189_ATAC_counts.txt.gz'; h = gzip.open(f, 'rt').readline().rstrip('\n').split('\t'); d = pd.read_csv(f, sep='\t', skiprows=1, header=None, index_col=0, dtype={i + 1: np.int32 for i in range(len(h))})
    x = d.index.to_series().str.extract(r'^chr(\w+)_(\d+)_(\d+)$'); cpm = d.values / d.values.sum(0) * 1e6; ct = pd.Series(h).str.replace(r'^\d+-', '', regex=True); P = pd.DataFrame({'chr': x[0].values, 's': x[1].astype(float).values, 'e': x[2].astype(float).values})
    for t in sorted(ct.unique()): P[t] = (cpm[:, (ct == t).values] >= 2).mean(1) >= .5
    P = P[P.chr.isin([str(i) for i in range(1, 23)])]; P.iloc[:, 3:] = P.iloc[:, 3:].astype(bool); return P
def lift_back(f):      # GRCh38 DNase peaks -> hg19 through the liftover of all bim positions (point query on GRCh38)
    d = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 2]); d[0] = d[0].str.replace('chr', ''); return d
if __name__ == '__main__':
    from lift import lift
    if sys.argv[1] == 'peaks': P = peaks(); P.to_parquet(f'{O}/peaks.parquet'); print(P.iloc[:, 3:].sum().to_string()); sys.exit()
    P = pd.read_parquet(f'{O}/peaks.parquet'); C = list(P.columns[3:]); DN = {'ENCODE_Bcell_DNase': lift_back(f'{E}/ENCSR891VOV/ENCFF245RKH.bed.gz'), 'ENCODE_GC_Bcell_DNase': lift_back(f'{E}/ENCSR000EIZ/ENCFF873DEI.bed.gz')}
    for c in sys.argv[1:]:
        if os.path.exists(f'{O}/ld_{c}.npz'): continue
        t0 = time.time(); b = pd.read_csv(f'{L}/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim', sep='\t', header=None, names=['c', 'snp', 'cm', 'bp', 'a1', 'a2']); M = len(b); n = 489; bp = b.bp.values
        A = np.zeros((M, len(C) + 4), np.float32); A[:, 0] = 1; p = P[P.chr == c].sort_values('s'); s, e = p.s.values, p.e.values; j = np.searchsorted(s, bp, 'left') - 1; ok = (j >= 0) & (bp <= e[np.maximum(j, 0)])      # consensus peaks do not overlap; 0-based half-open
        A[ok, 2:2 + len(C)] = p[C].values[j[ok]]; A[:, 1] = A[:, 2:2 + len(C)].max(1); p38, _ = lift(np.full(M, c), bp)
        for i, d in enumerate(DN.values()):
            q = d[d[0] == c].sort_values(1); m = np.maximum.accumulate(q[2].values); j = np.searchsorted(q[1].values, p38, 'left') - 1; A[:, 2 + len(C) + i] = (j >= 0) & (p38 > 0) & (p38 <= m[np.maximum(j, 0)])
        fr = pd.read_csv(f'{L}/1000G_Phase3_frq/1000G.EUR.QC.{c}.frq', sep=r'\s+', usecols=['MAF']).MAF.values; assert len(fr) == M; M550 = A[fr > .05].sum(0); Mall = A.sum(0)
        raw = np.fromfile(f'{L}/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bed', np.uint8)[3:].reshape(M, -1); LUT = np.array([[2, np.nan, 1, 0][(v >> k) & 3] for v in range(256) for k in (0, 2, 4, 6)], np.float32).reshape(256, 4)
        def G(i, k):
            x = LUT[raw[i:k]].reshape(k - i, -1)[:, :n]; mu = np.nanmean(x, 1, keepdims=True); x = np.where(np.isnan(x), 0, x - mu); sd = np.sqrt((x * x).mean(1, keepdims=True)); return x / np.where(sd > 0, sd, 1)
        reg = pd.read_csv(f'{L}/1000G_EUR_Phase3_baseline/baseline.{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'baseL2']); ix = pd.Series(np.arange(M), index=b.snp).loc[reg.SNP].values; cm = b.cm.values; lo = np.searchsorted(cm, cm - 1, 'left'); hi = np.searchsorted(cm, cm + 1, 'right')
        R = np.zeros((len(ix), A.shape[1])); B = 1000; blk = {}
        for i in range(0, len(ix), 500):
            I = ix[i:i + 500]; X = LUT[raw[I]].reshape(len(I), -1)[:, :n]; mu = np.nanmean(X, 1, keepdims=True); X = np.where(np.isnan(X), 0, X - mu); X /= np.sqrt((X * X).mean(1, keepdims=True)); l, h = lo[I[0]], hi[I[-1]]; k0, k1 = l // B, (h - 1) // B
            for k in [y for y in blk if y < k0]: del blk[k]
            for k in range(k0, k1 + 1):
                if k not in blk: blk[k] = G(k * B, min((k + 1) * B, M))
                r2 = (X @ blk[k].T / n)**2; r2 -= (1 - r2) / (n - 2); g = np.arange(k * B, min((k + 1) * B, M)); r2 *= (g >= lo[I][:, None]) & (g < hi[I][:, None]); R[i:i + 500] += r2 @ A[g]
        np.savez(f'{O}/ld_{c}.npz', snp=reg.SNP.values.astype(str), ld=R.astype(np.float32), M=Mall, M550=M550, names=np.array(['base', 'union'] + C + list(DN))); print(c, M, len(ix), 'r with official base', round(np.corrcoef(R[:, 0], reg.baseL2)[0, 1], 5), 'max abs diff', round(float(np.abs(R[:, 0] - reg.baseL2).max()), 2), round(time.time() - t0), 's', flush=True)
