"""hg19 to hg38 lift; locus definition (plink LD clumping on ancestry-matched 1000G), gene and known-locus annotation. GRCh38."""
import gzip, os, subprocess, duckdb, numpy as np, pandas as pd
from config import *
# Vectorised hg19 -> hg38 lift using the UCSC chain (same-chromosome hits only). Returns (pos38 or -1, strand).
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

MHC = (6, 25_000_000, 34_000_000); GWS = -np.log10(5e-8)
TMP = f'{RES}/interim/clump'; os.makedirs(TMP, exist_ok=True)
def clump(d, pop, tag, p1=5e-8, kb=500, merge=1_000_000, p2='1e-5'):   # adjustment 5: +-500 kb windows, overlapping windows merged (old rule: kb=1000, merge=500_000)
    """d: chr,pos,rsid,a,b,nlp (all variants with P<1e-5). Returns index rows (list of row ids) with merged <500 kb loci."""
    d = d.reset_index(drop=True); sig = d[d.nlp > -np.log10(p1)]
    if sig.empty: return d.iloc[:0].assign(region=[], n_sig=[], start=[], end=[], in_ld_ref=[])
    m = (d.chr == MHC[0]) & d.pos.between(*MHC[1:]); out = []
    x = d[~m & d.rsid.notna()]
    x.assign(SNP=x.rsid, P=[f'{10**(-(v % 1)):.4f}e-{int(v)}' for v in x.nlp])[['SNP', 'P']].to_csv(f'{TMP}/{tag}.txt', sep='\t', index=False)
    idx = []
    if (x.nlp > -np.log10(p1)).any():
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/{pop}', '--extract', f'{TMP}/{tag}.txt', '--clump', f'{TMP}/{tag}.txt', '--clump-p1', str(p1), '--clump-p2', p2, '--clump-r2', '0.1', '--clump-kb', str(kb), '--memory', '3000', '--threads', '3', '--out', f'{TMP}/{tag}'], stdout=subprocess.DEVNULL)
        if os.path.exists(f'{TMP}/{tag}.clumped'): idx = list(x.index[x.rsid.isin(pd.read_csv(f'{TMP}/{tag}.clumped', sep=r'\s+').SNP)])
    s = sig[~m[sig.index]]; got = d.loc[idx]
    for i, r in s.sort_values('nlp', ascending=False).iterrows():      # significant variants not covered by any index within 1 Mb (absent from LD panel): distance rule
        if not (((got.chr == r.chr) & ((got.pos - r.pos).abs() < kb * 1000)).any()): idx.append(i); got = d.loc[idx]
    got = d.loc[idx].sort_values(['chr', 'pos']); loc, last = [], None
    for i, r in got.iterrows():
        if last is None or r.chr != last[0] or r.pos - last[1] >= merge: loc.append([])
        loc[-1].append(i); last = (r.chr, r.pos)
    if (sig.index.isin(m.index[m])).any(): loc.append(list(sig.index[sig.index.isin(m.index[m])]))
    for g in loc:
        q = d.loc[g].sort_values('nlp', ascending=False); r = q.iloc[0].copy(); mh = bool(m[g[0]])
        lo, hi = (MHC[1], MHC[2]) if mh else (q.pos.min() - 500_000, q.pos.max() + 500_000); z = sig[(sig.chr == r.chr) & sig.pos.between(lo, hi)]
        # top variant of the region (may itself be missing from the LD panel)
        r = z.sort_values('nlp', ascending=False).iloc[0].copy()
        r['region'] = 'MHC' if mh else ''; r['n_sig'] = len(z); r['start'], r['end'] = z.pos.min(), z.pos.max(); r['region_start'], r['region_end'] = (MHC[1], MHC[2]) if mh else (q.pos.min() - 500_000, q.pos.max() + 500_000); r['n_index_r2_0.1'] = np.nan if mh else len(g); r['other_index'] = '' if mh else ';'.join(str(d.rsid[i] if pd.notna(d.rsid[i]) else f"{d.chr[i]}:{d.pos[i]}") for i in q.index if i != r.name)
        out.append(r)
    return pd.DataFrame(out).sort_values(['chr', 'pos']).reset_index(drop=True)
_g = None
def gene(ch, pos):
    global _g
    if _g is None:
        _g = pd.read_csv(f'{SW}/magma_ref/NCBI37.3.gene.loc', sep='\t', header=None, names=['id', 'chr', 's', 'e', 'st', 'g'], dtype=str); _g = _g[_g.chr.isin([str(i) for i in range(1, 23)])]
        for c in 'se': _g[c] = lift(_g.chr.values, _g[c].astype(int).values)[0]
        _g = _g[(_g.s > 0) & (_g.e > 0)]
    x = _g[_g.chr == str(ch)]; dist = np.maximum(np.maximum(x.s - pos, pos - x.e), 0); i = dist.idxmin(); return f"{x.g[i]}" + (f" ({dist[i]/1000:.0f} kb)" if dist[i] else '')
NHLW = ['non-Hodgkin', 'follicular', 'diffuse large', 'B-cell chronic lymphocytic', 'marginal zone', 'mantle', 'lymphoplasmacytic', 'Waldenstrom', 'NK/T', 'mature B-cells']
PAPER = dict(l.split('|') for l in """GCST90624736|LN Cell-B
GCST90624737|LN Cell-P
GCST90624738|CLL
GCST90624739|DLBCL
GCST90624740|LN Drug-G1
GCST90624741|FL
GCST90624742|HL
GCST90624743|LN all
GCST90624744|LPL-WM
GCST90624745|MGUS
GCST90624746|MM-MGUS
GCST90624747|MM
GCST90624749|LN Soma-G1
GCST90624750|LN Soma-G2""".split('\n'))
def known():
    k = pd.read_csv(f'{RES}/ref/gwas_catalog_lymphoid.tsv', sep='\t', dtype=str); k['chr'] = pd.to_numeric(k.chr, errors='coerce'); k['pos'] = pd.to_numeric(k.pos, errors='coerce'); k = k.dropna(subset=['chr', 'pos'])
    pan = k.efo.str.contains('gastric cancer|colorectal'); k = k[~pan]
    k['paper'] = k.pmid == '40883272'; k['cls'] = np.where(k.paper & k.accession.isin(['GCST90624738', 'GCST90624739', 'GCST90624741', 'GCST90624744']) | (~k.paper & (k.efo.str.contains('|'.join(NHLW)) | (k.efo == 'lymphoma'))), 'NHL/CLL', np.where(k.accession.isin(['GCST90624736', 'GCST90624740', 'GCST90624743', 'GCST90624749', 'GCST90624750']), 'LN multi-trait', 'other lymphoid'))
    k['lab'] = np.where(k.paper, k.accession.map(PAPER), k.efo.str.slice(0, 50))
    q = pd.read_csv(f'{RES}/ref/known_paper.tsv', sep='\t', dtype={'pmid': str}); q['paper'] = q.pmid == '40883272'; q['lab'] = q.trait.str.slice(0, 60)
    return pd.concat([k, q[['chr', 'pos', 'rsid', 'p', 'pmid', 'cls', 'paper', 'lab']]], ignore_index=True)
def annotate(t, kb=500):
    k = known(); R = []
    for r in t.itertuples():
        x = k[(k.chr == r.chr) & ((k.pos - r.pos).abs() <= kb * 1000)].copy(); x['d'] = (x.pos - r.pos).abs(); x = x.sort_values('d')
        c = 'known NHL/CLL' if (x.cls == 'NHL/CLL').any() else 'known LN multi-trait' if (x.cls == 'LN multi-trait').any() else 'known other lymphoid' if len(x) else 'not reported'
        R.append(dict(nearest_gene=gene(r.chr, r.pos), known_class=c, in_PMID40883272=';'.join(sorted(set(x.lab[x.paper]))), known_only_MVP2024=bool(len(x)) and (x.pmid == '39024449').all(), nearest_known='' if x.empty else f"{x.rsid.iloc[0]} ({x.d.iloc[0]/1000:.0f} kb; {x.lab.iloc[0]}; PMID {x.pmid.iloc[0]})", known_pmids=';'.join(sorted(set(x.pmid)))))
    return pd.concat([t.reset_index(drop=True), pd.DataFrame(R)], axis=1)
