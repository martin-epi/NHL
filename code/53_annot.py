"""Annotation of credible-set variants and of leads/proxies (not used in any PIP): Ensembl VEP consequence, cCRE, B/GC DNase, GSE118189 B-cell open peaks, tenk10k B-cell caQTL credible sets."""
import pandas as pd, numpy as np, glob, json, urllib.request, re, os, time
from config import *
src = open('27_regulatory.py', encoding='utf8').read().split('L = pd.read_csv')[0]; exec(src); O = f'{RES}/interim/finemap'; A = f'{RES}/annotation'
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
