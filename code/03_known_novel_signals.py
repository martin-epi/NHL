"""Previously reported associations, known/new calls by LD, conditional analysis (GCTA-COJO), novelty review.

usage: python 03_known_novel_signals.py STEP [arguments]
STEP: known_catalog, known_paper, known_studies, tier, geno_r2, cojo, novelty_fetch, novelty_subtypes, twas_only, subtype_known
The comment above each step gives its input, output and arguments."""
import sys, os, re, json, time, subprocess, urllib.request, urllib.parse
import duckdb, openpyxl, pandas as pd, numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from config import *
from loci_lib import gene, known, lift

argv = sys.argv[1:]      # argv[0] = step, argv[1:] = its arguments
STEP = argv[0] if argv else ''
if STEP not in ('known_catalog', 'known_paper', 'known_studies', 'tier', 'geno_r2', 'cojo', 'novelty_fetch', 'novelty_subtypes', 'twas_only', 'subtype_known'): sys.exit(__doc__)

# ---------- known_catalog ----------
# GWAS Catalog associations (P<5e-8, GRCh38) for lymphoma / lymphoid neoplasm traits via REST v2.
if STEP == 'known_catalog':
    def g(u):
        for i in range(5):
            try: return json.load(urllib.request.urlopen(u, timeout=60))
            except Exception as e: err = e; time.sleep(2*(i+1))
        raise RuntimeError(u + repr(err))
    T = ["lymphoma", "lymphoid neoplasm", "neoplasm of mature B-cells", "follicular lymphoma", "diffuse large B-cell lymphoma",
     "monoclonal gammopathy", "Waldenstrom macroglobulinemia", "B-cell chronic lymphocytic leukemia", "plasma cell myeloma",
     "marginal zone lymphoma", "mantle cell lymphoma", "lymphoplasmacytic lymphoma", "non-Hodgkin lymphoma", "Hodgkin's lymphoma", "Hodgkins lymphoma",
     "Hodgkin lymphoma", "T-cell non-Hodgkin lymphoma", "peripheral T-cell lymphoma", "extranodal nasal NK/T cell lymphoma", "cutaneous T-cell lymphoma",
     "mycosis fungoides", "B-cell non-Hodgkin lymphoma", "marginal zone B-cell lymphoma", "lymphoid leukemia",
     "chronic lymphocytic leukemia/small lymphocytic lymphoma", "leukemia", "lymphatic system disease", "mature T-cell and NK-cell non-Hodgkin lymphoma",
     "Burkitts lymphoma", "central nervous system non-hodgkin lymphoma", "nodal marginal zone lymphoma", "MALT lymphoma", "NK/T cell lymphoma"]
    def one(t):
        pg = 0; r = []
        while True:
            d = g('https://www.ebi.ac.uk/gwas/rest/api/v2/associations?size=200&page=%d&show_child_traits=true&efo_trait=%s' % (pg, urllib.parse.quote(t)))
            r += d.get('_embedded', {}).get('associations', [])
            if pg + 1 >= d['page']['totalPages']: return r
            pg += 1
    seen = {}
    with ThreadPoolExecutor(6) as ex:
        for t, r in zip(T, ex.map(one, T)):
            for a in r:
                if a.get('p_value') is not None and a['p_value'] < 5e-8: seen[a['association_id']] = a
            print(t, len(r), 'cum GWS', len(seen))
    w = open(f'{RES}/ref/gwas_catalog_lymphoid.tsv', 'w', encoding='utf8'); w.write('efo\treported\trsid\tchr\tpos\tp\tpmid\tauthor\taccession\n')
    for a in seen.values():
        rs = ';'.join(s['rs_id'] for s in a.get('snp_allele', []))
        for l in a.get('locations') or ['NA:NA']:
            c, p = (l.split(':') + ['NA'])[:2]
            w.write('\t'.join(map(str, [';'.join(e['efo_trait'] for e in a['efo_traits']), a.get('reported_trait', ''), rs, c, p, a['p_value'], a.get('pubmed_id', ''), a.get('first_author', ''), a['accession_id']])) + '\n')

# ---------- known_paper ----------
# Known loci from PMID 40883272 supplementary tables (GRCh37 -> GRCh38), P<5e-8 only. Output ref/known_paper.tsv
if STEP == 'known_paper':
    wb = openpyxl.load_workbook(f'{RES}/ref/PMID40883272/suppl/41408_2025_1351_MOESM2_ESM.xlsx', read_only=True); R = []
    def f(x):
        try: return float(x)
        except (TypeError, ValueError): return 1.
    NH = re.compile(r"non-hodgkin|chronic lymphocytic|follicular|large b.cell|marginal|waldenstrom|b-cell nhl|natural killer|central nervous|^malignant lymphoma$|^lymphoma$|^lymphocytic leukemia", re.I)
    for r in list(wb['STable 5'].iter_rows(values_only=True))[2:]:
        if r[2] and f(r[6]) < 5e-8: R.append((r[0], r[2], r[3], f(r[6]), str(r[8]), str(r[11]), 'S5', 'NHL/CLL' if NH.search(str(r[8])) else 'other lymphoid'))
    SUB = {'CLL', 'FL', 'DLBCL', 'MZL', 'LPL-WM', 'LPL_WM'}
    for t, cls in (('STable 6', None), ('STable 8', 'LN multi-trait')):
        for r in list(wb[t].iter_rows(values_only=True))[3:]:
            if r[2] and ':' in str(r[2]) and f(r[19]) < 5e-8: c, p = str(r[2]).split(':')[:2]; R.append((c, p, r[4], f(r[19]), str(r[1]), '40883272', t.replace('STable ', 'S'), cls or ('NHL/CLL' if r[1] in SUB else 'other lymphoid')))
    for r in list(wb['STable 9'].iter_rows(values_only=True))[3:]:
        if r[1] and ':' in str(r[1]) and min(f(r[6]), f(r[10])) < 5e-8: c, p = str(r[1]).split(':')[:2]; R.append((c, p, r[3], min(f(r[6]), f(r[10])), 'ASSET:' + str(r[4]), '40883272', 'S9', 'LN multi-trait'))
    # Single-subtype associations reaching P<5e-8 only after combination with PLCO + All of Us (STable 13; same UKB/MVP/FinnGen discovery data)
    for r in list(wb['STable 13'].iter_rows(values_only=True))[3:]:
        v = [x for x in r if x is not None]
        if len(v) > 12 and v[1] in SUB and f(v[12]) < 5e-8: c, p = str(v[5]).split(':')[:2]; R.append((c, p, v[4], f(v[12]), str(v[1]), '40883272', 'S13', 'NHL/CLL'))
    d = pd.DataFrame(R, columns=['chr', 'pos37', 'rsid', 'p', 'trait', 'pmid', 'table', 'cls']); d['chr'] = pd.to_numeric(d.chr, errors='coerce'); d['pos37'] = pd.to_numeric(d.pos37, errors='coerce'); d = d.dropna(subset=['chr', 'pos37']).astype({'chr': int, 'pos37': int})
    d['pos'] = lift(d.chr.values, d.pos37.values)[0]; print(len(d), 'unlifted', (d.pos < 0).sum()); d = d[d.pos > 0]; d.to_csv(f'{RES}/ref/known_paper.tsv', sep='\t', index=False); print(d.groupby(['table', 'cls']).size())

# ---------- known_studies ----------
# Ancestry / trait label of every reported study used for known-locus calls (GWAS Catalog REST v2, public accession queries).
if STEP == 'known_studies':
    k = pd.read_csv(f'{RES}/ref/gwas_catalog_lymphoid.tsv', sep='\t', dtype=str); q = pd.read_csv(f'{RES}/ref/known_paper.tsv', sep='\t', dtype=str)
    def g(u):
        for i in range(4):
            try: return json.load(urllib.request.urlopen(u, timeout=60))
            except Exception as e: x = e; time.sleep(2)
        return {'error': repr(x)}
    B = 'https://www.ebi.ac.uk/gwas/rest/api/v2/studies'
    def row(d): return dict(accession=d.get('accession_id'), pmid=str(d.get('pubmed_id')), trait=d.get('disease_trait'), ancestry=' | '.join(d.get('discovery_ancestry') or []), rep=' | '.join(d.get('replication_ancestry') or []), sample=d.get('initial_sample_size'))
    def acc(a): return [row(g(f'{B}/{a}'))]
    def pm(p): return [row(s) for s in (g(f'{B}?pubmed_id={p}&size=200').get('_embedded') or {}).get('studies', [])]
    with ThreadPoolExecutor(8) as e: R = [y for x in e.map(acc, sorted(k.accession.unique())) for y in x] + [y for x in e.map(pm, sorted(set(q.pmid) - set(k.pmid))) for y in x]
    R = pd.DataFrame(R).drop_duplicates(); R.to_csv(f'{RES}/ref/known_studies.tsv', sep='\t', index=False); print(len(R), R.accession.isna().sum(), 'pmids in paper table without catalog study:', sorted(set(q.pmid) - set(R.pmid)))

# ---------- tier, twas_only, subtype_known ----------
# Reported associations with disease tier
if STEP in ('tier', 'twas_only', 'subtype_known'):
    T = f'{RES}/interim/clump'; con = duckdb.connect(); con.execute('set threads=3')
    st = pd.read_csv(f'{RES}/ref/known_studies.tsv', sep='\t', dtype=str).dropna(subset=['accession']).drop_duplicates('accession').set_index('accession')
    k = known().reset_index(drop=True); k['trait'] = [st.trait.get(a) if isinstance(a, str) and a in st.index else l for a, l in zip(k.accession, k.lab)]; k['anc'] = [st.ancestry.get(a, '') if isinstance(a, str) else '' for a in k.accession]
    EASP = {'39707004', '23749188', '27470079', '31879220', '40465716'}   # studies with East Asian discovery samples not labelled through a Catalog accession
    k['eas'] = k.anc.fillna('').str.contains('East Asian') | k.pmid.isin(EASP)
    NHLS = {'FL', 'DLBCL', 'MZL', 'MCL', 'LPL-WM', 'LPL_WM', 'PTCL'}
    def tier(t, pmid):
        if pmid in ('36273105', '31407831', '28112199'): return 'D'
        if t.startswith('ASSET:'): s = set(t[6:].split(',')); return 'A' if s <= NHLS else 'B' if s == {'CLL'} else 'C' if s == {'HL'} else 'D' if s & (NHLS | {'CLL', 'HL'}) else 'O'
        if pmid == '40883272': return {'CLL': 'B', 'HL': 'C', 'MM': 'O', 'MGUS': 'O', 'MM-MGUS': 'O', 'Cell-P': 'D'}.get(t, 'A' if t in NHLS else None) or ('B' if t.startswith('Chronic lymphocytic') else 'C' if t.startswith('Hodgkin') else 'A' if re.match('Follicular|Diffuse|Marginal|Lymphoplasm', t) else 'O' if re.match('Multiple|Monoclonal', t) else 'D')
        if re.search('acute|b-cell lymphoblastic|myeloma|gammopathy|^Leukemia', t, re.I): return 'O'
        if re.search(r'non-hodgkin|nhl|follicular|large b|marginal|mantle|waldenstr|lymphoplasma|central nervous|nk/t|mycosis|t-cell|natural killer|mature b', t, re.I): return 'A'
        if re.search('hodgkin', t, re.I): return 'C'
        if re.search('chronic lymph|lymphocytic leuk|lymphoid leuk', t, re.I): return 'B'
        if re.search('lymphoma', t, re.I): return 'D'      # "malignant lymphoma"/"lymphoma": HL and NHL not separated
        return '?'
    k['tier'] = [tier(str(t), str(p)) for t, p in zip(k.trait, k.pmid)]; k.groupby(['tier', 'pmid', 'trait']).size().rename('n').reset_index().to_csv(f'{RES}/ref/known_tier_map.tsv', sep='\t', index=False); print(k.tier.value_counts().to_dict(), k[k.tier == '?'].trait.unique())
    ref = con.execute(f"select chr,pos,rsid,af_EUR,af_EAS from '{RES}/ref/ref1kg.parquet'").df()

# ---------- tier ----------
# Known / candidate-independent / new calls by r2 (not distance alone), and disease tier A-F, for every r2<0.1 index SNP (adjustments 4 and 5: reports searched within +-500 kb). usage: 03_known_novel_signals.py tier META ... -> loci/{META}_index_tiered.tsv, loci/{META}_loci_tiered.tsv. Old tables are not modified.
if STEP == 'tier':
    ALIAS = {'6:484476': 'rs147193201'}      # T/TCTAA deletion without rsID in the meta = rs147193201 (dbSNP 6:484477 CTAACT/CT; EAS frequency 0.0595 vs 0.0599)
    W = 500_000; byp = ref[ref.rsid.str.startswith('rs', na=False)]
    def ld(job):      # one plink call per chromosome and panel: all index SNPs x all reported SNPs
        tag, pop, ch, idx, cand = job; o = f'{T}/tier_{tag}_{pop}_{ch}'; open(o + '.txt', 'w').write('\n'.join(sorted(set(idx) | set(cand))) + '\n'); open(o + '.idx', 'w').write('\n'.join(sorted(set(idx))) + '\n')
        for e in ('.ld', '.frq'):
            if os.path.exists(o + e): os.remove(o + e)
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/{pop}', '--chr', str(ch), '--extract', o + '.txt', '--freq', '--r2', '--ld-snp-list', o + '.idx', '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0', '--memory', '2000', '--threads', '1', '--out', o], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        f = pd.read_csv(o + '.frq', sep=r'\s+') if os.path.exists(o + '.frq') else pd.DataFrame(dict(SNP=[], MAF=[])); d = pd.read_csv(o + '.ld', sep=r'\s+') if os.path.exists(o + '.ld') else pd.DataFrame(dict(SNP_A=[], SNP_B=[], R2=[]))
        return pop, ch, set(f[f.MAF > 0].SNP), dict(zip(zip(d.SNP_A, d.SNP_B), d.R2))
    CF = f'{RES}/ref/ensembl_r2_cache.json'; CA = json.load(open(CF)) if os.path.exists(CF) else {}
    TIER_NOTE = '依据 PMID 23047821：5633 例 B 细胞 NHL、7034 例对照，rs3789068 OR=1.21，P=2.21e-11，常见 B 细胞亚型效应相近；该研究是 67 个候选 SNP 的验证基因分型研究，不是全基因组扫描。本位点 I2=68%，随机效应 P=2.3e-4。'
    def run(t):
        src = f'{RES}/loci/{t}_loci_w500.tsv'; od = f'{RES}/loci'; L = pd.read_csv(src, sep='\t')
        if L.empty or 'chr' not in L: print(t, 'no loci'); return
        f = 'NHL_ALL' if t.startswith('NHL') or t == 'MRMEGA' else t; bc = 'NHL_ALL' if f == 'NHL_ALL' else t; I = []
        for r in L.itertuples():
            mh = r.region == 'MHC'; ids = [r.rsid if isinstance(r.rsid, str) else r.locus] + (r.other_index.split(';') if isinstance(r.other_index, str) and not mh else [])
            for j, s in enumerate(ids): I.append(dict(locus=r.locus, region=r.region, lead_gene=r.nearest_gene, index_snp=s, is_lead=j == 0, lpos=r.pos38, lchr=r.chr))
        I = pd.DataFrame(I); pc = {'NHL_EUR': 'NHL_EUR', 'NHL_EAS': 'NHL_EAS'}.get(t, bc); cols = [c for c in {'NHL_EUR', pc} if f == 'NHL_ALL' or c == pc]
        w = con.execute(f"select rsid,chr,pos," + ','.join(f'beta_{c},power(10,-nlp_{c}::double) P_{c}' for c in cols) + f" from '{RES}/meta/{f}_wide.parquet' where rsid in ({','.join(repr(s) for s in I.index_snp)}) or (chr::varchar||':'||pos::varchar) in ({','.join(repr(s) for s in I.index_snp)})").df()
        R = []
        for r in I.itertuples():
            m = w[(w.rsid == r.index_snp) | ((w.chr.astype(str) + ':' + w.pos.astype(str)) == r.index_snp)]
            if r.is_lead: m = m[m.pos == r.lpos] if (m.pos == r.lpos).any() else m
            if m.empty: R.append(dict(chr=r.lchr, pos=r.lpos)); continue
            R.append(m.sort_values(f'P_{pc}').iloc[0].drop('rsid').to_dict())
        I = pd.concat([I.drop(columns=['lpos', 'lchr']), pd.DataFrame(R)], axis=1).astype({'chr': int, 'pos': int}); I['index_snp'] = I.index_snp.replace(ALIAS); N = {}
        for r in I[I.region != 'MHC'].itertuples():
            x = k[(k.chr == r.chr) & ((k.pos - r.pos).abs() <= W)].copy(); q = byp[(byp.chr == r.chr) & byp.pos.isin(x.pos)].groupby('pos').rsid.apply(list).to_dict()
            x['cand'] = [sorted(set(re.findall(r'rs\d+', str(s))) | set(q.get(p, []))) for s, p in zip(x.rsid, x.pos)]; N[r.Index] = x
        J = [(t, pop, c, [r.index_snp for r in g.itertuples()], [y for r in g.itertuples() for z in N[r.Index].cand for y in z]) for c, g in I[I.region != 'MHC'].groupby('chr') for pop in ('EUR', 'EAS')]
        with ThreadPoolExecutor(4) as ex: res = {(p, c): (ok, d) for p, c, ok, d in ex.map(ld, J)}
        miss = sorted({(r.index_snp, y) for r in I[I.region != 'MHC'].itertuples() for c, p in zip(N[r.Index].cand, N[r.Index].pos) if not (r.index_snp in c or p == r.pos) and not (r.index_snp in res['EUR', r.chr][0] and any(y in res['EUR', r.chr][0] for y in c)) for y in c if r.index_snp.startswith('rs')})
        new = ['|'.join(p) for p in miss if '|'.join(p) not in CA]
        if new: CA.update({p: [None, None] for p in new}); json.dump(CA, open(CF, 'w'), indent=0); print('RUN 03_known_novel_signals.py geno_r2, then repeat: new pairs', new)
        O, D = [], []
        for r in I.itertuples():
            o = r._asdict(); o.pop('Index')
            if r.region == 'MHC': o.update(signal='MHC（单独说明）', tier='MHC'); O.append(o); continue
            x = N[r.Index]
            def r2(pop, c, p):
                if r.index_snp in c or p == r.pos: return 1.
                ok, d = res[pop, r.chr]; v = [d.get((r.index_snp, y), 0.) for y in c if y in ok and r.index_snp in ok]; return max(v) if v else np.nan
            x['r2_EUR'] = [r2('EUR', c, p) for c, p in zip(x.cand, x.pos)]; x['r2_EAS'] = [r2('EAS', c, p) if e or t == 'NHL_EAS' else np.nan for c, p, e in zip(x.cand, x.pos, x.eas)]
            def r2e(c, j=0): v = [CA.get(f'{r.index_snp}|{y}', [None, None])[j] for y in c]; v = [z for z in v if z is not None]; return max(v) if v else np.nan
            x['r2_source'] = np.where(x.r2_EUR.notna(), '1kg.v3 EUR', ''); e_ = [r2e(c) if pd.isna(z) else np.nan for c, z in zip(x.cand, x.r2_EUR)]; x.loc[pd.notna(e_), 'r2_source'] = 'Ensembl 1000G phase 3 genotypes'; x['r2_EUR'] = x.r2_EUR.fillna(pd.Series(e_, index=x.index, dtype=float))
            x['r2_EAS'] = [r2e(c, 1) if pd.isna(z) and (e or t == 'NHL_EAS') else z for c, z, e in zip(x.cand, x.r2_EAS, x.eas)]
            x['r2'] = x[['r2_EUR', 'r2_EAS']].max(axis=1); x['dist_kb'] = (x.pos - r.pos).abs() / 1000; D.append(x.assign(index_snp=r.index_snp)[['index_snp', 'rsid', 'chr', 'pos', 'dist_kb', 'trait', 'pmid', 'tier', 'eas', 'r2_EUR', 'r2_EAS', 'r2_source']])
            h = x[x.r2 >= .1]; un = x[x.r2.isna()]; ti = [y for y in 'ABCDO' if (h.tier == y).any()]
            if x.empty: sig, tt = '新位点（±500 kb 内无报道）', 'F'
            elif len(h): sig, tt = '已知信号', ti[0]
            elif len(un): sig, tt = '已知区域内，无法判断', 'E'
            else: sig, tt = '已知区域内候选独立信号', 'E'
            b = (h[h.tier == tt] if len(h) else x).sort_values('r2', ascending=False, na_position='last')
            fm = lambda z: '; '.join(f"{i.rsid} ({i.trait}; PMID {i.pmid}; r2={'NA' if pd.isna(i.r2) else format(i.r2, '.2f')}{' EAS' if pd.notna(i.r2_EAS) and not i.r2_EUR >= i.r2_EAS else ''}; {i.dist_kb:.0f} kb)" for i in z.drop_duplicates(['rsid', 'trait']).head(4).itertuples())
            o.update(signal=sig, tier=tt, tiers_r2ge0_1=''.join(ti), index_in_EUR_panel=r.index_snp in res['EUR', r.chr][0], n_reported_500kb=x.rsid.nunique(), n_r2_unknown=un.rsid.nunique(), max_r2=x.r2.max() if len(x) else np.nan, evidence=fm(b), unknown_reports=fm(un)); O.append(o)
        O = pd.DataFrame(O); O.to_csv(f'{od}/{t}_index_tiered.tsv', sep='\t', index=False, float_format='%.5g')
        if D: pd.concat(D).to_csv(f'{od}/{t}_reported_r2.tsv', sep='\t', index=False, float_format='%.4g')
        u = O[O.is_lead].set_index('locus'); S = L.copy()
        for c in ('signal', 'tier', 'tiers_r2ge0_1', 'max_r2', 'n_reported_500kb', 'n_r2_unknown', 'evidence', 'unknown_reports'): S[c] = S.locus.map(u[c]) if c in u else np.nan
        S['other_index_tiers'] = S.locus.map({l: '; '.join(f'{i.index_snp}:{i.tier}({i.signal})' for i in g.itertuples()) for l, g in O[~O.is_lead].groupby('locus')}); S['tier_note'] = np.where(S.rsid == 'rs6708784', TIER_NOTE, '') if t == 'NHL_ALL' else ''; S.to_csv(f'{od}/{t}_loci_tiered.tsv', sep='\t', index=False)
        O['gene'] = O.lead_gene.str.split(' ').str[0]; pd.set_option('display.width', 280, 'display.max_colwidth', 60, 'display.max_columns', 40); print('==', t, len(S), S.tier.value_counts().to_dict()); print(O[['locus', 'gene', 'index_snp', 'is_lead'] + [c for c in O if c.startswith('P_')] + ['signal', 'tier', 'tiers_r2ge0_1', 'max_r2', 'n_reported_500kb', 'n_r2_unknown']].to_string(), flush=True)
    for t in argv[1:]: run(t)

# ---------- geno_r2 ----------
# Exact EUR (n=503) / EAS (n=504) genotype r2 for pairs whose reported variant is absent from the local panel, from Ensembl REST 1000G phase 3 genotypes. Rewrites ref/ensembl_r2_cache.json: pair -> [r2_EUR, r2_EAS] (null = monomorphic or not genotyped).
if STEP == 'geno_r2':
    F = f'{RES}/ref/ensembl_r2_cache.json'; D = json.load(open(F)); ids = sorted({x for k in D for x in k.split('|')}); fam = {p: pd.read_csv(f'{SW}/1kg.v3/{p}.fam', sep=r'\s+', header=None)[1].tolist() for p in ('EUR', 'EAS')}
    def get(s):
        for i in range(6):
            try: d = json.load(urllib.request.urlopen(f'https://rest.ensembl.org/variation/human/{s}?content-type=application/json;genotypes=1', timeout=100)); break
            except Exception as e: err = e; time.sleep(3 * (i + 1))
        else: print(s, 'failed', err); return s, None
        return s, {g['sample'].split(':')[-1]: g['genotype'].replace('/', '|').split('|') for g in d.get('genotypes', []) if 'phase_3' in g['sample']}
    with ThreadPoolExecutor(4) as ex: G = dict(ex.map(get, ids))
    dos = {}
    for s, g in G.items():
        if not g: print(s, 'no genotypes'); continue
        n = Counter(a for v in g.values() for a in v); ref = n.most_common(1)[0][0]
        for p in fam: dos[s, p] = np.array([np.nan if x not in g else sum(a != ref for a in g[x]) for x in fam[p]], float)
        print(s, len(g), dict(n), {p: round(np.nanmean(dos[s, p]) / 2, 4) for p in fam})
    def r2(a, b, p):
        if (a, p) not in dos or (b, p) not in dos: return None
        x, y = dos[a, p], dos[b, p]; ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]; return None if len(x) < 100 or x.std() == 0 or y.std() == 0 else round(float(np.corrcoef(x, y)[0, 1]**2), 6)
    for k in D: D[k] = [r2(*k.split('|'), 'EUR'), r2(*k.split('|'), 'EAS')]; print(k, D[k])
    r = dos.get(('rs78456138', 'EUR')); json.dump(D, open(F, 'w'), indent=0)

# ---------- cojo ----------
# Exploratory COJO (GCTA 1.94.1 in WSL, NHL_EUR meta, 1000G phase 3 EUR n=503). Every index SNP other than the lead, plus tier-E ones. usage: 03_known_novel_signals.py cojo -> loci/cojo_conditional.tsv, loci/cojo_slct.tsv
if STEP == 'cojo':
    O = f'{RES}/interim/cojo'; os.makedirs(O, exist_ok=True); W = f'{RES}/meta/NHL_ALL_wide.parquet'; con = duckdb.connect(); con.execute('set threads=4')
    G = '/path/to/software/gcta-1.94.1-linux-kernel-4-x86_64/gcta64'; wp = lambda p: p      # map to a WSL path here if GCTA runs under WSL
    I = pd.concat([pd.read_csv(f'{RES}/loci/{m}_index_tiered.tsv', sep='\t').assign(src=m) for m in ('NHL_ALL', 'NHL_EUR', 'NFL', 'MRMEGA')])
    I = I[I.region != 'MHC']; sec = I[(~I.is_lead.astype(bool)) | (I.tier == 'E')].index_snp.unique().tolist(); allidx = I.index_snp.unique().tolist()
    rep = pd.concat([pd.read_csv(f'{RES}/{d}/{m}_reported_r2.tsv', sep='\t') for d, m in (('loci', 'NHL_ALL'), ('loci', 'NHL_EUR'), ('loci', 'NFL'))]); rep['pos'] = rep.pos.astype(int)
    q = lambda s: ','.join(repr(x) for x in s)
    c = con.execute(f"select rsid,chr,pos,a,b,af_NHL_EUR af,beta_NHL_EUR beta,se_NHL_EUR se,nlp_NHL_EUR nlp,nlp_NHL_ALL from '{W}' where rsid in ({q(sec)})").df()
    c = c.sort_values(['chr', 'pos']); reg = []; print('conditioned variants', len(c), set(sec) - set(c.rsid))
    for r in c.itertuples():
        if reg and reg[-1][0] == r.chr and r.pos - reg[-1][2] < 1_000_000: reg[-1][2] = r.pos
        else: reg.append([r.chr, r.pos, r.pos])
    def run(g):
        ch, a, b = g; t = f'{ch}_{a}'; C = duckdb.connect(); C.execute('set threads=2')
        d = C.execute(f"select rsid SNP, b A1, a A2, af_NHL_EUR freq, beta_NHL_EUR b, se_NHL_EUR se, power(10,-nlp_NHL_EUR::double) p, ncase_NHL_EUR nc from '{W}' where chr={ch} and pos between {a-1000000} and {b+1000000} and rsid like 'rs%' and isfinite(beta_NHL_EUR)").df().drop_duplicates('SNP', keep=False)
        d['N'] = (1 / (2 * d.freq * (1 - d.freq) * d.se**2)).round().astype(int); d['p'] = d.p.clip(1e-300)      # effective N implied by freq and SE (log-odds scale, Vp=1)
        d[['SNP', 'A1', 'A2', 'freq', 'b', 'se', 'p', 'N']].to_csv(f'{O}/{t}.ma', sep='\t', index=False); d.SNP.to_csv(f'{O}/{t}.ids', index=False, header=False)
        subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(ch), '--extract', f'{O}/{t}.ids', '--make-bed', '--memory', '2000', '--threads', '2', '--out', f'{O}/{t}'], stdout=subprocess.DEVNULL)
        def gcta(arg, out): 
            for e in ('.cma.cojo', '.jma.cojo'):
                if os.path.exists(f'{O}/{out}{e}'): os.remove(f'{O}/{out}{e}')
            x = subprocess.run(['wsl', '-d', 'Ubuntu', '--', G, '--bfile', wp(f'{O}/{t}'), '--cojo-file', wp(f'{O}/{t}.ma'), '--maf', '0.01', '--cojo-wind', '10000', '--threads', '2', *arg, '--out', wp(f'{O}/{out}')], capture_output=True); open(f'{O}/{out}.stdout', 'wb').write(x.stdout + x.stderr)
        gcta(['--cojo-slct', '--cojo-p', '5e-8'], t + '_slct'); S = pd.read_csv(f'{O}/{t}_slct.jma.cojo', sep='\t').assign(region=t) if os.path.exists(f'{O}/{t}_slct.jma.cojo') else pd.DataFrame()
        bim = set(pd.read_csv(f'{O}/{t}.bim', sep='\t', header=None)[1]); R = []; P = dict(zip(d.SNP, d.p)); ld = {}
        here = [s for s in allidx if s in P]; L = I[I.is_lead.astype(bool) & I.index_snp.isin(here)]
        for r in c[(c.chr == ch) & c.pos.between(a, b)].itertuples():
            src = I[I.index_snp == r.rsid]; lead = set(); 
            for x in src.itertuples(): lead |= set(I[(I.src == x.src) & (I.locus == x.locus) & I.is_lead.astype(bool)].index_snp)
            lead -= {r.rsid}; known = set(rep[(rep.chr == ch) & ((rep.pos - r.pos).abs() <= 500000)].rsid) - {r.rsid}; other = {s for s in here if P[s] < P.get(r.rsid, 1)} - {r.rsid}
            for nm, st in (('lead', lead), ('lead + all stronger index SNPs + reported SNPs', lead | other | known)):
                st = [s for s in st if s in bim]
                if not st or r.rsid not in bim: R.append(dict(snp=r.rsid, chr=ch, pos=r.pos, conditioned_on=nm, given=';'.join(st), note='SNP or conditioning set not in panel')); continue
                # prune the conditioning set (r2>0.9 among themselves) to keep COJO stable, strongest first
                st.sort(key=lambda s: P.get(s, 1)); k = f'{t}_{r.rsid}_{nm[:4]}{len(nm)}'; open(f'{O}/{k}.set', 'w').write('\n'.join(st + [r.rsid]) + '\n')
                subprocess.run([PLINK, '--bfile', f'{O}/{t}', '--extract', f'{O}/{k}.set', '--r2', 'square', '--write-snplist', '--threads', '1', '--memory', '1000', '--out', f'{O}/{k}'], stdout=subprocess.DEVNULL)
                m = pd.read_csv(f'{O}/{k}.ld', sep='\t', header=None).to_numpy(); n = [x.strip() for x in open(f'{O}/{k}.snplist')]; m = pd.DataFrame(m, n, n); keep = []
                for s in st:
                    if all(m.loc[s, z] < .9 for z in keep): keep.append(s)
                mx = m.loc[r.rsid, keep].max(); keep = [s for s in keep if m.loc[r.rsid, s] < .9]; open(f'{O}/{k}.cond', 'w').write('\n'.join(keep) + '\n')
                gcta(['--cojo-cond', wp(f'{O}/{k}.cond'), '--cojo-collinear', '0.95'], k); f = f'{O}/{k}.cma.cojo'; o = dict(snp=r.rsid, chr=ch, pos=r.pos, conditioned_on=nm, given=';'.join(keep), max_r2_with_given=mx)
                if os.path.exists(f):
                    y = pd.read_csv(f, sep='\t'); y = y[y.SNP == r.rsid]
                    if len(y): y = y.iloc[0]; o.update(effect_allele=y.refA, freq=y.freq, freq_1000G=y.freq_geno, beta=y.b, se=y.se, P=y.p, beta_cond=y.bC, se_cond=y.bC_se, P_cond=y.pC)
                R.append(o)
        return S, R
    with ThreadPoolExecutor(3) as ex: res = list(ex.map(run, reg))
    S = pd.concat([s for s, _ in res]); R = pd.DataFrame([x for _, r in res for x in r]); R = R.merge(I.drop_duplicates('index_snp').set_index('index_snp')[['tier']], left_on='snp', right_index=True, how='left')
    R.to_csv(f'{RES}/loci/cojo_conditional.tsv', sep='\t', index=False, float_format='%.5g'); S.to_csv(f'{RES}/loci/cojo_slct.tsv', sep='\t', index=False, float_format='%.5g')
    pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_colwidth', 60); print(R[[x for x in ('snp', 'tier', 'conditioned_on', 'given', 'max_r2_with_given', 'P', 'P_cond', 'beta', 'beta_cond', 'freq', 'freq_1000G', 'note') if x in R]].to_string()); print(S[['region', 'SNP', 'bp', 'freq', 'b', 'p', 'bJ', 'pJ', 'LD_r']].to_string())

# ---------- novelty_fetch ----------
# public re-check of the 12 second-tier loci. GWAS Catalog REST v2 by trait term (`catalog`), PubMed by gene + disease words (`pubmed`). Writes loci/novelty_review/catalog_hits.tsv, pubmed_hits.tsv
if STEP == 'novelty_fetch':
    O = f'{RES}/loci/novelty_review'
    def g(u):
        for i in range(4):
            try: return json.load(urllib.request.urlopen(u, timeout=40))
            except Exception as e: err = e; time.sleep(1.5 * (i + 1))
        return dict(error=repr(err))
    L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t'); L = L[L.tier.isin(list('BCDEF'))]; 
    # (gene-by-gene queries time out on the server, so the lymphoid trait terms are fetched afresh, any P the Catalog holds, and filtered by position here; no coordinates leave the machine)
    T = ["lymphoma", "lymphoid neoplasm", "neoplasm of mature B-cells", "B-cell neoplasm", "T-cell neoplasm", "follicular lymphoma", "diffuse large B-cell lymphoma", "monoclonal gammopathy", "Waldenstrom macroglobulinemia", "B-cell chronic lymphocytic leukemia", "marginal zone lymphoma", "marginal zone B-cell lymphoma", "nodal marginal zone lymphoma", "MALT lymphoma", "mantle cell lymphoma", "lymphoplasmacytic lymphoma", "non-Hodgkin lymphoma", "B-cell non-Hodgkin lymphoma", "T-cell non-Hodgkin lymphoma", "mature T-cell and NK-cell non-Hodgkin lymphoma", "peripheral T-cell lymphoma", "extranodal nasal NK/T cell lymphoma", "NK/T cell lymphoma", "cutaneous T-cell lymphoma", "mycosis fungoides", "Burkitts lymphoma", "central nervous system non-hodgkin lymphoma", "Hodgkins lymphoma", "chronic lymphocytic leukemia/small lymphocytic lymphoma", "lymphoid leukemia", "lymphatic system disease", "hematologic cancer", "hematopoietic and lymphoid cell neoplasm"]
    def one(t):
        pg, R = 0, []
        while True:
            d = g(f'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?size=200&page={pg}&show_child_traits=true&efo_trait={urllib.parse.quote(t)}')
            if 'error' in d: return t, R, d['error']
            R += d.get('_embedded', {}).get('associations', []); pg += 1
            if pg >= d['page']['totalPages']: return t, R, ''
    S = {}; err = []
    if 'catalog' in argv:
        with ThreadPoolExecutor(10) as ex:
            for t, R, e in ex.map(one, T):
                print(t, len(R), e, flush=True); S.update({a['association_id']: a for a in R}); err += [t] if e else []
        X = []
        for a in S.values():
            for l in a.get('locations') or []:
                c, p = (l.split(':') + ['0'])[:2]
                for r in L.itertuples():
                    if c == str(r.chr) and p.isdigit() and abs(int(p) - r.pos38) <= 5e5: X.append(dict(lead=r.rsid, nearest_gene=r.nearest_gene, tier=r.tier, loc=l, dist_kb=round((int(p) - r.pos38) / 1e3), rsid=';'.join(s['rs_id'] for s in a.get('snp_allele', [])), p=a['p_value'], efo='; '.join(x['efo_trait'] for x in a['efo_traits']), reported='; '.join(map(str, a.get('reported_trait') or [])), note=a.get('pvalue_description'), pmid=a.get('pubmed_id'), author=a.get('first_author'), accession=a['accession_id']))
        X = pd.DataFrame(X).sort_values(['lead', 'p']); X.to_csv(f'{O}/catalog_hits.tsv', sep='\t', index=False); print('associations', len(S), 'in regions', len(X), 'failed terms', err)
        raise SystemExit
    Q = {}
    E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'; P = []; GN = {'rs2234161': 'TNFRSF14 OR HVEM', 'rs34517439': 'DNAJB4 OR GIPC2 OR FUBP1', 'rs78456138': 'IFIH1', 'rs10804111': 'CASP8', 'rs4698932': 'TET2', 'rs4975538': 'TERT', 'rs3740286': 'FAS OR ACTA2', 'rs2640564': 'RPS26 OR ERBB3 OR IKZF4', 'rs653178': 'ATXN2 OR SH2B3 OR ALDH2', 'rs34972832': 'CLEC16A OR CIITA', 'rs40836': 'IL27 OR 16p11.2', 'rs72994964': 'CD70', 'rs56278785': 'NRROS OR PIGX OR 3q29', 'rs66867810': 'CCND3', 'rs9668139': 'LTBR OR TNFRSF1A'}
    for s, q in GN.items():
        t = f'({" OR ".join(x + "[tiab]" for x in q.split(" OR "))}) AND (lymphoma[tiab] OR lymphomas[tiab]) AND (genome-wide association[tiab] OR GWAS[tiab] OR susceptibility[tiab] OR "genetic predisposition"[tiab]) AND (risk[tiab] OR loci[tiab] OR locus[tiab] OR variant*[tiab])'
        d = g(E + 'esearch.fcgi?db=pubmed&retmode=json&retmax=60&term=' + urllib.parse.quote(t)); ids = d.get('esearchresult', {}).get('idlist', []); time.sleep(.4)
        if ids:
            z = g(E + 'esummary.fcgi?db=pubmed&retmode=json&id=' + ','.join(ids)).get('result', {}); time.sleep(.4)
            for i in ids: P.append(dict(lead=s, query=q, pmid=i, year=z.get(i, {}).get('pubdate', '')[:4], journal=z.get(i, {}).get('source'), title=z.get(i, {}).get('title')))
        else: P.append(dict(lead=s, query=q, title=d.get('error', 'no hit')))
    P = pd.DataFrame(P); P.to_csv(f'{O}/pubmed_hits.tsv', sep='\t', index=False); print(P.groupby('lead').size())

# ---------- novelty_subtypes ----------
# published single-subtype summary statistics on disk (PMID 40883272 for DLBCL, MZL and LPL/WM; FL and CLL from 05_subtypes.py; European) in the 12 second-tier regions: strongest P in +-500 kb and strongest P among variants with r2>=0.1 to our lead(s). -> loci/novelty_review/subtype_sumstats_check.tsv
if STEP == 'novelty_subtypes':
    O = f'{RES}/loci/novelty_review'; L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t'); L = L[L.tier.isin(list('BCDEF'))]; con = duckdb.connect(); con.execute("set threads=4; set memory_limit='6GB'"); R = []; T = f'{RES}/interim/clump'
    W = ' or '.join(f'(chr={r.chr} and pos between {r.pos38-500000} and {r.pos38+500000})' for r in L.itertuples()); ref = con.execute(f"select chr,pos,a,b,rsid from '{RES}/ref/ref1kg.parquet' where {W}").df(); LD = {}
    for r in L.itertuples():
        o = f'{T}/nov_{r.rsid}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--ld-snp', r.rsid, '--r2', '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.1', '--chr', str(r.chr), '--memory', '2000', '--threads', '2', '--out', o], stdout=subprocess.DEVNULL); d = pd.read_csv(o + '.ld', sep=r'\s+'); LD[r.rsid] = dict(zip(d.SNP_B, d.R2))
    pd.DataFrame([dict(lead=k, rsid=s, r2=v) for k, z in LD.items() for s, v in z.items()]).to_csv(f'{O}/r2ge0.1_EUR.tsv', sep='\t', index=False)
    for n in ['DLBCL_PUB', 'FL_META', 'MZL_PUB', 'LPLWM_PUB', 'CLL_META']:
        x = con.execute(f"select chr,pos,nlp from '{RES}/interim/qc/{n}.parquet' where {W}").df().merge(ref, on=['chr', 'pos'], how='left')
        for r in L.itertuples():
            g = x[(x.chr == r.chr) & ((x.pos - r.pos38).abs() <= 5e5)]; t = g.loc[g.nlp.idxmax()]; h = g[g.rsid.isin(LD[r.rsid])]; z = h.loc[h.nlp.idxmax()] if len(h) else None; R.append(dict(lead=r.rsid, gene=r.nearest_gene, tier=r.tier, gwas=n, top=t.rsid, top_P=10**-t.nlp, r2=LD[r.rsid].get(t.rsid, 0), LDtop=None if z is None else z.rsid, LDtop_P=np.nan if z is None else 10**-z.nlp))
    R = pd.DataFrame(R); R.to_csv(f'{O}/subtype_sumstats_check.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(R.pivot(index=['gene', 'tier', 'lead'], columns='gwas', values='LDtop_P').map('{:.1e}'.format).to_string()); print(R.pivot(index=['gene', 'tier', 'lead'], columns='gwas', values='top_P').map('{:.1e}'.format).to_string())

# ---------- twas_only ----------
# A-F grading of TWAS-only regions (rule 24): reported P<5e-8 lymphoid variants within +-500 kb of the best GWAS SNP, r2 in 1000G EUR.
if STEP == 'twas_only':
    for g, c, s in (('NFKB1/MANBA', 4, 'rs230520'),):
        p = int(ref[ref.rsid == s].pos.iloc[0]); w = con.execute(f"select chr,pos,a,b,beta_NHL_EUR,nlp_NHL_EUR,nlp_NHL_ALL,nlp_NHL_EAS from '{RES}/meta/NHL_ALL_wide.parquet' where chr={c} and pos between {p-1e6} and {p+1e6} order by nlp_NHL_EUR desc limit 3").df(); print(w.to_string())
        n = k[(pd.to_numeric(k.chr, errors='coerce') == c) & k.pos.between(p - 1e6, p + 1e6)].copy(); print(list(n.columns)); print('reported within 1 Mb', len(n)); r = 'rsid' if 'rsid' in n else 'snp'
        if len(n):
            o = f'{T}/twasonly_{c}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(c), '--r2', '--ld-snp', s, '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0', '--out', o], stdout=subprocess.DEVNULL, stdin=subprocess.DEVNULL); d = pd.read_csv(o + '.ld', sep=r'\s+').set_index('SNP_B').R2; n['r2'] = n[r].map(d); n['kb'] = (n.pos - p) / 1e3; n.to_csv(f'{RES}/twas/twas_only_reported.tsv', sep='\t', index=False); print(n[[r, 'kb', 'trait', 'pmid', 'tier', 'r2']].to_string())

# ---------- subtype_known ----------
# Subtype TWAS regions: reported lymphoid GWAS variants (P<5e-8) within +-500 kb of the gene.
if STEP == 'subtype_known':
    S = pd.read_csv(f'{RES}/twas/subtype_significant.tsv', sep='\t'); k['c'] = pd.to_numeric(k.chr, errors='coerce').fillna(0).astype(int).astype(str)
    S['n_reported_CLL_500kb'] = [int(((k.c == str(r.CHR)) & k.pos.between(r.P0 - 5e5, r.P0 + 5e5) & (k.tier == 'B')).sum()) for r in S.itertuples()]; S['n_reported_any_500kb'] = [int(((k.c == str(r.CHR)) & k.pos.between(r.P0 - 5e5, r.P0 + 5e5) & (k.tier != 'O')).sum()) for r in S.itertuples()]
    S.to_csv(f'{RES}/twas/subtype_significant.tsv', sep='\t', index=False); print(S[['subtype', 'gene', 'tissue', 'CHR', 'n_reported_CLL_500kb', 'n_reported_any_500kb']].drop_duplicates(['subtype', 'gene']).to_string())
