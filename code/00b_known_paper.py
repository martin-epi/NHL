"""Known loci from PMID 40883272 supplementary tables (GRCh37 -> GRCh38), P<5e-8 only. Output ref/known_paper.tsv"""
import openpyxl, re, pandas as pd
from config import RES
from lift import lift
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
