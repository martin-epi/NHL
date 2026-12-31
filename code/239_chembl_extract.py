"""Extract the required tables from the ChEMBL 37 MySQL dump without building a database (rule 168).
usage: tar -xOzf ... | python 239_chembl_extract.py   (SQL text on stdin)
Output: results/interim/chembl37/<table>.tsv.gz"""
import os, sys, re, gzip, io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

OUT = f'{RES}/interim/chembl37'
os.makedirs(OUT, exist_ok=True)
WANT = ['drug_indication', 'drug_mechanism', 'molecule_dictionary', 'target_dictionary',
        'target_components', 'component_sequences']
cols, fh, nrow = {}, {}, {t: 0 for t in WANT}

def parse_values(s):
    """Parse the (...),(...) after INSERT ... VALUES into a list of lists."""
    out, cur, buf, q, esc, depth = [], [], [], False, False, 0
    for ch in s:
        if esc:
            buf.append(ch); esc = False; continue
        if ch == '\\' and q:
            esc = True; continue
        if ch == "'":
            q = not q; continue
        if q:
            buf.append(ch); continue
        if ch == '(':
            depth += 1
            if depth == 1: cur, buf = [], []
            continue
        if ch == ')':
            depth -= 1
            if depth == 0:
                cur.append(''.join(buf)); out.append(cur); cur, buf = [], []
            continue
        if ch == ',' and depth == 1:
            cur.append(''.join(buf)); buf = []
            continue
        if depth == 1:
            buf.append(ch)
    return out

cre = re.compile(r'^CREATE TABLE `?(\w+)`?', re.I)
col = re.compile(r'^\s*`(\w+)`')
ins = re.compile(r'^INSERT INTO `?(\w+)`? VALUES ', re.I)
cur_tab = None
for ln in sys.stdin:
    m = cre.match(ln)
    if m:
        cur_tab = m.group(1)
        if cur_tab in WANT: cols[cur_tab] = []
        continue
    if cur_tab in cols and ln.startswith(('  `', '\t`', ' `')):
        c = col.match(ln)
        if c: cols[cur_tab].append(c.group(1))
        continue
    if ln.startswith(')') and cur_tab in cols:
        t = cur_tab
        fh[t] = gzip.open(f'{OUT}/{t}.tsv.gz', 'wt', encoding='utf-8', newline='')
        fh[t].write('\t'.join(cols[t]) + '\n')
        print(t, len(cols[t]), 'cols:', cols[t][:12], flush=True)
        cur_tab = None
        continue
    m = ins.match(ln)
    if m and m.group(1) in fh:
        t = m.group(1)
        for row in parse_values(ln[m.end():]):
            fh[t].write('\t'.join(x.replace('\t', ' ').replace('\n', ' ') for x in row) + '\n')
            nrow[t] += 1
for t, f in fh.items(): f.close()
print('行数：', {k: v for k, v in nrow.items() if v}, flush=True)
