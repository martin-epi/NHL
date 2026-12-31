"""Direction of the genetic evidence versus direction of drug action (rule 167).
Output: druggable_pilot/direction_check.tsv"""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from config import *

OUT = f'{RES}/druggable_pilot'
DL = pd.read_csv(f'{RES}/geneprio/drug_lookup_submission.tsv', sep='\t').fillna('')
DOWN = re.compile(r'inhibitor|antagonist|blocker|negative|inverse agonist|degrader|suppress|down', re.I)
UP = re.compile(r'\bagonist|activator|positive|opener|stimulat|inducer|stabilis|stabiliz', re.I)

def act(a):
    a = str(a)
    if UP.search(a) and not DOWN.search(a): return '提高活性'
    if DOWN.search(a): return '降低活性'
    return '未定'

DL['药物方向'] = DL.action.map(act)
# genetic direction: higher expression, higher risk -> decrease activity; lower expression, higher risk -> increase activity
def need(d):
    d = str(d)
    if '表达↑ 风险↑' in d: return '降低活性'
    if '表达↓ 风险↑' in d: return '提高活性'
    return '未定'
DL['遗传提示的方向'] = DL.genetic_direction.map(need)
def cmp(r):
    if r.药物方向 == '未定' or r.遗传提示的方向 == '未定': return '无法判断'
    return '一致' if r.药物方向 == r.遗传提示的方向 else '不一致'
DL['方向对照'] = DL.apply(cmp, axis=1)
DL = DL[DL.drug != '无记录']
DL.to_csv(f'{OUT}/direction_check.tsv', sep='\t', index=False)
P = DL.pivot_table(index='gene', columns='方向对照', values='drug', aggfunc='nunique').fillna(0).astype(int)
P['遗传提示的方向'] = DL.groupby('gene').遗传提示的方向.first()
P['遗传方向'] = DL.groupby('gene').genetic_direction.first()
P.to_csv(f'{OUT}/direction_summary.tsv', sep='\t')
print(P.to_string())
print('\n不一致的基因-药物（去掉可疑映射）：')
x = DL[(DL.方向对照 == '不一致') & (~DL.suspect_mapping.astype(str).str.upper().eq('TRUE'))]
print(x[['gene', 'genetic_direction', 'drug', 'action', 'phase', 'source']].to_string())
