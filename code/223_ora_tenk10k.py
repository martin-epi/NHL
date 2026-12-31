"""rule 45 gene choice with TenK10K instead of OneK1K as the single-cell evidence, all loci, same code as 86_genes.py (selection and ORA part). Baseline run first: must reproduce the stored files.
-> interim/annot/ora_tenk10k/{old,no_single_cell,tenk10k}_{priority,ora}.tsv; nothing in geneprio/ is written. Comparison printed and saved."""
import os, sys, io, contextlib, pandas as pd
from config import *
O = f'{RES}/interim/annot/ora_tenk10k'; os.makedirs(O, exist_ok=True); src = open('86_genes.py', encoding='utf8').read().split('# HPA')[0]; k = "E = E[(E.panel == '主要') & (E.PP4 >= .8)]"; assert src.count(k) == 1
d = pd.read_csv(f'{RES}/twas/tenk10k_coloc_all.tsv.gz', sep='\t'); d = d[d.panel.str.startswith('主要') & (d.covers_lead == 1) & (d.PP4 >= .8)].assign(panel='主要', study=lambda z: 'TenK10K ' + z.celltype)[['region', 'gene', 'study', 'panel', 'PP4', 'PP4_p5e6']]
def run(n, pre):
    s = src.replace(k, pre + '\n' + k).replace("f'{RES}/geneprio/priority_gene_per_locus.tsv'", f"'{O}/{n}_priority.tsv'").replace("f'{RES}/geneprio/ora.tsv'", f"'{O}/{n}_ora.tsv'"); assert 'geneprio/ora.tsv' not in s and 'geneprio/priority_gene' not in s; g = {'TENK': d}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, n, 'exec'), g)
    return pd.read_csv(f'{O}/{n}_priority.tsv', sep='\t').set_index('locus'), pd.read_csv(f'{O}/{n}_ora.tsv', sep='\t')
no = "E = E[~E.study.str.contains('OneK1K')]"; P0, R0 = run('old', ''); P1, R1 = run('no_single_cell', no); P2, R2 = run('tenk10k', no + '\nE = pd.concat([E, TENK], ignore_index=True)')
A = pd.read_csv(f'{RES}/geneprio/priority_gene_per_locus.tsv', sep='\t').set_index('locus'); B = pd.read_csv(f'{RES}/geneprio/ora.tsv', sep='\t')
print('baseline = stored? genes', (A.priority_gene == P0.priority_gene).all(), 'rule', (A.rule == P0['rule']).all(), 'all_genes', [(i, a, b) for i, a, b in zip(A.index, A.all_genes, P0.all_genes) if set(a.split(';')) != set(b.split(';'))], 'ORA', B.shape, R0.shape)
m = B.merge(R0, on=['list', 'SET']); print('ORA rows', len(m), 'max |dP|', (m.P_x - m.P_y).abs().max())
for n, P in (('without single-cell', P1), ('TenK10K', P2)): print('==', n); print('priority gene changes:', [(i, a, b, r0, r1) for i, a, b, r0, r1 in zip(P0.index, P0.priority_gene, P.priority_gene, P0['rule'], P['rule']) if a != b]); print('rule step changes, same gene:', [(i, a, r0, r1) for i, a, b, r0, r1 in zip(P0.index, P0.priority_gene, P.priority_gene, P0['rule'], P['rule']) if a == b and r0 != r1]); print('all_genes +/-:', [(i, sorted(set(b.split(';')) - set(a.split(';'))), sorted(set(a.split(';')) - set(b.split(';')))) for i, a, b in zip(P0.index, P0.all_genes, P.all_genes) if set(a.split(';')) != set(b.split(';'))])
for l in ('priority_one_per_locus', 'all_supported_genes'):
    a, b = (r[r.list == l].set_index('SET') for r in (R0, R2)); sa, sb = set(a[a.P_bonf < .05].index), set(b[b.P_bonf < .05].index); print(l, 'n genes', a.n_list.iloc[0], '->', b.n_list.iloc[0], 'Bonferroni', len(sa), '->', len(sb), 'FDR<.05', (a.FDR < .05).sum(), '->', (b.FDR < .05).sum(), 'lost', [(x, a.P_bonf[x], b.P_bonf.get(x)) for x in sa - sb], 'gained', [(x, a.P_bonf.get(x), b.P_bonf[x]) for x in sb - sa])
print(d.sort_values(['region', 'PP4']).to_string())
