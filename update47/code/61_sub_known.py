"""Subtype TWAS regions: reported lymphoid GWAS variants (P<5e-8) within +-500 kb of the gene."""
from config import *
src = open(f'{RES}/code/31_tier.py', encoding='utf8').read().split("import sys; from concurrent.futures")[0]; exec(src)
S = pd.read_csv(f'{U}/twas/subtype_significant.tsv', sep='\t'); k['c'] = pd.to_numeric(k.chr, errors='coerce').fillna(0).astype(int).astype(str)
S['n_reported_CLL_500kb'] = [int(((k.c == str(r.CHR)) & k.pos.between(r.P0 - 5e5, r.P0 + 5e5) & (k.tier == 'B')).sum()) for r in S.itertuples()]; S['n_reported_any_500kb'] = [int(((k.c == str(r.CHR)) & k.pos.between(r.P0 - 5e5, r.P0 + 5e5) & (k.tier != 'O')).sum()) for r in S.itertuples()]
S.to_csv(f'{U}/twas/subtype_significant.tsv', sep='\t', index=False); print(S[['subtype', 'gene', 'tissue', 'CHR', 'n_reported_CLL_500kb', 'n_reported_any_500kb']].drop_duplicates(['subtype', 'gene']).to_string())
