"""(rule 135): instruments with vs without the per-variant N filter. Writes autoimmune_mr/t1d_noNfilter/instrument_changes.tsv, key_variants.tsv"""
import subprocess, duckdb, numpy as np, pandas as pd
from config import *
O = f'{RES}/autoimmune_mr'; D = f'{O}/t1d_noNfilter'; I = f'{RES}/interim/aimr'; r = lambda p: pd.read_csv(p, sep='\t'); q = lambda x: x[x.direction == 'forward']; A = q(r(f'{O}/instruments.tsv')); A = A[A.disease == 'T1D']; B = q(r(f'{D}/instruments.tsv')); con = duckdb.connect()
k = "(rsid in ('rs2476601','rs3184504','rs689','rs3842753') or (chr=11 and pos between 1900000 and 2400000) or (chr=1 and pos between 113000000 and 114600000) or (chr=12 and pos between 110900000 and 112000000))"
Z = con.execute(f"select n.*, f.rsid is not null in_filtered from '{I}/T1D_noN.parquet' n left join '{I}/T1D.parquet' f using(chr,pos,a,b) where {k.replace('rsid','n.rsid').replace('chr=','n.chr=').replace('pos ','n.pos ')} and n.p<5e-8").df() if False else con.execute(f"select * from '{I}/T1D_noN.parquet' where {k} and p<5e-8 order by abs(z) desc").df(); F = set(con.execute(f"select rsid from '{I}/T1D.parquet' where {k}").df().rsid)
ids = sorted(set(A.rsid) | set(B.rsid) | {'rs2476601', 'rs3184504', 'rs689', 'rs3842753'}); open(f'{I}/clump/cmp.txt', 'w').write('\n'.join(ids)); subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--extract', f'{I}/clump/cmp.txt', '--r2', '--ld-window-kb', '10000', '--ld-window', '99999', '--ld-window-r2', '0', '--memory', '2000', '--out', f'{I}/clump/cmp'], stdout=subprocess.DEVNULL)
L = pd.read_csv(f'{I}/clump/cmp.ld', sep=r'\s+'); d = {}
for x in L.itertuples(): d[(x.SNP_A, x.SNP_B)] = d[(x.SNP_B, x.SNP_A)] = x.R2
sa, sb = set(A.rsid), set(B.rsid); F2 = set(con.execute("select rsid from '%s/T1D.parquet' where rsid in (%s)" % (I, ','.join(repr(s) for s in sb | sa))).df().rsid); R = []
for x in B[~B.rsid.isin(sa)].itertuples():
    n = [(d.get((x.rsid, y.rsid), 0), y.rsid) for y in A[(A.chr == x.chr) & ((A.pos - x.pos).abs() < 1e7) & ~A.rsid.isin(sb)].itertuples()]; m = max(n, default=(0, None)); R.append(dict(change='新增' if m[0] < .1 else '替换原工具', rsid=x.rsid, chr=x.chr, pos=x.pos, px=x.px, status=x.status, was_removed_by_N_filter=x.rsid not in F2, replaces=m[1] if m[0] >= .1 else None, r2=m[0] if m[0] >= .1 else None, beta_T1D=x.bx, beta_NHL=getattr(x, 'by'), se_NHL=x.sy, shared_region=x.shared_region))
for x in A[~A.rsid.isin(sb)].itertuples():
    m = max([(d.get((x.rsid, y.rsid), 0), y.rsid) for y in B[(B.chr == x.chr) & ((B.pos - x.pos).abs() < 1e7)].itertuples()], default=(0, None)); R.append(dict(change='不再入选', rsid=x.rsid, chr=x.chr, pos=x.pos, px=x.px, status=x.status, replaces=m[1], r2=m[0], beta_T1D=x.bx, beta_NHL=getattr(x, 'by'), se_NHL=x.sy, shared_region=x.shared_region))
R = pd.DataFrame(R).sort_values(['chr', 'pos']); R.to_csv(f'{D}/instrument_changes.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(R.to_string()); print('common', len(sa & sb))
for n, g in Z.groupby('chr'): print('chr', n); print(g[['rsid', 'pos', 'p', 'z', 'af']].head(4).to_string())
print(B[(B.chr.isin([1, 11, 12])) & (B.pos.between(1.9e6, 2.4e6) | B.pos.between(110.9e6, 114.6e6))][['rsid', 'chr', 'pos', 'px', 'status', 'bx', 'by', 'sy', 'fx', 'fy']]); print({s: s in F for s in ('rs2476601', 'rs3184504', 'rs689', 'rs3842753')})
for s in ('rs2476601', 'rs3184504', 'rs689', 'rs3842753'): print(s, 'IV' if s in sb else 'no', sorted([(round(v, 4), b) for (a, b), v in d.items() if a == s and b in sb], reverse=True)[:3])
