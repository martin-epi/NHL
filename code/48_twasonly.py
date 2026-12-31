"""A-F grading of TWAS-only regions (rule 24): reported P<5e-8 lymphoid variants within +-500 kb of the best GWAS SNP, r2 in 1000G EUR."""
import subprocess, pandas as pd, duckdb, os
src = open('31_tier.py', encoding='utf8').read().split("import sys; from concurrent.futures")[0]; exec(src)
for g, c, s in (('NFKB1/MANBA', 4, 'rs230520'),):
    p = int(ref[ref.rsid == s].pos.iloc[0]); w = con.execute(f"select chr,pos,a,b,beta_NHL_EUR,nlp_NHL_EUR,nlp_NHL_ALL,nlp_NHL_EAS from '{RES}/meta/NHL_ALL_wide.parquet' where chr={c} and pos between {p-1e6} and {p+1e6} order by nlp_NHL_EUR desc limit 3").df(); print(w.to_string())
    n = k[(pd.to_numeric(k.chr, errors='coerce') == c) & k.pos.between(p - 1e6, p + 1e6)].copy(); print(list(n.columns)); print('reported within 1 Mb', len(n)); r = 'rsid' if 'rsid' in n else 'snp'
    if len(n):
        o = f'{T}/twasonly_{c}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--chr', str(c), '--r2', '--ld-snp', s, '--ld-window-kb', '1000', '--ld-window', '99999', '--ld-window-r2', '0', '--out', o], stdout=subprocess.DEVNULL, stdin=subprocess.DEVNULL); d = pd.read_csv(o + '.ld', sep=r'\s+').set_index('SNP_B').R2; n['r2'] = n[r].map(d); n['kb'] = (n.pos - p) / 1e3; n.to_csv(f'{RES}/twas/twas_only_reported.tsv', sep='\t', index=False); print(n[[r, 'kb', 'trait', 'pmid', 'tier', 'r2']].to_string())
