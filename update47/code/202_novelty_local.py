"""published single-subtype summary statistics on disk (GCST90624738-48, PMID 40883272; European) in the 12 second-tier regions: strongest P in +-500 kb and strongest P among variants with r2>=0.1 to our lead(s). -> loci/novelty_review/subtype_sumstats_check.tsv"""
import subprocess, duckdb, numpy as np, pandas as pd
from config import *
O = f'{U}/loci/novelty_review'; L = pd.read_csv(f'{RES}/loci/NHL_ALL_loci_tiered.tsv', sep='\t'); L = L[L.tier.isin(list('BCDEF'))]; con = duckdb.connect(); con.execute("set threads=4; set memory_limit='6GB'"); R = []; T = f'{U}/interim/clump'
W = ' or '.join(f'(chr={r.chr} and pos between {r.pos38-500000} and {r.pos38+500000})' for r in L.itertuples()); ref = con.execute(f"select chr,pos,a,b,rsid from '{RES}/ref/ref1kg.parquet' where {W}").df(); LD = {}
for r in L.itertuples():
    o = f'{T}/nov_{r.rsid}'; subprocess.run([PLINK, '--bfile', f'{SW}/1kg.v3/EUR', '--ld-snp', r.rsid, '--r2', '--ld-window-kb', '500', '--ld-window', '99999', '--ld-window-r2', '0.1', '--chr', str(r.chr), '--memory', '2000', '--threads', '2', '--out', o], stdout=subprocess.DEVNULL); d = pd.read_csv(o + '.ld', sep=r'\s+'); LD[r.rsid] = dict(zip(d.SNP_B, d.R2))
pd.DataFrame([dict(lead=k, rsid=s, r2=v) for k, z in LD.items() for s, v in z.items()]).to_csv(f'{O}/r2ge0.1_EUR.tsv', sep='\t', index=False)
for n in ['DLBCL_PUB', 'FL_U47', 'MZL_PUB', 'LPLWM_PUB', 'CLL_U47']:
    x = con.execute(f"select chr,pos,nlp from '{U if n in NEFF47 else RES}/interim/qc/{n}.parquet' where {W}").df().merge(ref, on=['chr', 'pos'], how='left')
    for r in L.itertuples():
        g = x[(x.chr == r.chr) & ((x.pos - r.pos38).abs() <= 5e5)]; t = g.loc[g.nlp.idxmax()]; h = g[g.rsid.isin(LD[r.rsid])]; z = h.loc[h.nlp.idxmax()] if len(h) else None; R.append(dict(lead=r.rsid, gene=r.nearest_gene, tier=r.tier, gwas=n, top=t.rsid, top_P=10**-t.nlp, r2=LD[r.rsid].get(t.rsid, 0), LDtop=None if z is None else z.rsid, LDtop_P=np.nan if z is None else 10**-z.nlp))
R = pd.DataFrame(R); R.to_csv(f'{O}/subtype_sumstats_check.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(R.pivot(index=['gene', 'tier', 'lead'], columns='gwas', values='LDtop_P').map('{:.1e}'.format).to_string()); print(R.pivot(index=['gene', 'tier', 'lead'], columns='gwas', values='top_P').map('{:.1e}'.format).to_string())
