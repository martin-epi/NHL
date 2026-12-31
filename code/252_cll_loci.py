"""loci of the CLL meta before/after adding PLCO, same rule (loci_lib.clump). usage: 252_cll_loci.py before|after"""
import sys, duckdb, pandas as pd
from config import *
import loci_lib as L
L.TMP = f'{RES}/cll_plus_plco/clump'; w = sys.argv[1]; b, s, n = ('beta_existing', 'se_existing', 'nlp_existing') if w == 'before' else ('beta', 'se', 'nlp')
d = duckdb.connect().execute(f"select chr,pos,rsid,a,b,{n} nlp,{b} beta_t,{s} se_t,af_existing,beta_existing,se_existing,nlp_existing,beta_plco,se_plco,P_plco,P_het,I2,source,low_mac from '{RES}/cll_plus_plco/cll_meta_wide.parquet' where {n}>5 order by chr,pos,a,b").df()
x = L.annotate(L.clump(d, 'EUR', 'CLL_'+w)); x.to_csv(f'{RES}/cll_plus_plco/loci_{w}.tsv', sep='\t', index=False, float_format='%.6g'); print(w, len(x), x[['chr','pos','rsid','nearest_gene','nlp','n_sig','region','source','known_class']].to_string())
