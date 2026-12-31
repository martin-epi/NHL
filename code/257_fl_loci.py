"""loci of current FL / rebuilt FL with the same rule. usage: 257_fl_loci.py current|rebuilt|current_shared"""
import sys, duckdb, pandas as pd
from config import *
import loci_lib as L
O = f'{RES}/fl_rebuilt'; L.TMP = f'{O}/clump'; w = sys.argv[1]; n = 'nlp' if w == 'rebuilt' else 'n_o'; f = " and source='both'" if w == 'current_shared' else ''
d = duckdb.connect().execute(f"select chr,pos,rsid,a,b,{n} nlp_t,* exclude(chr,pos,rsid,a,b) from '{O}/fl_meta_wide.parquet' where {n}>5{f} order by chr,pos,a,b").df(); d['nlp_rebuilt'] = d.nlp; d['nlp'] = d.nlp_t
x = L.annotate(L.clump(d.drop(columns='nlp_t'), 'EUR', 'FL_'+w)); x.to_csv(f'{O}/loci_{w}.tsv', sep='\t', index=False, float_format='%.6g'); pd.set_option('display.width', 250); print(w, len(x)); print(x[['chr','pos','rsid','nearest_gene','nlp','n_o','n_f','n_u','nlp_rebuilt','b_o','b_f','b_u','P_het','n_sig','region','source','known_class']].to_string())
