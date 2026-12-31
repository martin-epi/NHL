"""univariate LDSC (04_ldsc.py implementation) for one column pair. usage: 259_fl_ldsc.py rebuilt|current"""
import sys, json, importlib, duckdb
from config import *
w = sys.argv[1]; b, s, N = {'rebuilt': ('beta','se',7859.57), 'current': ('b_o','s_o',6889.87)}[w]; M4 = importlib.import_module('04_ldsc'); L, M = M4.ld('EUR'); con = duckdb.connect(); con.register('L', L); O = f'{RES}/fl_rebuilt'
d = con.execute(f"select ({b}/{s})^2 chi, L2, w from '{O}/fl_meta_wide.parquet' p join L on p.rsid=L.SNP where isfinite({b}) and length(a)=1 and length(b)=1 and not (chr=6 and pos between 25000000 and 34000000) order by chr,pos").df(); d = d[d.chi < 80]
a, sa, h, sh = M4.ldsc(d.chi.values, d.L2.values, d.w.values, N, M); r = dict(n=len(d), mean_chi2=float(d.chi.mean()), intercept=float(a), intercept_se=float(sa), h2=float(h), h2_se=float(sh), h2_z=float(h/sh)); json.dump(r, open(f'{O}/ldsc_{w}.json','w'), indent=1); print(w, r)
