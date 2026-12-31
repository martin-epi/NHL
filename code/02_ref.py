"""1000G phase3 reference (GRCh37 plink panels) -> table keyed on GRCh38 with allele frequency per ancestry."""
import duckdb, numpy as np, pandas as pd
from config import *
from lift import lift
con = duckdb.connect(); con.execute("set memory_limit='10GB'")
q = []
for p in ['EUR', 'EAS', 'AFR']:
    b = con.execute(f"""select column0 chr, column1 rsid, column3 pos, column4 a1, column5 a2 from
        read_csv('{SW}/1kg.v3/{p}.bim', delim='\t', header=false, all_varchar=true)""").fetch_arrow_table()
    f = pd.read_csv(f'{RES}/ref/{p}.frq', sep=r'\s+', usecols=['SNP', 'A1', 'A2', 'MAF'], dtype={'SNP': str, 'A1': str, 'A2': str}, keep_default_na=False)
    assert len(f) == b.num_rows
    d = b.to_pandas(); assert (d.rsid.values == f.SNP.values).all()
    sw = d.a1.values != f.A1.values      # plink re-labels A1 as the minor allele; take the pair as written in .frq
    assert (((d.a1.values == f.A2.values) & (d.a2.values == f.A1.values)) | ~sw).all(); print(p, 'A1/A2 swapped by plink', sw.sum())
    d['a1'], d['a2'] = f.A1.values, f.A2.values; f['MAF'] = pd.to_numeric(f.MAF, errors='coerce')
    d['maf'] = f.MAF.values; con.register('d', d)
    con.execute(f"""create table t{p} as select chr::INT chr, pos::BIGINT pos37, rsid, least(a1,a2) a, greatest(a1,a2) b,
        case when a1>a2 then maf else 1-maf end af from d where try_cast(chr as INT) between 1 and 22
        qualify count(*) over (partition by chr,pos,least(a1,a2),greatest(a1,a2))=1""")
    print(p, con.execute(f'select count(*) from t{p}').fetchone(), flush=True)
u = con.execute("""select chr,pos37,a,b,any_value(rsid) rsid, max(af) filter (p='EUR') af_EUR, max(af) filter (p='EAS') af_EAS,
   max(af) filter (p='AFR') af_AFR from (select *,'EUR' p from tEUR union all select *,'EAS' from tEAS union all select *,'AFR' from tAFR)
   group by all""").df()
u['pos'], st = lift(u.chr.values, u.pos37.values)
u['strand'] = st
print('total', len(u), 'unlifted', (u.pos < 0).sum(), 'minus strand', (st < 0).sum())
u = u[u.pos > 0]
con.register('u', u)
con.execute(f"""copy (select chr,pos,pos37,rsid, case when strand>0 then a else least(ca,cb) end a, case when strand>0 then b else greatest(ca,cb) end b,
   case when strand>0 or (ca<cb) then af_EUR else 1-af_EUR end af_EUR, case when strand>0 or (ca<cb) then af_EAS else 1-af_EAS end af_EAS,
   case when strand>0 or (ca<cb) then af_AFR else 1-af_AFR end af_AFR
   from (select *, translate(a,'ACGT','TGCA') ca, translate(b,'ACGT','TGCA') cb from u) where strand>0 or (length(a)=1 and length(b)=1)
   qualify count(*) over (partition by chr,pos,
       case when strand>0 then a else least(ca,cb) end, case when strand>0 then b else greatest(ca,cb) end)=1)
   to '{RES}/ref/ref1kg.parquet' (format parquet, compression zstd)""")
print(con.execute(f"select count(*) from '{RES}/ref/ref1kg.parquet'").fetchone())
