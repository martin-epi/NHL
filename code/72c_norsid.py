"""Variants of the set without rsID: VEP by GRCh38 coordinate and allele, hg19 position through the Ensembl map service. Adds them to vep.json (key chr:pos:a:b) and varset.tsv."""
import json, urllib.request, pandas as pd
from config import *
A = f'{RES}/interim/annot'; T = pd.read_csv(f'{A}/varset.tsv', sep='\t'); J = json.load(open(f'{A}/vep.json')); H = {'Accept': 'application/json', 'Content-Type': 'application/json'}
get = lambda u: json.load(urllib.request.urlopen(urllib.request.Request(u, headers=H), timeout=60))
for i in T.index[T.rsid.isna()]:
    r = T.loc[i]; ref = get(f'https://rest.ensembl.org/sequence/region/human/{r.chr}:{r.pos}..{r.pos}:1')['seq']; alt = r.b if ref == r.a else r.a; assert ref in (r.a, r.b)
    y = get(f'https://rest.ensembl.org/vep/human/region/{r.chr}:{r.pos}-{r.pos}:1/{alt}?canonical=1&sift=b&polyphen=b&mane=1')[0]; k = f'{r.chr}:{r.pos}:{r.a}:{r.b}'; J[k] = y
    m = get(f'https://rest.ensembl.org/map/human/GRCh38/{r.chr}:{r.pos}..{r.pos}:1/GRCh37')['mappings']; T.loc[i, 'pos37'] = m[0]['mapped']['start'] if m else None; ids = [c['id'] for c in y.get('colocated_variants', []) if c['id'].startswith('rs')]; T.loc[i, 'rsid_position'] = ';'.join(ids)
    print(k, 'ref', ref, y['most_severe_consequence'], ids, T.loc[i, 'pos37'], r.abf_pip, [(t['gene_symbol'], t.get('amino_acids'), t.get('protein_start'), t.get('sift_prediction'), t.get('polyphen_prediction')) for t in y.get('transcript_consequences', []) if t.get('canonical') and t.get('gene_symbol')])
T.to_csv(f'{A}/varset.tsv', sep='\t', index=False); json.dump(J, open(f'{A}/vep.json', 'w'))
y = J['rs12775501']; print(y['allele_string'], [(t.get('gene_symbol'), t['variant_allele'], t['consequence_terms'], t.get('amino_acids'), t.get('canonical')) for t in y.get('transcript_consequences', []) if 'missense_variant' in t['consequence_terms']][:6])
