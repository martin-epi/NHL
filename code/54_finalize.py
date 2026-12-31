"""Fine-mapping deliverables: finemap/credible_sets.tsv, finemap/locus_summary.tsv"""
import pandas as pd, numpy as np, glob, os, re
from concurrent.futures import ProcessPoolExecutor
from config import *
O = f'{RES}/interim/finemap'; FM = f'{RES}/finemap'; os.makedirs(FM, exist_ok=True)
def load(): return pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{O}/variants_*.tsv.gz'))), pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{O}/summary_*.tsv'))).sort_values(['set', 'chr', 'lead_pos'])
if __name__ == '__main__':
    V, S = load(); T = pd.read_csv(f'{O}/annotated.tsv', sep='\t'); T['coding'] = T.coding.fillna('').map(lambda s: '; '.join(sorted({re.sub(r':([A-Z*-]+/[A-Z*-]+)\d+', r':\1', z) for z in s.split(';')}))).replace('', np.nan)
    # SuSiEx
    el = pd.read_csv(f'{O}/susiex_eligibility.tsv', sep='\t').set_index('locus'); cs = {}; q = {}
    def rd(l, t):
        p = f'{O}/susiex/{l}.{t}.summary'
        if not os.path.exists(p): return None
        x = open(p).read()
        return pd.read_csv(p, sep='\t', comment='#') if 'CS_ID' in x else x.split('\n')[1][:10]
    for l in el.index[el.run]:
        e, b = rd(l, 'EURonly'), rd(l, 'EUR_EAS'); fm = lambda z: '未完成' if z is None else z if isinstance(z, str) else '; '.join(f'{r.CS_LENGTH} ({r.MAX_PIP_SNP} {r.MAX_PIP:.2f})' for r in z.itertuples()); q[l] = (fm(e), fm(b))
        p = f'{O}/susiex/{l}.EUR_EAS.cs'
        if isinstance(b, pd.DataFrame):
            for r in pd.read_csv(p, sep='\t').itertuples(): cs[(l, r.SNP)] = (r.CS_ID, r.OVRL_PIP)
    T['susiex_cs'] = [cs.get((l, r), (np.nan,) * 2)[0] for l, r in zip(T.locus, T.rsid)]; T['susiex_pip'] = [cs.get((l, r), (np.nan,) * 2)[1] for l, r in zip(T.locus, T.rsid)]
    S['suspicious'] = S.n_slalom > 0; S['i2_fail'] = S.I2 >= 50; S['multi_index'] = S.other_index.notna()
    S['checks_pass'] = S.lead_kept & ~S.suspicious & ~S.i2_fail
    S['tier'] = np.where(S.checks_pass & ((S.cs95 <= 5) | (S.max_pip >= .5)), '高可信', np.where(S.checks_pass & S.cs95.between(6, 20), '中等', '分辨率不足'))
    S['fail_reason'] = [';'.join(x for x, k in (('lead 被 Neff 过滤', not r.lead_kept), ('可疑位点', r.suspicious), ('I2>=50%', r.i2_fail), ('可信集>20', r.checks_pass and r.tier == '分辨率不足')) if k) for r in S.itertuples()]
    S['susiex_eligible'] = [el.run.get(l, False) for l in S.locus]; S['susiex_why_not'] = [el.why.get(l, '次要分析，不做') for l in S.locus]; S['susiex_EUR_only_CS'] = [q.get(l, (None,) * 2)[0] for l in S.locus]; S['susiex_EUR_EAS_CS'] = [q.get(l, (None,) * 2)[1] for l in S.locus]
    ann = T[T.cs95].groupby('locus').agg(cs95_coding=('coding', lambda z: '; '.join(sorted(set(z.dropna())))), cs95_cCRE=('cCRE', 'count'), cs95_Bcell_DNase=('Bcell_DNase', 'count'), cs95_GC_DNase=('GC_DNase', 'count'), cs95_GSE118189_B=('GSE118189_B', 'count'), cs95_B_caQTL=('caQTL', 'count')); S = S.merge(ann, on='locus', how='left')
    T['P'] = 10.0**-T.nlp; T.loc[~T.locus.isin(S[S.susie_ok].locus), ['susie_cs']] = np.nan; T['susie_ok'] = T.locus.isin(S[S.susie_ok].locus)
    T = T.sort_values(['set', 'chr', 'locus', 'abf_pip'], ascending=[True, True, True, False]).rename(columns={'b': 'effect_allele', 'a': 'other_allele', 'af': 'EAF', 'pos': 'pos_GRCh38'})[['set', 'locus', 'rsid', 'chr', 'pos_GRCh38', 'effect_allele', 'other_allele', 'EAF', 'beta', 'se', 'P', 'I2', 'neff', 'is_lead', 'r2_lead', 'abf_pip', 'cs95', 'cs99', 'susie_pip', 'susie_cs', 'susie_ok', 'susiex_pip', 'susiex_cs', 'consequence', 'coding', 'cCRE', 'Bcell_DNase', 'GC_DNase', 'GSE118189_B', 'caQTL']]
    T.to_csv(f'{FM}/credible_sets.tsv', sep='\t', index=False); S.to_csv(f'{FM}/locus_summary.tsv', sep='\t', index=False)
    print(S[['set', 'locus', 'lead', 'P', 'I2', 'n_slalom', 'cs95', 'cs99', 'max_pip', 'top', 'tier', 'fail_reason', 'susie_ok', 'susie_n_cs', 'multi_index', 'susiex_EUR_only_CS', 'susiex_EUR_EAS_CS', 'cs95_coding']].to_string()); print(S.groupby(['set', 'tier']).size()); print('variants', len(T), 'cs95', T.cs95.sum())
