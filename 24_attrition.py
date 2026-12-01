# 24：P2 工具变量流失表（蛋白层面，v2）。每个结局：cis 工具 → 去 MHC → 直接匹配 → 未匹配原因 → 代理补齐 → 最终检验
import pandas as pd, numpy as np, pyarrow.dataset as ds, pyarrow.compute as pc, sys
sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from importlib import import_module
h = import_module('03_harmonise_wald')
P, R, O = '/tmp/tmr/pqtl/', '/tmp/tmr/res/', '/tmp/tmr/outcome/'
D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
u = pd.read_csv(P + 'UKBPPP_cis.tsv', sep='\t', dtype={'chr': str})
d = pd.read_csv(P + 'deCODE_cis.tsv', sep='\t', dtype={'chr': str}); d = d[d['rank'] == 1]
allp = pd.concat([u, d])
w = pd.read_csv(R + 'wald_all_proxy.tsv', sep='\t', low_memory=False)
iv = h.load_iv()
rows, det = [], []
for k, name in h.OUT.items():
    miss = pd.read_csv(R + f'missing_{k}.tsv', sep='\t', dtype={'chr': str})
    o = ds.dataset(O + f'{name}.parquet').to_table(filter=pc.field('base_pair_location').isin(miss.pos.unique().tolist()),
                                                    columns=['chromosome', 'base_pair_location']).to_pandas()
    atpos = set(zip(o.chromosome.astype(str), o.base_pair_location))
    indel = (miss.ea.str.len() > 1) | (miss.oa.str.len() > 1) | miss.ea.eq('!') | miss.oa.eq('!')
    pal = (miss.ea + miss.oa).isin(['AT', 'TA', 'CG', 'GC'])
    present = pd.Series([(c, p) in atpos for c, p in zip(miss.chr, miss.pos)], index=miss.index)
    miss['reason'] = np.select(
        [miss.chr.isin(['X', '23']), indel, present & pal, present, miss.rsid_ld.isna()],
        ['chrX（结局无 chrX）', '缺失/插入变异，结局中无且无可用代理', '回文 SNP，EAF 0.42–0.58 无法定向',
         '同位置但等位基因不符', 'SNV 不在结局中且无 1000G EUR rsID'], 'SNV 不在结局中，无 r²≥0.8 可用代理')
    rec = set(map(tuple, w[(w.outcome == k) & w.proxy.notna()][['source', 'protein']].values))
    miss.loc[[t in rec for t in zip(miss.source, miss.protein)], 'reason'] = '代理 SNP 补齐（计入检验）'
    rec2 = set(map(tuple, w[(w.outcome == k) & w.proxy.astype(str).str.contains(':')][['source', 'protein']].values))
    miss.loc[[t in rec2 for t in zip(miss.source, miss.protein)], 'reason'] = '经 1000G 高覆盖面板代理补齐（缺失/插入或 EUR.bim 外 SNV，计入检验）'
    det.append(miss[['source', 'protein', 'gene', 'chr', 'pos', 'rsid', 'ea', 'oa', 'eaf', 'reason']].assign(outcome=k))
    for s in ['UKBPPP', 'deCODE']:
        a = allp[allp.source == s]; b = iv[iv.source == s]; ms = miss[miss.source == s]
        r = {'outcome': k, 'platform': s, '1 cis 工具蛋白': a.protein.nunique(), '2 去 MHC 后': b.protein.nunique(),
             '3 直接匹配': b.protein.nunique() - ms.protein.nunique()}
        r.update({f'未匹配：{x}': n for x, n in ms.groupby('reason').protein.nunique().items()})
        r['4 最终检验'] = w[(w.outcome == k) & (w.source == s)].protein.nunique()
        rows.append(r)
T = pd.DataFrame(rows).fillna(0)
T = T[[c for c in T.columns if not c.startswith('未匹配')] [:5] + sorted(c for c in T.columns if c.startswith('未匹配')) + ['4 最终检验']]
T.to_csv(D + 'P2_attrition.tsv', sep='\t', index=False)
pd.concat(det).to_csv(D + 'P2_attrition_detail.tsv', sep='\t', index=False)
print(T.T.to_string())
