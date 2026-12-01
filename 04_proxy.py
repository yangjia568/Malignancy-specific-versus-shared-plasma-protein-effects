# 缺失工具变量用 1000G EUR LD 代理（r2>=0.8，±500kb，按相位映射等位基因）补齐
import pandas as pd, numpy as np, pyarrow.dataset as ds, pyarrow.compute as pc, sys
sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from importlib import import_module
h = import_module('03_harmonise_wald')
R, O = '/tmp/tmr/res/', '/tmp/tmr/outcome/'
ld = pd.read_csv(R + 'proxy.ld', sep=r'\s+')
ld = ld[ld.SNP_A != ld.SNP_B].sort_values('R2', ascending=False)
ph = ld.PHASE.str.split('/', expand=True)
ld['a1'], ld['b1'], ld['a2'], ld['b2'] = ph[0].str[0], ph[0].str[1:], ph[1].str[0], ph[1].str[1:]
ld = ld[(ld.a1.str.len() == 1) & (ld.b1.str.len() == 1)]
allw = [pd.read_csv(R + 'wald_all.tsv', sep='\t', dtype={'chr': str})]
for k, name in h.OUT.items():
    miss = pd.read_csv(R + f'missing_{k}.tsv', sep='\t', dtype={'chr': str})
    c = miss.merge(ld[['SNP_A', 'SNP_B', 'R2', 'a1', 'b1', 'a2', 'b2']], left_on='rsid_ld', right_on='SNP_A')   # v2：用 1000G rsID（deCODE 原 variant 字段常为 chr:pos）
    c = c[((c.ea == c.a1) & (c.oa == c.a2)) | ((c.ea == c.a2) & (c.oa == c.a1))]
    c['pea'] = np.where(c.ea == c.a1, c.b1, c.b2); c['poa'] = np.where(c.ea == c.a1, c.b2, c.b1)
    o = ds.dataset(O + f'{name}.parquet').to_table(filter=pc.field('rsid').isin(c.SNP_B.unique().tolist())).to_pandas()
    m = c.merge(o, left_on='SNP_B', right_on='rsid', suffixes=('', '_o'))
    s = np.select([(m.pea == m.effect_allele) & (m.poa == m.other_allele),
                   (m.pea == m.other_allele) & (m.poa == m.effect_allele)], [1, -1], 0)
    pal = (m.pea + m.poa).isin(['AT', 'TA', 'CG', 'GC'])
    m = m.assign(sign=s)[(s != 0) & ~pal].sort_values('R2', ascending=False).drop_duplicates(['source', 'protein'])
    m['by'] = m.beta_o * m.sign; m['sy'] = m.standard_error
    m['eaf_o'] = np.where(m.sign == 1, m.effect_allele_frequency, 1 - m.effect_allele_frequency)
    m = h.wald(m).assign(outcome=k, proxy=m.SNP_B, proxy_r2=m.R2)
    allw.append(m[[c for c in allw[0].columns if c in m.columns] + ['proxy', 'proxy_r2']])
    print(k, '代理补齐', len(m), m.groupby('source').size().to_dict())
w = pd.concat(allw, ignore_index=True)
w.to_csv(R + 'wald_all_proxy.tsv', sep='\t', index=False)
print(w.groupby(['outcome', 'source']).protein.nunique())
