# 工具变量与三套结局逐 SNP 匹配（GRCh38 chr:pos + 等位基因），计算 Wald 比值
import pandas as pd, numpy as np, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow.dataset as ds
from scipy.stats import norm
P, O, R = '/tmp/tmr/pqtl/', '/tmp/tmr/outcome/', '/tmp/tmr/res/'
import os
# v2：ThC 改用完整欧裔汇总 GCST90627763（含 CCPM）；旧版 GCST90627775 是剔除 CCPM 的版本，与 case-case/BNG 不匹配
OUT = {'cc': 'casecase', 'thc': os.environ.get('THC', 'GCST90627763'), 'bng': 'GCST90627740'}
COMP = dict(zip('ACGT', 'TGCA'))
def comp(a): return ''.join(COMP.get(c, c) for c in a)

def load_iv():
    u = pd.read_csv(P + 'UKBPPP_cis.tsv', sep='\t', dtype={'chr': str})
    d = pd.read_csv(P + 'deCODE_cis.tsv', sep='\t', dtype={'chr': str})
    d = d[d['rank'] == 1]
    iv = pd.concat([u, d], ignore_index=True)
    return iv[iv.mhc == 0].drop(columns=['rank'])

def lookup(iv, name):
    t = ds.dataset(O + f'{name}.parquet')
    pos = pa_set = iv.pos.unique().tolist()
    tab = t.to_table(filter=pc.field('base_pair_location').isin(pos)).to_pandas()
    tab = tab.rename(columns={'chromosome': 'chr', 'base_pair_location': 'pos'})
    tab['chr'] = tab['chr'].astype(str)
    return tab

def harmonise(iv, o):
    m = iv.merge(o, on=['chr', 'pos'], suffixes=('', '_o'))
    ea, oa, eo, oo = m.ea.str.upper(), m.oa.str.upper(), m.effect_allele.str.upper(), m.other_allele.str.upper()
    same = (ea == eo) & (oa == oo); flip = (ea == oo) & (oa == eo)
    csame = (ea.map(comp) == eo) & (oa.map(comp) == oo); cflip = (ea.map(comp) == oo) & (oa.map(comp) == eo)
    pal = ((ea + oa).isin(['AT', 'TA', 'CG', 'GC']))
    sign = np.select([same, flip, csame & ~pal, cflip & ~pal], [1, -1, 1, -1], 0)
    m = m.assign(sign=sign)
    # 回文 SNP：用 EAF 判定方向，0.42-0.58 之间丢弃
    eafo = m.effect_allele_frequency
    amb = pal & ((m.eaf.between(0.42, 0.58)) | eafo.isna())
    palflip = pal & ~amb & ((m.eaf > 0.5) != (eafo > 0.5))
    m.loc[pal & ~amb, 'sign'] = np.where(palflip[pal & ~amb], -1, 1)
    m.loc[amb, 'sign'] = 0
    m = m[m.sign != 0].copy()
    m['by'] = m.beta_o * m.sign; m['sy'] = m.standard_error
    m['eaf_o'] = np.where(m.sign == 1, m.effect_allele_frequency, 1 - m.effect_allele_frequency)
    # 同一位置多个变异时保留等位基因匹配者中第一个
    return m.drop_duplicates(['source', 'protein'])

def wald(m):
    b = m.by / m.beta; se = m.sy / m.beta.abs()
    # 二阶 delta 法 SE（考虑暴露效应不确定性）
    se2 = np.sqrt(m.sy**2 / m.beta**2 + m.by**2 * m.se**2 / m.beta**4)
    return m.assign(b=b, se_b=se, se_b2=se2, p=2 * norm.sf(np.abs(b / se)))

if __name__ == '__main__':
    iv = load_iv()
    print('工具变量（去 MHC）:', iv.groupby('source').protein.nunique().to_dict())
    res = []
    for k, name in OUT.items():
        o = lookup(iv, name)
        m = wald(harmonise(iv, o)).assign(outcome=k)
        res.append(m)
        miss = iv.merge(m[['source', 'protein']], how='left', indicator=True)
        miss = miss[miss._merge == 'left_only']
        miss.drop(columns='_merge').to_csv(R + f'missing_{k}.tsv', sep='\t', index=False)
        print(k, '匹配', m.groupby('source').protein.nunique().to_dict(), '缺失', len(miss))
    pd.concat(res).to_csv(R + 'wald_all.tsv', sep='\t', index=False)
