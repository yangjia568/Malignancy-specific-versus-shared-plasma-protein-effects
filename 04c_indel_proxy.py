# 04c：普通缺失/插入工具的 SNV 代理（1000G 高覆盖 EUR，r²≥0.8，±100kb，见 04b）。按相位映射等位基因，结局按 GRCh38 chr:pos+等位基因匹配
#   在 04 的结果上追加；原 SNV-only 结果另存 wald_all_proxy_snvonly.tsv，重复运行时以它为底
import pandas as pd, numpy as np, os, sys
sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from importlib import import_module
h = import_module('03_harmonise_wald')
R, I = '/tmp/tmr/res/', '/tmp/tmr/indel/'
base = R + 'wald_all_proxy_snvonly.tsv'
if not os.path.exists(base): os.rename(R + 'wald_all_proxy.tsv', base)
w0 = pd.read_csv(base, sep='\t', dtype={'chr': str}, low_memory=False)
iv = pd.read_csv(R + 'indel_iv.tsv', sep='\t', dtype={'chr': str})
ld = []
for c, p in iv[['chr', 'pos']].drop_duplicates().values:
    f = I + f'{c}_{p}.ld'
    if os.path.exists(f) and os.path.getsize(f): ld.append(pd.read_csv(f, sep=r'\s+'))
ld = pd.concat(ld); ld = ld[ld.SNP_A != ld.SNP_B]
for x in 'AB':
    a = ld[f'SNP_{x}'].str.split(':', expand=True); ld[f'r{x}'], ld[f'a{x}'] = a[2], a[3]
ld = ld[(ld.rB.str.len() == 1) & (ld.aB.str.len() == 1)]          # 代理只取 SNV
# PHASE "XY/ZW"：两条单倍型各为 A 的等位基因 + B 的等位基因；找出与 A 的 alt 同相的 B 等位基因
def alt_mate(r):
    for hp in r.PHASE.split('/'):
        if hp == r.aA + r.rB or hp == r.aA + r.aB: return hp[len(r.aA):]
    return None
ld['bmate'] = ld.apply(alt_mate, axis=1); ld = ld.dropna(subset=['bmate'])
ld['pos_A'] = ld.BP_A
out = [w0]
for k, name in h.OUT.items():
    miss = pd.read_csv(R + f'missing_{k}.tsv', sep='\t', dtype={'chr': str})
    miss = miss.merge(iv[['source', 'protein']], on=['source', 'protein'])
    miss = miss[~miss.set_index(['source', 'protein']).index.isin(w0[w0.outcome == k].set_index(['source', 'protein']).index)]
    c = miss.merge(ld, left_on='pos', right_on='pos_A'); c = c[c.CHR_A.astype(str) == c.chr]
    # 工具的效应等位基因 = A 的 alt 或 ref（UKB 归一化表示与 1000G 一致，位置差 ≤1 时按等位基因串匹配）
    alt_is_ea = (c.ea == c.aA) & (c.oa == c.rA); ref_is_ea = (c.ea == c.rA) & (c.oa == c.aA)
    c = c[alt_is_ea | ref_is_ea].copy()
    other = np.where(c.bmate == c.aB, c.rB, c.aB)
    c['pea'] = np.where(alt_is_ea[c.index], c.bmate, other); c['poa'] = np.where(alt_is_ea[c.index], other, c.bmate)
    c['pos'] = c.BP_B
    o = h.lookup(c, name)
    m = c.drop(columns=[x for x in ['effect_allele', 'other_allele'] if x in c]).merge(o, on=['chr', 'pos'], suffixes=('', '_o'))
    s = np.select([(m.pea == m.effect_allele) & (m.poa == m.other_allele), (m.pea == m.other_allele) & (m.poa == m.effect_allele)], [1, -1], 0)
    pal = (m.pea + m.poa).isin(['AT', 'TA', 'CG', 'GC'])
    m = m.assign(sign=s)[(s != 0) & ~pal].sort_values('R2', ascending=False).drop_duplicates(['source', 'protein'])
    m['by'] = m.beta_o * m.sign; m['sy'] = m.standard_error
    m['eaf_o'] = np.where(m.sign == 1, m.effect_allele_frequency, 1 - m.effect_allele_frequency)
    m = h.wald(m).assign(outcome=k, proxy=m.chr + ':' + m.BP_B.astype(str) + ':' + m.poa + ':' + m.pea, proxy_r2=m.R2)
    m['pos'] = m.pos_A
    bad = (m.eaf - m.eaf_o).abs() > 0.15                # 工具 EAF 与代理结局 EAF 不符，视为映射可疑，剔除
    m = m[~bad]
    out.append(m[[x for x in w0.columns if x in m.columns]])
    print(k, '缺失/插入代理补齐', m.groupby('source').size().to_dict(), '/ 待补', miss.groupby('source').protein.nunique().to_dict())
w = pd.concat(out, ignore_index=True)
w.to_csv(R + 'wald_all_proxy.tsv', sep='\t', index=False)
print(w.groupby(['outcome', 'source']).protein.nunique())
