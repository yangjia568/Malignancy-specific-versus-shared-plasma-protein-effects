# 双结局三角验证：Δ = b_ThC − b_BNG，对照 case-case 估计；按特异性分类
import pandas as pd, numpy as np
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
R = '/tmp/tmr/res/'
RHO = float(__import__('os').environ.get('RHO', 0.0926))   # ThC 与 BNG 零效应 SNP z 相关（共享对照）。v2：763 与 775 的估计几乎相同（05a：全部 SNP 0.110/0.110，|z|<2 0.058/0.059），主分析沿用 0.0926，敏感性 0.059 与 0.110
w = pd.read_csv(R + 'wald_all_proxy.tsv', sep='\t', dtype={'chr': str})
w = w.sort_values('p').drop_duplicates(['source', 'protein', 'outcome'])
for o in ['cc', 'thc', 'bng']:
    for s in ['UKBPPP', 'deCODE']:
        i = (w.outcome == o) & (w.source == s)
        w.loc[i, 'fdr'] = multipletests(w.loc[i, 'p'], method='fdr_bh')[1]
keep = ['b', 'se_b', 'p', 'fdr', 'proxy']
x = w.pivot_table(index=['source', 'protein', 'gene', 'rsid', 'F'], columns='outcome', values=keep, aggfunc='first')
x.columns = [f'{a}_{b}' for a, b in x.columns]
x = x.reset_index()
x['delta'] = x.b_thc - x.b_bng
x['se_delta'] = np.sqrt(x.se_b_thc**2 + x.se_b_bng**2 - 2 * RHO * x.se_b_thc * x.se_b_bng)
x['p_delta'] = 2 * norm.sf(np.abs(x.delta / x.se_delta))
def cls(r):
    st, sb = r.fdr_thc < 0.05, r.fdr_bng < 0.05
    if not (st or sb): return ''
    if st and sb and np.sign(r.b_thc) == np.sign(r.b_bng):
        return '共享-ThC更强' if r.p_delta < 0.05 and abs(r.b_thc) > abs(r.b_bng) else ('共享-BNG更强' if r.p_delta < 0.05 else '共享')
    if st and r.p_bng >= 0.05 and r.p_delta < 0.05: return 'ThC特异'
    if sb and r.p_thc >= 0.05 and r.p_delta < 0.05: return 'BNG特异'
    if st and sb: return '方向相反'
    return '未定'
x['class'] = x.apply(cls, axis=1)
x.to_csv(R + 'triangulation.tsv', sep='\t', index=False)
ok = x.dropna(subset=['b_cc', 'delta'])
wgt = 1 / ok.se_b_cc**2
import statsmodels.api as sm
f = sm.WLS(ok.b_cc, ok.delta, weights=wgt).fit()
print('case-case 估计对 Δ 的加权回归斜率（过原点）:', round(f.params.iloc[0], 3), '±', round(f.bse.iloc[0], 3), 'n=', len(ok))
print('Pearson r(z_cc, z_delta):', round(np.corrcoef(ok.b_cc / ok.se_b_cc, ok.delta / ok.se_delta)[0, 1], 3))
cols = ['source', 'gene', 'rsid', 'F', 'b_thc', 'p_thc', 'b_bng', 'p_bng', 'delta', 'p_delta', 'b_cc', 'se_b_cc', 'p_cc', 'class']
print(x[x['class'] != ''].sort_values(['class', 'p_delta'])[cols].to_string(float_format=lambda v: f'{v:.3g}'))

# SlopeHunter 指示事件偏倚校正（敏感性）：b*_cc = b_cc − s·b_bng。v2 起弃用（前提不成立），文件不存在时跳过
import os, sys
if not os.path.exists(R + 'collider_slope.tsv'): sys.exit(0)
S = float(pd.read_csv(R + 'collider_slope.tsv', sep='\t').query('method=="SlopeHunter"').b.iloc[0])
RHO_CB = -0.2369   # case-case 与 BNG 零效应 SNP z 相关（BNG 病例同时是 case-case 对照）
x['b_cc_adj'] = x.b_cc - S * x.b_bng
x['se_cc_adj'] = np.sqrt(x.se_b_cc**2 + S**2 * x.se_b_bng**2 - 2 * S * RHO_CB * x.se_b_cc * x.se_b_bng)
x['p_cc_adj'] = 2 * norm.sf(np.abs(x.b_cc_adj / x.se_cc_adj))
for s in ['UKBPPP', 'deCODE']:
    i = x.source == s
    ok2 = i & x.p_cc_adj.notna()
    x.loc[ok2, 'fdr_cc_adj'] = multipletests(x.loc[ok2, 'p_cc_adj'], method='fdr_bh')[1]
x.to_csv(R + 'triangulation.tsv', sep='\t', index=False)
print('校正斜率 s =', round(S, 3))
print(x.sort_values('p_cc_adj').head(12)[['source', 'gene', 'b_cc', 'p_cc', 'b_cc_adj', 'p_cc_adj', 'fdr_cc_adj', 'class']].to_string(float_format=lambda v: f'{v:.3g}'))
