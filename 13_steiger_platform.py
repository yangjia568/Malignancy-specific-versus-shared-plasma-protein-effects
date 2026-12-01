# Steiger 方向性检验（蛋白→结局）与 UKB-PPP / deCODE 跨平台一致性
import pandas as pd, numpy as np
from scipy.stats import norm
R = '/tmp/tmr/res/'
w = pd.read_csv(R + 'wald_all_proxy.tsv', sep='\t', dtype={'chr': str}).sort_values('p').drop_duplicates(['source', 'protein', 'outcome'])
# 暴露 r2：z^2/(z^2+N)；结局 r2（logOR，liability 尺度近似，Lee 2012）由 TwoSampleMR::get_r_from_lor 等价公式
CASES = {'cc': (8253, 29742, 0.22), 'thc': (14764, 2091602, 0.0070), 'bng': (50603, 1756950, 0.028)}   # v2：ThC 为 GCST90627763
def r2_out(b, eaf, k):
    nca, nco, prev = CASES[k]
    vx = 2 * eaf * (1 - eaf)
    v_lat = b**2 * vx
    return v_lat / (v_lat + np.pi**2 / 3)
w['r2_exp'] = w.F / (w.F + w.n)
w['r2_out'] = [r2_out(b, e if np.isfinite(e) else ea, k) for b, e, ea, k in zip(w.by, w.eaf_o, w.eaf, w.outcome)]
nout = w.outcome.map(lambda k: CASES[k][0] + CASES[k][1])
# Fisher z 比较（Steiger 2017）
z1 = np.arctanh(np.sqrt(w.r2_exp)); z2 = np.arctanh(np.sqrt(w.r2_out))
w['steiger_z'] = (z1 - z2) / np.sqrt(1 / (w.n - 3) + 1 / (nout - 3))
w['steiger_p'] = 2 * norm.sf(np.abs(w.steiger_z)); w['steiger_ok'] = w.r2_exp > w.r2_out
w.to_csv(R + 'wald_steiger.tsv', sep='\t', index=False)
print('Steiger 方向错误的组合数:', (~w.steiger_ok).sum(), '/', len(w))
# 跨平台：同一基因在两平台的 case-case 估计
for k in ['cc', 'thc', 'bng']:
    a = w[(w.outcome == k) & (w.source == 'UKBPPP')].drop_duplicates('gene')
    d = w[(w.outcome == k) & (w.source == 'deCODE')].sort_values('p').drop_duplicates('gene')
    m = a.merge(d, on='gene', suffixes=('_u', '_d'))
    sig = m[(m.p_u < 0.05) | (m.p_d < 0.05)]
    print(k, '共同基因', len(m), 'r(b_u,b_d)=', round(np.corrcoef(m.b_u, m.b_d)[0, 1], 3),
          '名义显著者方向一致率', round((np.sign(sig.b_u) == np.sign(sig.b_d)).mean(), 3), len(sig))
