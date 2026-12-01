# 25：P1/斜率基准——全基因组随机 SNP 上 case-case 对 Δ 的加权回归斜率（过原点）与 r(z_cc, z_Δ) 的零分布
#   Wald 比值把同一 SNP 的 b_cc 与 Δ 同除以 β_x，权重 1/se_cc² 同乘 β_x²，斜率不变，所以可直接用 SNP 层面的 β 计算
#   每 20 个位置取 1 个 SNP；MAF≥1%；按蛋白检验数（UKB 1850 + deCODE 1267）抽样 1000 次给出 95% 区间
import pandas as pd, numpy as np, pyarrow.dataset as ds
O = '/tmp/tmr/outcome/'; D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
RHO = 0.0926; N = 1850 + 1267; rng = np.random.default_rng(20261127)
K = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele']
def load(g):
    t = ds.dataset(O + f'{g}.parquet').to_table(columns=K + ['beta', 'standard_error', 'effect_allele_frequency']).to_pandas()
    t = t[t.base_pair_location % 20 == 0].drop_duplicates(K).set_index(K)
    return t
cc, bng = load('casecase'), load('GCST90627740')
def fit(b, s, d, sd):
    w = 1 / s**2; sl = (w * b * d).sum() / (w * d**2).sum()
    return sl, np.corrcoef(b / s, d / sd)[0, 1]
rows = []
for thc in ['GCST90627763', 'GCST90627775']:
    m = pd.concat([cc.add_suffix('_cc'), load(thc).add_suffix('_t'), bng.add_suffix('_b')], axis=1, join='inner').dropna()
    m = m[m.effect_allele_frequency_t.between(0.01, 0.99)]
    d = m.beta_t - m.beta_b; sd = np.sqrt(m.standard_error_t**2 + m.standard_error_b**2 - 2 * RHO * m.standard_error_t * m.standard_error_b)
    full = fit(m.beta_cc, m.standard_error_cc, d, sd)
    bs = np.array([fit(*(v.iloc[i] for v in (m.beta_cc, m.standard_error_cc, d, sd))) for i in (rng.choice(len(m), N, replace=False) for _ in range(1000))])
    rows.append(dict(thc_file=thc, n_snp=len(m), slope_all=round(full[0], 3), r_all=round(full[1], 3),
                     slope_mean=round(bs[:, 0].mean(), 3), slope_95=f'{np.percentile(bs[:, 0], 2.5):.3f}–{np.percentile(bs[:, 0], 97.5):.3f}',
                     r_mean=round(bs[:, 1].mean(), 3), r_95=f'{np.percentile(bs[:, 1], 2.5):.3f}–{np.percentile(bs[:, 1], 97.5):.3f}'))
    print(rows[-1], flush=True)
T = pd.DataFrame(rows)
# 蛋白工具上的观察值（05 输出，v2 工具集）
t = pd.read_csv(D + 'triangulation_v2.tsv', sep='\t').dropna(subset=['b_cc', 'delta'])
T.loc[len(T)] = dict(thc_file='蛋白工具（观察值，763）', n_snp=len(t), **dict(zip(['slope_all', 'r_all'], np.round(fit(t.b_cc, t.se_b_cc, t.delta, t.se_delta), 3))))
T.to_csv(D + 'P1_slope_null_benchmark.tsv', sep='\t', index=False); print(T.to_string(index=False))
