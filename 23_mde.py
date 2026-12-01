# 23：P1 有界阴性——逐蛋白最小可检测效应（MDE）、95% CI 上界、P 值分布全局检验（v2 结果）
#   MDE（80% 功效）= (z_{1-α/2} + z_{0.8}) × SE；SE 取二阶 delta 法 se_b2，结果为每 SD 蛋白的 OR
#   α：名义 0.05；Bonferroni 0.05/m（m = 平台内检验蛋白数）；近全局零假设下 BH 首个拒绝也需 p<0.05/m，故 FDR≈Bonferroni
import pandas as pd, numpy as np
from scipy.stats import norm, kstest
D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
w = pd.read_csv(D + 'wald_steiger_v2.tsv.gz', sep='\t').sort_values('p').drop_duplicates(['source', 'protein', 'outcome'])
w['r2'] = w.F / (w.F + w.n)
zb = norm.ppf(0.8); rows, per = [], []
for (o, s), g in w.groupby(['outcome', 'source']):
    m = len(g); za = {'nominal': norm.ppf(0.975), 'bonferroni': norm.ppf(1 - 0.025 / m)}
    for k, z in za.items(): g[f'MDE_OR_{k}'] = np.exp((z + zb) * g.se_b2)
    lo, hi = g.b - 1.96 * g.se_b2, g.b + 1.96 * g.se_b2
    for c in (1.2, 1.3, 1.5): g[f'ci_within_{c}'] = (lo > -np.log(c)) & (hi < np.log(c))
    per.append(g)
    q90 = g.r2 >= g.r2.quantile(0.9)
    rows.append(dict(outcome=o, platform=s, n_proteins=m, median_R2=round(g.r2.median(), 4),
        MDE_nominal_median=round(g.MDE_OR_nominal.median(), 2), MDE_bonf_median=round(g.MDE_OR_bonferroni.median(), 2),
        MDE_bonf_topdecileR2=round(g[q90].MDE_OR_bonferroni.median(), 2), frac_MDE_bonf_le_1_3=round((g.MDE_OR_bonferroni <= 1.3).mean(), 3),
        **{f'frac_CI_within_{c}': round(g[f'ci_within_{c}'].mean(), 3) for c in (1.2, 1.3, 1.5)},
        frac_p_lt_0_05=round((g.p < 0.05).mean(), 3), min_p=g.p.min(), bonf_threshold=0.05 / m, KS_uniform_p=kstest(g.p, 'uniform').pvalue))
S = pd.DataFrame(rows); P = pd.concat(per)
# Δ 检验的 MDE（事后分析，仅供参考）
t = pd.read_csv(D + 'triangulation_v2.tsv', sep='\t').dropna(subset=['p_delta'])
for s, g in t.groupby('source'):
    z = norm.ppf(1 - 0.025 / len(g))
    S.loc[len(S)] = dict(outcome='delta(post hoc)', platform=s, n_proteins=len(g), MDE_bonf_median=round(np.exp((z + zb) * g.se_delta).median(), 2),
                         frac_p_lt_0_05=round((g.p_delta < 0.05).mean(), 3), min_p=g.p_delta.min(), bonf_threshold=0.05 / len(g))
S.to_csv(D + 'P1_MDE_summary.tsv', sep='\t', index=False)
P[['source', 'protein', 'gene', 'outcome', 'rsid', 'F', 'r2', 'b', 'se_b2', 'p', 'MDE_OR_nominal', 'MDE_OR_bonferroni', 'ci_within_1.2', 'ci_within_1.3', 'ci_within_1.5']].to_csv(D + 'P1_MDE_per_protein.tsv.gz', sep='\t', index=False)
pd.set_option('display.width', 250); print(S.to_string(index=False))
