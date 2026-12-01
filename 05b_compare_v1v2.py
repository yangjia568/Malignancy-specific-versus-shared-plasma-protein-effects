# 05b：v1（ThC=GCST90627775）与 v2（ThC=GCST90627763）结果对比；小表存项目目录 results/v2/
import pandas as pd, numpy as np, os
from statsmodels.stats.multitest import multipletests
X = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/thyroid_casecase_proteome_MR_results.xlsx'
D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'; os.makedirs(D, exist_ok=True)
v1 = pd.read_excel(X, 'T3_triangulation'); v2 = pd.read_csv('/tmp/tmr/res/triangulation.tsv', sep='\t')
for t in (v1, v2):
    ok = t.p_delta.notna()
    t.loc[ok, 'fdr_delta'] = t[ok].groupby('source').p_delta.transform(lambda p: multipletests(p, method='fdr_bh')[1])
    t.loc[ok, 'bonf_delta'] = t[ok].groupby('source').p_delta.transform(lambda p: (p * len(p)).clip(upper=1))
v2.to_csv(D + 'triangulation_v2.tsv', sep='\t', index=False)
print('== 各结局 FDR<0.05 蛋白数（v1 → v2）')
for o in ['cc', 'thc', 'bng']:
    for s in ['UKBPPP', 'deCODE']:
        a = (v1[v1.source == s][f'fdr_{o}'] < 0.05).sum(); b = (v2[v2.source == s][f'fdr_{o}'] < 0.05).sum()
        print(f'  {o:4s} {s:7s} {a:4d} → {b:4d}  (n {v1[v1.source == s][f"p_{o}"].notna().sum()} → {v2[v2.source == s][f"p_{o}"].notna().sum()})')
k = ['source', 'protein']
m = v1.merge(v2, on=k, suffixes=('_1', '_2'))
print('== ThC 估计一致性 r(b_thc v1, v2) =', round(np.corrcoef(m.b_thc_1.fillna(0), m.b_thc_2.fillna(0))[0, 1], 4))
th1 = set(map(tuple, v1[v1.fdr_thc < 0.05][k].values)); th2 = set(map(tuple, v2[v2.fdr_thc < 0.05][k].values))
print('  ThC FDR 新增:', sorted(g for s, g in th2 - th1)[:30]); print('  ThC FDR 丢失:', sorted(g for s, g in th1 - th2)[:30])
print('== 分类变化')
ch = m[m['class_1'].fillna('') != m['class_2'].fillna('')][['source', 'gene_1', 'class_1', 'class_2', 'p_thc_1', 'p_thc_2', 'p_delta_1', 'p_delta_2']]
print(ch.to_string(index=False)); ch.to_csv(D + 'class_changes_v1_v2.tsv', sep='\t', index=False)
print('== Δ 检验 FDR<0.05（v1 / v2）')
for t, n in ((v1, 'v1'), (v2, 'v2')):
    h = t[t.fdr_delta < 0.05].sort_values('p_delta')[['source', 'gene', 'delta', 'p_delta', 'fdr_delta', 'bonf_delta', 'p_cc']]
    print(n, len(h)); print(h.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
print('== case-case 最小 P（不受 ThC 文件影响，应与 v1 相同）')
print(v2.sort_values('p_cc').head(6)[['source', 'gene', 'b_cc', 'p_cc', 'fdr_cc']].to_string(index=False))
