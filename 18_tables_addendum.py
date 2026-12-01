# 追加 T8（Δ 检验）、T9（SuSiE 共定位）、T10（Δ 新候选的 coloc.abf）到结果表
import pandas as pd
from statsmodels.stats.multitest import multipletests
R = '/tmp/tmr/res/'
X = 'results/thyroid_casecase_proteome_MR_results.xlsx'
t = pd.read_csv(R + 'triangulation.tsv', sep='\t').dropna(subset=['p_delta']).copy()
t['fdr_delta'] = t.groupby('source')['p_delta'].transform(lambda p: multipletests(p, method='fdr_bh')[1])
t['bonf_delta'] = t.groupby('source')['p_delta'].transform(lambda p: (p * len(p)).clip(upper=1))
t8 = t[['source', 'gene', 'rsid', 'b_thc', 'se_b_thc', 'p_thc', 'b_bng', 'se_b_bng', 'p_bng',
        'b_cc', 'se_b_cc', 'p_cc', 'delta', 'se_delta', 'p_delta', 'fdr_delta', 'bonf_delta']].sort_values('p_delta')
t9 = pd.read_csv(R + 'susie_coloc.tsv', sep='\t')
c = pd.read_csv(R + 'coloc_results_v2.tsv', sep='\t')
t10 = c[c.label.str.contains('SUSD4|FAM171A1|TIMP4')]
with pd.ExcelWriter(X, mode='a', engine='openpyxl', if_sheet_exists='replace') as w:
    t8.to_excel(w, 'T8_Delta检验(事后)', index=False)
    t9.to_excel(w, 'T9_SuSiE共定位', index=False)
    t10.to_excel(w, 'T10_Delta候选coloc', index=False)
print(len(t8), len(t9), len(t10))
