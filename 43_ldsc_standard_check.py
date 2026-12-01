# 43：三审。标准 ldsc 1.0.1 (--rg, HapMap3, Broad eur_w_ld_chr) 核对自实现截距 ρ=0.093；ρ 敏感性扩到 0.047–0.117；写 xlsx v3.2
import pandas as pd, numpy as np, re, shutil, openpyxl
from scipy.stats import norm
B = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/'; V3 = B + 'results/v3/'
rows = []
for f in ['rg_thc.log', 'rg_bng.log']:
    t = open(V3 + f).read().split('Summary of Genetic Correlation Results')[1].strip().split('\n')
    h = t[0].split()
    for l in t[1:]:
        x = l.split()
        if len(x) == len(h): rows.append(dict(zip(h, x)))
s = pd.DataFrame(rows)
s['pair'] = s.p1.str.extract(r'm_(\w+)\.')[0] + ':' + s.p2.str.extract(r'm_(\w+)\.')[0]
s = s[['pair', 'rg', 'se', 'p', 'h2_obs', 'h2_obs_se', 'h2_int', 'h2_int_se', 'gcov_int', 'gcov_int_se']]
own = pd.read_csv(B + 'results/v2/P6_ldsc_rho.tsv', sep='\t')[['pair', 'intercept', 'intercept_se']].rename(columns={'intercept': 'own_impl_intercept', 'intercept_se': 'own_impl_intercept_se'})
s = s.merge(own, on='pair', how='left'); s.to_csv(V3 + 'P6_ldsc_standard.tsv', sep='\t', index=False); print(s.to_string())
d = pd.read_csv(B + 'results/v2/triangulation_v2.tsv', sep='\t').dropna(subset=['se_b_thc', 'se_b_bng'])
out = []
for r in [0.047, 0.058, 0.0738, 0.093, 0.101, 0.117]:
    se = np.sqrt(d.se_b_thc**2 + d.se_b_bng**2 - 2 * r * d.se_b_thc * d.se_b_bng); p = 2 * norm.sf(abs(d.delta / se))
    x = d.assign(p_delta_rho=p)
    for src, g in x.groupby('source'):
        out.append({'rho': r, 'source': src, 'n_tests': len(g), 'bonferroni_hits': ';'.join(sorted(g[g.p_delta_rho < 0.05 / len(g)].gene))})
    c = x[x['class'] == 'ThC特异']
    for _, k in c.iterrows(): out.append({'rho': r, 'source': k.source, 'gene': k.gene, 'class': 'ThC-specific', 'p_delta': k.p_delta_rho})
pd.DataFrame(out).to_csv(V3 + 'P6_rho_sensitivity_v32.tsv', sep='\t', index=False)
IN, OUT = B + 'results/thyroid_casecase_proteome_MR_results_v3.xlsx', B + 'results/thyroid_casecase_proteome_MR_results_v3.2.xlsx'
shutil.copy(IN, OUT)
with pd.ExcelWriter(OUT, mode='a', engine='openpyxl', if_sheet_exists='replace') as xw:
    pd.read_csv(V3 + 'P6_ldsc_standard.tsv', sep='\t').to_excel(xw, sheet_name='P6_ldsc_standard', index=False)
    pd.read_csv(V3 + 'P6_rho_sensitivity_v32.tsv', sep='\t').to_excel(xw, sheet_name='P6_rho_sensitivity', index=False)
wb = openpyxl.load_workbook(OUT); ws = wb['README']
for row in ws.iter_rows(min_row=2):
    if row[0].value == 'P6_rho_sensitivity': row[1].value = 'Delta P values and Bonferroni hits for rho = 0.047 to 0.117 (covers the 95% CIs of the own-implementation and standard ldsc intercepts); P values for the five ThC-specific proteins'
    if row[0].value == 'P6_ldsc_rho': row[1].value = 'Cross-trait LDSC intercepts, own implementation (1.86 M SNPs, 1000G EUR LD scores); thc:bng intercept used as rho for SE(Delta)'
idx = [r[0].value for r in ws.iter_rows(min_row=1)].index('P6_rho_sensitivity') + 1
ws.insert_rows(idx + 1); ws.cell(idx + 1, 1, 'P6_ldsc_standard'); ws.cell(idx + 1, 2, 'Check with standard ldsc 1.0.1 --rg (HapMap3 SNPs, distributed European LD scores): rg, observed-scale h2, intercepts; own-implementation intercepts alongside')
names = [r[0].value for r in ws.iter_rows(min_row=2)]
wb._sheets = [wb['README']] + [wb[n] for n in names if n in wb.sheetnames] + [w for w in wb.worksheets if w.title not in names and w.title != 'README']
wb.save(OUT); print(wb.sheetnames)
