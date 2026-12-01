# 28：v2 结果表（xlsx）。ThC = GCST90627763；工具含 1000G 高覆盖代理；附 P1–P3、P8 补充表
import pandas as pd, numpy as np, glob
R = '/tmp/tmr/res/'; V = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
OUT = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/thyroid_casecase_proteome_MR_results_v2.xlsx'
smr = []
for k in ['cc', 'thc', 'bng']:
    d = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(R + f'smr/{k}_chr*.smr'))]).dropna(subset=['p_SMR'])
    d['thr'] = 0.05 / len(d); d['outcome'] = k; smr.append(d)
smr = pd.concat(smr)
sig = smr[(smr.p_SMR < smr.thr) & (smr.p_HEIDI >= 0.01)]
w = smr.pivot_table(index=['probeID', 'Gene', 'ProbeChr', 'Probe_bp'], columns='outcome', values=['b_SMR', 'se_SMR', 'p_SMR', 'p_HEIDI'], aggfunc='first')
w.columns = [f'{a}_{b}' for a, b in w.columns]; w = w.reset_index()
w = w[w.probeID.isin(sig.probeID)].sort_values('p_SMR_cc')
w.to_csv(V + 'smr_heidi_v2.tsv', sep='\t', index=False)
ivs = pd.concat([pd.read_csv('/tmp/tmr/pqtl/UKBPPP_cis.tsv', sep='\t'), pd.read_csv('/tmp/tmr/pqtl/deCODE_cis.tsv', sep='\t').query('rank == 1')])
S = {'T1_instruments': ivs, 'T2_wald_all': pd.read_csv(V + 'wald_steiger_v2.tsv.gz', sep='\t', low_memory=False),
     'T3_triangulation': pd.read_csv(V + 'triangulation_v2.tsv', sep='\t').sort_values('p_cc'),
     'T4_coloc_abf': pd.read_csv(V + 'coloc_abf_v2.tsv', sep='\t'), 'T5_SMR_HEIDI': w,
     'T6_TSH_control': pd.read_csv(V + 'tsh_mr_v2.tsv', sep='\t'), 'T7_SuSiE': pd.read_csv(V + 'susie_coloc_v2.tsv', sep='\t'),
     'P1_MDE_summary': pd.read_csv(V + 'P1_MDE_summary.tsv', sep='\t'), 'P1_MDE_per_protein': pd.read_csv(V + 'P1_MDE_per_protein.tsv.gz', sep='\t'),
     'P1_slope_benchmark': pd.read_csv(V + 'P1_slope_null_benchmark.tsv', sep='\t'),
     'P2_attrition': pd.read_csv(V + 'P2_attrition.tsv', sep='\t'), 'P2_attrition_detail': pd.read_csv(V + 'P2_attrition_detail.tsv', sep='\t'),
     'P3_FinnGen_delta': pd.read_csv(V + 'P3_FinnGen_delta.tsv', sep='\t'), 'P4_coloc_abf_deCODE': pd.read_csv(V + 'P4_coloc_abf_deCODE.tsv', sep='\t'), 'P4_susie_deCODE': pd.read_csv(V + 'P4_susie_deCODE.tsv', sep='\t'),
     'P5_leave_lead_out': pd.read_csv(V + 'P5_leave_lead_out.tsv', sep='\t'),
     'P8_TSH_lookup_PAV': pd.read_csv(V + 'P8_TSH_lookup_PAV.tsv', sep='\t'),
     'V_class_changes_v1_v2': pd.read_csv(V + 'class_changes_v1_v2.tsv', sep='\t')}
desc = {'T1_instruments': 'cis-pQTL 工具（UKB-PPP ST10 先导 cis；deCODE ST02 rank1；含 MHC 标记、hg19 位置与 1000G rsID）',
        'T2_wald_all': '三套结局全部 Wald 比值、LD 代理（rs 号为 1000G phase3；chr:pos:ref:alt 为高覆盖面板）与 Steiger',
        'T3_triangulation': '每个蛋白×平台：ThC / BNG / case-case 估计，Δ 检验（ρ=0.0926），FDR 与 Bonferroni，分类',
        'T4_coloc_abf': '候选 coloc.abf（INTERVAL/AGES pQTL、GTEx V10 甲状腺 eQTL × 三结局；p12=1e-5 与 5e-6）',
        'T5_SMR_HEIDI': 'GTEx V10 甲状腺 SMR：任一结局 Bonferroni 显著且 HEIDI≥0.01 的探针在三结局中的结果',
        'T6_TSH_control': 'TSH 阳性对照 MR（Zhou 2020；85 个入选，case-case/BNG 81 个、ThC 80 个可用）',
        'T7_SuSiE': 'SuSiE（L=5，1000G EUR LD）+ coloc.susie',
        'P1_MDE_summary': '有界阴性：各结局×平台 MDE（80% 功效，名义与 Bonferroni α）、95% CI 落在 1/c–c 内的比例、KS 检验',
        'P1_MDE_per_protein': '逐蛋白 MDE 与 CI 标记', 'P1_slope_benchmark': 'case-case 对 Δ 斜率与 r 的全基因组 SNP 零分布（1000 次抽样）',
        'P2_attrition': '工具流失表（蛋白层面，按结局×平台）', 'P2_attrition_detail': '每个未直接匹配工具的流失原因',
        'P3_FinnGen_delta': 'FinnGen R12 候选蛋白 Δ（ThC: C3_THYROID_GLAND_EXALLC；BNG: E4_GOITREMULTINOD）',
        'P4_coloc_abf_deCODE': 'deCODE 全基因组汇总数据（领头 cis-pQTL ±500 kb）× 三结局 coloc.abf：SIRPA、GNMT、KDELC2、TGM4、OMG',
        'P4_susie_deCODE': '同上区段的 SuSiE（L=5，1000G EUR LD）+ coloc.susie',
        'P5_leave_lead_out': '候选蛋白去领头变异：用与领头工具 r²<0.05 的次级 cis 信号做 IVW（UKB-PPP ST16；deCODE rank≥2）',
        'P8_TSH_lookup_PAV': '候选工具在 Williams 2023 TSH GWAS 中的查表、TSH 介导占比、PAV/表位标记',
        'S1_seismic': 'seismic 细胞类型关联（GSE182416 global/subtype；GSE193581 ct/ct_tissue）× case-case、ThC、BNG、TSH；单侧，GWAS 内 BH-FDR',
        'S1_sensitivity': 'GSE182416 的 MAGMA gene-property、scDRS 与 seismic 的 Cauchy 合并 P；各方法 GWAS 内 BH-FDR',
        'V_class_changes_v1_v2': 'v1（ThC=GCST90627775）到 v2 的分类变化'}
with pd.ExcelWriter(OUT) as xw:
    pd.DataFrame({'表': list(desc), '内容': list(desc.values())}).to_excel(xw, sheet_name='说明', index=False)
    for k, v in S.items(): v.to_excel(xw, sheet_name=k, index=False)
print('SMR 显著+HEIDI 通过：', sig.groupby('outcome').size().to_dict(), '| 探针数', smr.groupby('outcome').size().to_dict())
pd.set_option('display.width', 250)
print(w[['Gene', 'ProbeChr', 'b_SMR_cc', 'p_SMR_cc', 'p_HEIDI_cc', 'b_SMR_thc', 'p_SMR_thc', 'p_HEIDI_thc', 'b_SMR_bng', 'p_SMR_bng', 'p_HEIDI_bng']].head(40).to_string(float_format=lambda v: f'{v:.3g}'))
# S1：seismic 补充表（需先运行 21、22；结果存于 results/v2/seismic）
import os
if os.path.exists(V + 'seismic/S1_sensitivity_with_FDR.tsv'):
    S1 = pd.concat([pd.read_csv(f, sep='\t').assign(dataset_annotation=f.split('assoc_')[1][:-4]) for f in sorted(glob.glob(V + 'seismic/assoc_*.tsv'))])
    with pd.ExcelWriter(OUT, mode='a', engine='openpyxl', if_sheet_exists='replace') as xw:
        S1.to_excel(xw, sheet_name='S1_seismic', index=False)
        pd.read_csv(V + 'seismic/S1_sensitivity_with_FDR.tsv', sep='\t').to_excel(xw, sheet_name='S1_sensitivity', index=False)
