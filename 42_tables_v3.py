# 42：v3 补充表。以 v2 xlsx 为底，加二审新增表（P6 ρ、P9 UKB-PPP 可信集共定位、P10 eQTL 窗口敏感性、T6b TSH 异质性），说明页改为英文
import pandas as pd, openpyxl, shutil
V = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'; R = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/'
IN, OUT = R + 'thyroid_casecase_proteome_MR_results_v2.xlsx', R + 'thyroid_casecase_proteome_MR_results_v3.xlsx'
shutil.copy(IN, OUT)
NEW = {'T6b_TSH_heterogeneity': V + 'tsh_heterogeneity.tsv', 'P6_ldsc_rho': V + 'P6_ldsc_rho.tsv', 'P6_rho_sensitivity': V + 'P6_rho_sensitivity.tsv',
       'P9_UKBPPP_CS_coloc': V + 'P9_ukbppp_cs_coloc.tsv', 'P9_UKBPPP_credible_sets': V + 'ukbppp_opentargets/ukbppp_cs_summary.tsv',
       'P10_eQTL_coloc_500kb': V + 'P10_eqtl_coloc_500kb.tsv', 'P10_GNMT_eQTL_window': V + 'P10_GNMT_eqtl_window.tsv',
       'Fig4_evidence_matrix': V + 'fig4_evidence_matrix.tsv'}
README = {
 'T1_instruments': 'Lead cis-pQTL instruments (UKB-PPP Sun et al. 2023 ST10; deCODE Ferkingstad et al. 2021 ST2, rank-1 cis), with MHC flag and 1000 Genomes rsIDs',
 'T2_wald_all': 'All Wald-ratio estimates for the three outcomes, LD proxies and Steiger direction',
 'T3_triangulation': 'Per protein and platform: ThC, BNG and case-case estimates; Delta test (rho = 0.0926); FDR, Bonferroni and classification',
 'T4_coloc_abf': 'coloc.abf for candidates: INTERVAL/AGES pQTL and GTEx v10 thyroid eQTL (full +/-1 Mb cis window) x three outcomes; p12 = 1e-5 and 5e-6',
 'T5_SMR_HEIDI': 'GTEx v10 thyroid SMR/HEIDI: probes significant for any outcome (Bonferroni, HEIDI >= 0.01), results for all three outcomes',
 'T6_TSH_control': 'TSH positive control MR (Zhou et al. 2020 instruments; 85 selected, 81 used for case-case and BNG, 80 for ThC)',
 'T6b_TSH_heterogeneity': 'Cochran Q, I2 and MR-Egger intercept for the TSH positive control',
 'T7_SuSiE': 'SuSiE (L = 5, 1000 Genomes EUR LD) with coloc.susie',
 'P1_MDE_summary': 'Bounds on the null: MDE (80% power, nominal and Bonferroni alpha), share of 95% CIs inside OR 1/c to c, KS test',
 'P1_MDE_per_protein': 'MDE and CI flags per protein', 'P1_slope_benchmark': 'Genome-wide SNP null benchmark for the case-case vs Delta slope and correlation (1,000 draws)',
 'P2_attrition': 'Instrument attrition per outcome and platform', 'P2_attrition_detail': 'Reason for each instrument that was not directly matched',
 'P3_FinnGen_delta': 'FinnGen R12 look-up of Delta for candidates (C3_THYROID_GLAND_EXALLC; E4_GOITREMULTINOD); FinnGen is a component of the discovery case-control GWASs',
 'P4_coloc_abf_deCODE': 'coloc.abf with genome-wide deCODE statistics (lead cis-pQTL +/-500 kb): SIRPA, GNMT, ATM/KDELC2, TGM4, OMG',
 'P4_susie_deCODE': 'SuSiE and coloc.susie for the same deCODE regions',
 'P5_leave_lead_out': 'Leave-lead-out estimates from secondary cis signals (r2 < 0.05 with the lead)',
 'P6_ldsc_rho': 'Cross-trait LDSC intercepts between the three outcome GWASs (thc:bng intercept used as rho for SE(Delta))',
 'P6_rho_sensitivity': 'Delta P values and Bonferroni hits for rho = 0.058 to 0.117',
 'P8_TSH_lookup_PAV': 'Candidate instruments in the Williams et al. 2023 TSH GWAS, share of ThC association via TSH, PAV flags',
 'P9_UKBPPP_CS_coloc': 'Discovery-platform colocalization: UKB-PPP SuSiE-inf 95% credible sets (Open Targets Platform 26.09) vs outcome SuSiE or single-signal ABF, coloc.bf_bf (p12 = 5e-6 and 1e-5)',
 'P9_UKBPPP_credible_sets': 'Summary of the UKB-PPP credible sets used in P9',
 'P10_eQTL_coloc_500kb': 'Sensitivity: thyroid eQTL coloc.abf restricted to +/-500 kb around the eQTL lead (same window as the pQTL analyses)',
 'P10_GNMT_eQTL_window': 'GNMT thyroid eQTL coloc.abf by window size (+/-1 Mb, 500 kb, 250 kb)',
 'Fig4_evidence_matrix': 'Values shown in the Figure 4c evidence matrix',
 'S1_seismic': 'seismic cell-type associations (GSE182416 global/subtype; GSE193581) x case-case, ThC, BNG, TSH; one-sided, BH-FDR within GWAS',
 'S1_sensitivity': 'GSE182416: MAGMA gene-property, scDRS and Cauchy-combined P with BH-FDR',
 'V_class_changes_v1_v2': 'Classification changes after replacing the ThC outcome file (GCST90627775 -> GCST90627763)'}
wb = openpyxl.load_workbook(OUT); del wb['说明']; wb.save(OUT)
with pd.ExcelWriter(OUT, mode='a', engine='openpyxl', if_sheet_exists='replace') as xw:
    for k, f in NEW.items(): pd.read_csv(f, sep='\t').to_excel(xw, sheet_name=k, index=False)
wb = openpyxl.load_workbook(OUT)
order = [s for s in README if s in wb.sheetnames]; missing = [s for s in wb.sheetnames if s not in README]
ws = wb.create_sheet('README', 0); ws.append(['Sheet', 'Content'])
for s in order: ws.append([s, README[s]])
ws.column_dimensions['A'].width = 26; ws.column_dimensions['B'].width = 140
wb._sheets = [wb['README']] + [wb[s] for s in order] + [wb[s] for s in missing if s != 'README']
wb.save(OUT); print('sheets:', wb.sheetnames, '| 未写说明:', [s for s in missing if s != 'README'])
# 中文单元格译为英文（投稿用）
import re
TR = {'蛋白工具（观察值，763）': 'Protein instruments (observed, GCST90627763)', '1 cis 工具蛋白': '1 Proteins with a cis instrument', '2 去 MHC 后': '2 After MHC exclusion',
      '3 直接匹配': '3 Directly matched', '4 最终检验': '4 Tested', '代理 SNP 补齐（计入检验）': 'Proxy SNP, 1000G EUR (tested)',
      '经 1000G 高覆盖面板代理补齐（缺失/插入或 EUR.bim 外 SNV，计入检验）': 'Proxy from 1000G high-coverage panel (indel or off-panel SNV; tested)',
      'SNV 不在结局中且无 1000G EUR rsID': 'SNV absent from outcome, no 1000G EUR rsID', 'SNV 不在结局中，无 r²≥0.8 可用代理': 'SNV absent from outcome, no proxy with r2 >= 0.8',
      'chrX（结局无 chrX）': 'chrX (outcome has no chrX)', '回文 SNP，EAF 0.42–0.58 无法定向': 'Palindromic SNP, EAF 0.42-0.58, not orientable',
      '缺失/插入变异，结局中无且无可用代理': 'Indel absent from outcome, no usable proxy', '无结局 SuSiE 可信集': 'No outcome SuSiE credible set',
      'ThC特异': 'ThC-specific', 'BNG特异': 'BNG-specific', '共享': 'Shared', '共享-BNG更强': 'Shared, BNG-dominant', '共享-ThC更强': 'Shared, ThC-dominant', '未定': 'Unclassified'}
cj = re.compile('[一-鿿]'); wb = openpyxl.load_workbook(OUT); left = set()
for ws in wb.worksheets:
    for row in ws.iter_rows():
        for c in row:
            v = c.value
            if isinstance(v, str) and cj.search(v):
                t = TR.get(v)
                if t is None and v.startswith('未匹配：'): t = 'Not matched: ' + TR.get(v[4:], v[4:])
                if t is None or cj.search(t): left.add((ws.title, v))
                else: c.value = t
wb.save(OUT); print('未翻译:', left)
