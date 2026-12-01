# 汇总结果表（xlsx）与 SMR 三结局合并
import pandas as pd, numpy as np, glob
R = '/tmp/tmr/res/'; OUT = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/'
smr = []
for k in ['cc', 'thc', 'bng']:
    d = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(R + f'smr/{k}_chr*.smr'))]).dropna(subset=['p_SMR'])
    d['thr'] = 0.05 / len(d); d['outcome'] = k; smr.append(d)
smr = pd.concat(smr)
sig = smr[(smr.p_SMR < smr.thr) & (smr.p_HEIDI >= 0.01)]
w = smr.pivot_table(index=['probeID', 'Gene', 'ProbeChr', 'Probe_bp'], columns='outcome', values=['b_SMR', 'se_SMR', 'p_SMR', 'p_HEIDI'], aggfunc='first')
w.columns = [f'{a}_{b}' for a, b in w.columns]; w = w.reset_index()
w = w[w.probeID.isin(sig.probeID)].sort_values('p_SMR_cc')
tri = pd.read_csv(R + 'triangulation.tsv', sep='\t')
col = pd.read_csv(R + 'coloc_results.tsv', sep='\t')
st = pd.read_csv(R + 'wald_steiger.tsv', sep='\t', dtype={'chr': str})
tsh = pd.read_csv(R + 'tsh_mr.tsv', sep='\t')
sl = pd.read_csv(R + 'collider_slope.tsv', sep='\t')
ivs = pd.concat([pd.read_csv('/tmp/tmr/pqtl/UKBPPP_cis.tsv', sep='\t'), pd.read_csv('/tmp/tmr/pqtl/deCODE_cis.tsv', sep='\t').query('rank == 1')])
with pd.ExcelWriter(OUT + 'thyroid_casecase_proteome_MR_results.xlsx') as xw:
    pd.DataFrame({'表': ['T1_instruments', 'T2_wald_all', 'T3_triangulation', 'T4_coloc', 'T5_SMR_HEIDI', 'T6_TSH_control', 'T7_collider_slope'],
                  '内容': ['cis-pQTL 工具变量（UKB-PPP ST10 合并队列先导 cis 位点；deCODE ST02 rank1 先导 cis 位点；含 MHC 标记）',
                         '三套结局全部 Wald 比值估计、LD 代理、Steiger 方向检验',
                         '每个蛋白×平台：ThC / BNG / case-case 估计，Δ 检验，FDR，SlopeHunter 校正后 case-case，特异性分类',
                         '候选蛋白 coloc.abf（INTERVAL/AGES pQTL 与 GTEx V10 甲状腺 eQTL × 三结局；p12=1e-5 与 5e-6）',
                         'GTEx V10 甲状腺 cis-eQTL SMR：任一结局 Bonferroni 显著且 HEIDI≥0.01 的探针在三结局中的结果',
                         'TSH 阳性对照 MR（Zhou 2020，81 个工具变量）',
                         'SlopeHunter 与 CWLS 指示事件偏倚校正斜率（BNG 为发病，case-case 为进展）']}).to_excel(xw, '说明', index=False)
    ivs.to_excel(xw, 'T1_instruments', index=False)
    st.to_excel(xw, 'T2_wald_all', index=False)
    tri.sort_values('p_cc').to_excel(xw, 'T3_triangulation', index=False)
    col.to_excel(xw, 'T4_coloc', index=False)
    w.to_excel(xw, 'T5_SMR_HEIDI', index=False)
    tsh.to_excel(xw, 'T6_TSH_control', index=False)
    sl.to_excel(xw, 'T7_collider_slope', index=False)
print('SMR 显著+HEIDI 通过：', sig.groupby('outcome').size().to_dict())
cc = w[(w.p_SMR_cc < 0.05 / len(smr[smr.outcome == 'cc']))]
print(cc[['Gene', 'ProbeChr', 'b_SMR_cc', 'p_SMR_cc', 'p_HEIDI_cc', 'b_SMR_thc', 'p_SMR_thc', 'b_SMR_bng', 'p_SMR_bng', 'p_HEIDI_thc', 'p_HEIDI_bng']].to_string(float_format=lambda v: f'{v:.3g}'))
