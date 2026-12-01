# 38：图 4 候选蛋白：三结局森林图（a）、Δ 主分析与 FinnGen 查找（b）、证据矩阵（c）
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np
x = pd.read_csv(V + 'triangulation_v2.tsv', sep='\t')
SEL = [('UKBPPP', 'TYMP', 'ThC-specific'), ('UKBPPP', 'LY9', 'ThC-specific'), ('deCODE', 'SIRPA', 'ThC-specific'), ('deCODE', 'TGM4', 'ThC-specific'),
       ('deCODE', 'OMG', 'ThC-specific'), ('deCODE', 'GNMT', 'Unclassified'), ('UKBPPP', 'SDCCAG8', 'Shared, ThC-stronger'), ('UKBPPP', 'CEP170', 'Shared, ThC-stronger'),
       ('deCODE', 'KDELC2', 'Shared, ThC-stronger'), ('UKBPPP', 'SUSD4', 'Δ only'), ('UKBPPP', 'TG', 'Shared, BNG-stronger')]
R = [x[(x.source == s) & (x.gene == g)].iloc[0] for s, g, _ in SEL]; n = len(R); Y = np.arange(n)[::-1]
ab = pd.concat([pd.read_csv(V + 'coloc_abf_v2.tsv', sep='\t'), pd.read_csv(V + 'P4_coloc_abf_deCODE.tsv', sep='\t')])
su = pd.concat([pd.read_csv(V + 'susie_coloc_v2.tsv', sep='\t'), pd.read_csv(V + 'P4_susie_deCODE.tsv', sep='\t')])
p9 = pd.read_csv(V + 'P9_ukbppp_cs_coloc.tsv', sep='\t'); fg = pd.read_csv(V + 'P3_FinnGen_delta.tsv', sep='\t')
p8 = pd.read_csv(V + 'P8_TSH_lookup_PAV.tsv', sep='\t'); p5 = pd.read_csv(V + 'P5_leave_lead_out.tsv', sep='\t')
def mx(t, pre, g, o, col='PP.H4'):
    q = t[t.label.str.startswith(pre + g + ('_' if pre in ('pQTL:', '') else '')) & (t.outcome == o)] if pre != 'eQTL:' else t[(t.label == 'eQTL:' + g) & (t.outcome == o)]
    return q[col].max() if len(q) and q[col].notna().any() else np.nan
def mat(s, g):
    u = p9[(p9.gene == g) & (p9.p12 == 5e-6) & (p9.outcome == 'thc')] if s == 'UKBPPP' else p9.iloc[0:0]
    q = su[(su.label.str.startswith(g + '_') | (su.label == f'eqtl_{g}')) & (su.outcome == 'thc')]
    sus = q.max_H4.max() if len(q) and q.max_H4.notna().any() else (-1.0 if len(q) else np.nan)   # -1：已运行但无可信集
    t8 = p8[(p8.source == s) & (p8.gene == g)]; t5 = p5[(p5.source == s) & (p5.gene == g)]; tf = fg[(fg.source == s) & (fg.gene == g)]
    pav = t8.deCODE_PAV_same_gene.iloc[0] if len(t8) else np.nan
    return {'pQTL coloc\nThC': mx(ab, 'pQTL:', g, 'thc'), 'pQTL coloc\nBNG': mx(ab, 'pQTL:', g, 'bng'),
            'UKB-PPP CS\ncoloc ThC': u['PP.H4'].max() if len(u) else np.nan,
            'eQTL coloc\nThC': mx(ab, 'eQTL:', g, 'thc'), 'eQTL coloc\nBNG': mx(ab, 'eQTL:', g, 'bng'), 'SuSiE\nThC': sus,
            'FinnGen\nP_Δ': tf.p_delta_FG.iloc[0] if len(tf) else np.nan, 'TSH share\nof ThC (%)': t8.TSH_share_thc.iloc[0] * 100 if len(t8) and pd.notna(t8.TSH_share_thc.iloc[0]) else np.nan,
            'PAV in LD': {'Y': 1.0, 'N': 0.0}.get(pav, np.nan),
            'Secondary\ncis P (ThC)': t5.p_thc_sec.iloc[0] if len(t5) and pd.notna(t5.p_thc_sec.iloc[0]) else np.nan}
MT = pd.DataFrame([mat(s, g) for s, g, _ in SEL])
e5 = pd.read_csv(V + 'P10_eqtl_coloc_500kb.tsv', sep='\t')   # ±500 kb 窗口敏感性；与主窗口差 >0.3 时在格内括注
ALT = {}
for i, (s_, g, _) in enumerate(SEL):
    for o, col in [('thc', 'eQTL coloc\nThC'), ('bng', 'eQTL coloc\nBNG')]:
        v5 = mx(e5, 'eQTL:', g, o)
        if pd.notna(v5) and pd.notna(MT.loc[i, col]) and abs(v5 - MT.loc[i, col]) > 0.3: ALT[(i, col)] = v5
MT.to_csv(V + "fig4_evidence_matrix.tsv", sep="\t", index=False)
fig = plt.figure(figsize=(W2, 100 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[2.0, 1.2, 3.7], wspace=0.06, left=0.165, right=0.945, top=0.8, bottom=0.13)
a, b, c = [fig.add_subplot(gs[0, i]) for i in range(3)]
lab = [f"{NM.get(r.gene, r.gene)} ({'UKB-PPP' if r.source == 'UKBPPP' else 'deCODE'})" for r in R]
for yy in Y[::2]:
    c.axhspan(yy - 0.5, yy + 0.5, color='#F5F5F5', lw=0, zorder=0)
    for ax in (a, b): ax.axhspan(yy - 0.5, yy + 0.5, color='#F5F5F5', lw=0, zorder=0)
for i, r in enumerate(R):
    for k, off in [('thc', 0.22), ('bng', 0), ('cc', -0.22)]:
        bb, se = r[f'b_{k}'], r[f'se_b_{k}']
        a.plot(np.exp([bb - 1.96 * se, bb + 1.96 * se]), [Y[i] + off] * 2, c=C[k], lw=0.9)
        a.scatter(np.exp(bb), Y[i] + off, c=C[k], s=10, zorder=3, label={'thc': 'ThC vs controls', 'bng': 'BNG vs controls', 'cc': 'ThC vs BNG'}[k] if i == 0 else None)
a.axvline(1, c='k', lw=0.5, ls='--'); logx(a, [0.25, 0.5, 1, 2, 4, 8]); a.set_xlim(0.22, 12)
a.set_yticks(Y); a.set_yticklabels(lab); a.set_ylim(-0.6, n - 0.4); a.set_xlabel('OR per SD (95% CI)')
fig.text(0.005, 0.965, 'a', fontsize=8.5, fontweight='bold')
a.legend(loc='lower left', bbox_to_anchor=(-0.02, 1.005), ncol=1, fontsize=6, handletextpad=0.1, columnspacing=0.6, borderaxespad=0)
for i, r in enumerate(R):
    b.errorbar(r.delta, Y[i] + 0.14, xerr=1.96 * r.se_delta, fmt='o', c=C['cc'], ms=2.8, lw=0.9, label='Main' if i == 0 else None)
    q = fg[(fg.source == r.source) & (fg.gene == r.gene)].dropna(subset=['delta_FG'])
    if len(q): b.errorbar(q.delta_FG.iloc[0], Y[i] - 0.14, xerr=1.96 * q.se_delta_FG.iloc[0], fmt='s', c=C['fg'], ms=2.8, lw=0.9, label='FinnGen look-up' if 'FinnGen look-up' not in b.get_legend_handles_labels()[1] else None)
    if r.p_delta < 0.05 / (1922 if r.source == 'UKBPPP' else 1321): b.text(1.95, Y[i], '*', fontsize=8, ha='right', va='center')
b.axvline(0, c='k', lw=0.5, ls='--'); b.set_xlim(-2, 2); b.set_yticks(Y); b.set_yticklabels([]); b.set_ylim(-0.6, n - 0.4)
b.set_xlabel('Δ = β_ThC − β_BNG (log OR)'); fig.text(0.42, 0.965, 'b', fontsize=8.5, fontweight='bold')
b.legend(loc='lower left', bbox_to_anchor=(0, 1.005), ncol=1, fontsize=6, handletextpad=0.1, columnspacing=0.6, borderaxespad=0)
# c 证据矩阵
from matplotlib.colors import LinearSegmentedColormap
cmP = LinearSegmentedColormap.from_list('pp', ['#FFFFFF', '#CBB7E0', '#5E3C99']); cmQ = LinearSegmentedColormap.from_list('q', ['#FFFFFF', '#F6C48A', '#C45A00'])
cols = list(MT.columns); m = len(cols)
for j, col in enumerate(cols):
    for i in range(n):
        v = MT.iloc[i, j]; yy = Y[i]
        if pd.isna(v): fc, txt, tc = '#F0F0F0', '–', '#999999'
        elif v == -1: fc, txt, tc = '#F7F7F7', 'no CS', '#777777'
        elif 'coloc' in col or 'SuSiE' in col: fc, txt, tc = cmP(v), f'{v:.2f}', 'white' if v > 0.7 else 'k'
        elif 'P_Δ' in col or 'cis P' in col: s_ = min(-np.log10(v), 4) / 4; fc, txt, tc = cmQ(s_), f'{v:.2g}', 'white' if s_ > 0.7 else 'k'
        elif 'TSH' in col: fc, txt, tc = cmQ(min(v, 40) / 40), f'{v:.0f}', 'white' if v > 28 else 'k'
        else: fc, txt, tc = ('#7F7F7F', 'Yes', 'white') if v == 1 else ('#FFFFFF', 'No', 'k')
        if (i, col) in ALT: txt = f'{txt}†'
        c.add_patch(plt.Rectangle((j - 0.48, yy - 0.46), 0.96, 0.92, fc=fc, ec='#DDDDDD', lw=0.4)); c.text(j, yy, txt, ha='center', va='center', fontsize=6, color=tc)
c.set_xlim(-0.55, m - 0.45); c.set_ylim(-0.6, n - 0.4); c.set_yticks([]); c.set_xticks(range(m)); c.set_xticklabels(['pQTL coloc, ThC', 'pQTL coloc, BNG', 'UKB-PPP CS, ThC', 'eQTL coloc, ThC', 'eQTL coloc, BNG', 'SuSiE, ThC', 'FinnGen P_Δ', 'TSH share (%)', 'PAV in LD', 'Secondary cis P'], fontsize=6, rotation=40, ha='left', rotation_mode='anchor')
c.xaxis.tick_top(); c.tick_params(axis='x', length=0, pad=2); [c.spines[s].set_visible(False) for s in ('left', 'bottom', 'top', 'right')]
for xx in (1.5, 2.5, 5.5): c.axvline(xx, c='white', lw=2)
fig.text(0.585, 0.965, 'c', fontsize=8.5, fontweight='bold')
ft = ", ".join(f"{k.split(chr(10))[1]} {v:.2f}" for (i, k), v in ALT.items())
fig.text(0.585, 0.045, f'† ±1 Mb eQTL window; with ±500 kb, GNMT eQTL PP.H4 {ft}\n(Supplementary Table P10).', fontsize=6, va='top', color='#444444')
save(fig, 'Fig4_candidate_evidence')
