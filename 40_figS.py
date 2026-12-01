# 40：补充图 S1 共定位热图、S2 细胞类型富集、S3 GNMT 区域图、S4 工具变量流失
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np
import importlib; L5 = importlib.import_module('37_fig5_locus')
# S1
ab = pd.concat([pd.read_csv(V + 'coloc_abf_v2.tsv', sep='\t'), pd.read_csv(V + 'P4_coloc_abf_deCODE.tsv', sep='\t'),
                pd.read_csv(V + 'coloc_22q13_neighbours.tsv', sep='\t').query("label == 'eQTL:SCO2'")])
SRC = {'GCST9024': 'INTERVAL', 'GCST900': 'AGES', 'deCODE': 'deCODE (genome-wide)'}
def nice(l):
    t, r = l.split(':'); g = r.split('_')[0]
    if t == 'eQTL': return f'{NM.get(g, g)} · GTEx thyroid eQTL'
    acc = r.split('_')[1]; src = next(v for k, v in SRC.items() if k in r)
    return f"{NM.get(g, g)} · {src} pQTL" + ('' if acc == 'deCODE' else f' ({acc})')
P = ab.pivot_table(index='label', columns='outcome', values='PP.H4', aggfunc='max')[['thc', 'bng', 'cc']]
H3 = ab.pivot_table(index='label', columns='outcome', values='PP.H3', aggfunc='max')[['thc', 'bng', 'cc']]
P['g'] = [nice(l) for l in P.index]; P = P.sort_values('g'); H3 = H3.loc[P.index]
fig, ax = plt.subplots(figsize=(W1, (len(P) * 3.1 + 22) * MM)); fig.subplots_adjust(left=0.6, right=0.98, top=0.93, bottom=0.04)
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list('pp', ['#FFFFFF', '#CBB7E0', '#5E3C99'])
for i, (lab, r) in enumerate(P.iterrows()):
    for j, k in enumerate(['thc', 'bng', 'cc']):
        v = r[k]; h = H3.loc[lab, k]; yy = len(P) - 1 - i
        ax.add_patch(plt.Rectangle((j - 0.47, yy - 0.45), 0.94, 0.9, fc=cm(v) if pd.notna(v) else '#F0F0F0', ec='white', lw=0.5))
        ax.text(j, yy, f'{v:.2f}' if pd.notna(v) else '–', ha='center', va='center', fontsize=6, color='white' if v > 0.7 else 'k')
        if pd.notna(h) and h > 0.8: ax.scatter(j + 0.36, yy + 0.25, s=4, c='#C45A00', marker='o', lw=0)
ax.set_xlim(-0.5, 2.5); ax.set_ylim(-0.6, len(P) - 0.4); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(['ThC', 'BNG', 'ThC vs BNG']); ax.xaxis.tick_top()
ax.set_yticks(range(len(P))[::-1]); ax.set_yticklabels(P.g, fontsize=6); ax.tick_params(length=0); [ax.spines[s].set_visible(False) for s in ax.spines]
ax.set_title('coloc.abf PP.H4', fontsize=6.5, pad=14, loc='center')
save(fig, 'FigS1_coloc_heatmap')
# S2 细胞类型富集
S = pd.read_csv(V + 'seismic/S1_sensitivity_with_FDR.tsv', sep='\t'); Lu = pd.read_csv(V + 'seismic/assoc_lu_ct_tissue.tsv', sep='\t')
GW = [('TSH', 'TSH'), ('BNG', 'BNG'), ('ThC', 'ThC'), ('casecase', 'ThC vs BNG')]
ME = [('FDR_seismic', 'seismic'), ('FDR_magma', 'MAGMA gene-property'), ('FDR_scdrs', 'scDRS')]
cmF = LinearSegmentedColormap.from_list('f', ['#FFFFFF', '#9ECAE1', '#08306B'])
def heat(ax, M, rows, colgroups, title):
    for gi, (glab, cols) in enumerate(colgroups):
        for j, (key, clab) in enumerate(cols):
            x0 = gi * (len(cols) + 0.6) + j
            for i, r in enumerate(rows):
                v = M.get((r, key), np.nan); yy = len(rows) - 1 - i; s_ = min(-np.log10(v), 3) / 3 if pd.notna(v) else 0
                ax.add_patch(plt.Rectangle((x0 - 0.47, yy - 0.45), 0.94, 0.9, fc=cmF(s_) if pd.notna(v) else '#F0F0F0', ec='white', lw=0.4))
                if pd.notna(v) and v < 0.05: ax.text(x0, yy, '*', ha='center', va='center', color='white' if s_ > 0.6 else 'k', fontsize=7)
            ax.text(x0, len(rows) - 0.3, clab, rotation=55, ha='left', va='bottom', fontsize=6, rotation_mode='anchor')
        ax.text(gi * (len(cols) + 0.6) + (len(cols) - 1) / 2, -1.2, glab, ha='center', va='top', fontsize=6, fontweight='bold')
    ax.set_xlim(-0.6, len(colgroups) * (len(colgroups[0][1]) + 0.6) - 0.9); ax.set_ylim(-1.9, len(rows) + 2.6)
    ax.set_yticks(range(len(rows))[::-1]); ax.set_yticklabels(rows, fontsize=6); ax.set_xticks([]); ax.tick_params(length=0)
    [ax.spines[s].set_visible(False) for s in ax.spines]; ax.set_title(title, fontsize=6.5, pad=2)
fig = plt.figure(figsize=(W2, 185 * MM)); g2 = fig.add_gridspec(2, 2, height_ratios=[22, 13], width_ratios=[12.8, 5.2], hspace=0.16, wspace=0.32, left=0.1, right=0.99, top=0.93, bottom=0.035)
for k, (ann, ttl, pos) in enumerate([('hong_ct_sub', 'Normal thyroid (GSE182416), cell subtypes; C0–C4 are thyrocyte subclusters', g2[0, :]), ('hong_ct_global', 'Normal thyroid (GSE182416), global cell types', g2[1, 0])]):
    d = S[S.dataset_annotation == ann]; M = {}
    for _, r in d.iterrows():
        for col, ml in ME: M[(r.cell_type, f'{col}|{r.gwas}')] = r[col]
    rows = sorted(d.cell_type.unique(), key=lambda c: (not c.startswith('C') or len(c) > 2, c))
    ax = fig.add_subplot(pos); heat(ax, M, rows, [(ml, [(f'{col}|{g}', gl) for g, gl in GW]) for col, ml in ME], ttl); plab(ax, 'ab'[k], x=-0.09 if k == 0 else -0.14, y=1.0)
M = {(r.cell_type, r.gwas): r.FDR for _, r in Lu.iterrows()}; ax = fig.add_subplot(g2[1, 1])
heat(ax, M, sorted(Lu.cell_type.unique()), [('seismic', [(g, gl) for g, gl in GW])], 'PTC/ATC tumours (GSE193581)'); plab(ax, 'c', x=-0.75, y=1.0)
fig.text(0.99, 0.004, 'Colour: −log$_{10}$ FDR (capped at 3); * FDR < 0.05', ha='right', fontsize=6, color='#555555')
save(fig, 'FigS2_celltype_enrichment')
# S3 GNMT 区域（6p21.1）
ch, lead, lo, hi = 6, 'rs6940814', 42_750_000, 43_150_000
dg = pd.read_csv(L5.T + 'coloc/GNMT_deCODE.tsv', sep='\t').rename(columns={'hm_rsid': 'rsid', 'hm_pos': 'pos', 'p_value': 'p'}); dg = dg[(dg.pos >= lo) & (dg.pos <= hi)]
oc = {k: L5.outcome(f, ch, lo, hi) for k, f in [('thc', 'GCST90627763'), ('bng', 'GCST90627740'), ('cc', 'casecase')]}
ca = pd.concat([pd.read_csv(V + 'coloc_abf_v2.tsv', sep='\t'), pd.read_csv(V + 'P4_coloc_abf_deCODE.tsv', sep='\t')])
f2 = lambda v: f'{v:.2f}'; e5 = pd.read_csv(V + 'P10_eqtl_coloc_500kb.tsv', sep='\t')
TR = [(dg, 'deCODE pQTL (SomaScan), GNMT', f"PP.H4: ThC {f2(L5.h4(ca, 'pQTL:GNMT_deCODE', 'thc'))}; BNG {f2(L5.h4(ca, 'pQTL:GNMT_deCODE', 'bng'))}"),
      (L5.eq('GNMT'), 'GTEx v10 thyroid eQTL, GNMT', f"PP.H4, ±1 Mb: ThC {f2(L5.h4(ca, 'eQTL:GNMT', 'thc'))}, BNG {f2(L5.h4(ca, 'eQTL:GNMT', 'bng'))}\n±500 kb: ThC {f2(L5.h4(e5, 'eQTL:GNMT', 'thc'))}, BNG {f2(L5.h4(e5, 'eQTL:GNMT', 'bng'))}"),
      (oc['thc'], 'ThC case–control', None), (oc['bng'], 'BNG case–control', None), (oc['cc'], 'ThC vs BNG (case–case)', None)]
fig = L5.locus('GNMT', ch, lead, lo, hi, TR, {'GNMT'}, cbar=2); save(fig, 'FigS3_GNMT_locus')
# S4 工具变量流失
A = pd.read_csv(V + 'P2_attrition.tsv', sep='\t'); cols = list(A.columns)
EN = {'未匹配：SNV 不在结局中且无 1000G EUR rsID': 'SNV absent, no 1000G EUR rsID', '未匹配：SNV 不在结局中，无 r²≥0.8 可用代理': 'SNV absent, no proxy (r² ≥ 0.8)',
      '未匹配：chrX（结局无 chrX）': 'chrX (not in outcome)', '未匹配：回文 SNP，EAF 0.42–0.58 无法定向': 'Palindromic, EAF 0.42–0.58',
      '未匹配：缺失/插入变异，结局中无且无可用代理': 'Indel absent, no proxy'}
REC = {'未匹配：代理 SNP 补齐（计入检验）': 'Proxy (1000G EUR)', '未匹配：经 1000G 高覆盖面板代理补齐（缺失/插入或 EUR.bim 外 SNV，计入检验）': 'Proxy (1000G high-coverage panel)'}
fig, axs = plt.subplots(1, 2, figsize=(W2, 62 * MM), sharey=True); fig.subplots_adjust(left=0.13, right=0.99, top=0.85, bottom=0.3, wspace=0.08)
loss_c = ['#7F7F7F', '#A6A6A6', '#C9C9C9', '#5E3C99', '#B2ABD2']; rec_c = ['#1B9E77', '#66C2A5']
ON = [('cc', 'ThC vs BNG'), ('thc', 'ThC vs controls'), ('bng', 'BNG vs controls')]
for ax, pf, ttl in zip(axs, ['UKBPPP', 'deCODE'], ['UKB-PPP (Olink), 2,058 cis-instrumented proteins', 'deCODE (SomaScan), 1,881 cis-instrumented proteins']):
    for i, (o, ol) in enumerate(ON):
        r = A[(A.outcome == o) & (A.platform == pf)].iloc[0]; y = 2 - i; x0 = 0
        segs = [('Direct match', r[cols[4]], C['cc'])] + [(REC[k], r[k], cc) for k, cc in zip(REC, rec_c)]
        segs += [(EN[k], r[k], cc) for k, cc in zip(EN, loss_c)] + [('MHC excluded', r[cols[2]] - r[cols[3]], '#E0E0E0')]
        for j_, (lab, n, c_) in enumerate(segs):
            ax.barh(y, n, left=x0, color=c_, height=0.6, label=lab if i == 0 else None); x0 += n
            if j_ == 2: ax.plot([x0, x0], [y - 0.38, y + 0.38], c='k', lw=0.8)
        x0t = x0
        ax.text(x0t + 15, y, f"{int(r[cols[-1]]):,} tested", va='center', fontsize=6)
    ax.set_title(ttl, fontsize=6.5); ax.set_xlim(0, 2450 if pf == 'UKBPPP' else 2250); ax.set_xticks(range(0, 2001, 500)); ax.set_xlabel('Proteins (left of the black tick: tested)')
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([l for _, l in ON])
h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=5, fontsize=6, frameon=False, bbox_to_anchor=(0.56, 0.0), handlelength=1, columnspacing=0.8)
plab(axs[0], 'a', x=-0.25, y=1.1); plab(axs[1], 'b', x=-0.04, y=1.1)
save(fig, 'FigS4_instrument_attrition')
