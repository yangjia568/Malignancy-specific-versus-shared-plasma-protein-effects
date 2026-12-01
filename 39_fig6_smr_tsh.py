# 39：图 6 SMR 分解（a）与 TSH 阳性对照（b）
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np
s = pd.read_csv(V + 'smr_heidi_v2.tsv', sep='\t'); s = s[(s.p_SMR_cc < 0.05 / 11394) & (s.p_HEIDI_cc >= 0.01)]
ORD = [('NRG1', '8p12'), ('MECOM', '3q26'), ('FOXA2', '20p11'), ('LINC00261', '20p11'), ('LNCNEF', '20p11'), ('ENSG00000259531', '15q21')]
fig = plt.figure(figsize=(W2, 72 * MM))
gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.75, left=0.165, right=0.865, top=0.86, bottom=0.16)
ax = fig.add_subplot(gs[0, 0]); plab(ax, 'a', x=-0.3, y=1.12)
yy = {g: 6 - i + (0 if i < 2 else -0.6) for i, (g, _) in enumerate(ORD)}
ax.axhspan(4.4, 6.5, color='#FBECEB', lw=0, zorder=0); ax.axhspan(-0.4, 3.9, color='#EAF2FA', lw=0, zorder=0)
ax.text(1.02, 5.45, 'ThC-driven', transform=ax.get_yaxis_transform(), color=C['thc'], fontweight='bold', va='center', fontsize=6.3)
ax.text(1.02, 1.75, 'Driven by\nthe benign\ncomparator', transform=ax.get_yaxis_transform(), color=C['bng'], fontweight='bold', va='center', fontsize=6.3)
for g, band in ORD:
    r = s[s.Gene == g].iloc[0]
    for k, off, lab in [('cc', 0.25, 'ThC vs BNG (case–case)'), ('thc', 0, 'ThC vs controls'), ('bng', -0.25, 'BNG vs controls')]:
        b, se, hp = r[f'b_SMR_{k}'], r[f'se_SMR_{k}'], r[f'p_HEIDI_{k}']
        ax.plot([b - 1.96 * se, b + 1.96 * se], [yy[g] + off] * 2, c=C[k], lw=0.9)
        ax.scatter(b, yy[g] + off, s=14, c='white' if hp < 0.01 else C[k], edgecolor=C[k], lw=0.8, zorder=3, label=lab if g == 'NRG1' else None)
ax.axvline(0, c='k', lw=0.5, ls='--')
ax.set_yticks(list(yy.values())); ax.set_yticklabels([f'{g if not g.startswith("ENSG") else "ENSG00000259531"} ({b})' for g, b in ORD], fontsize=6)
ax.set_ylim(-0.4, 6.5); ax.set_xlabel('b$_{SMR}$ per SD higher thyroid expression (log OR, 95% CI)')
ax.set_title('Thyroid eQTL SMR: the six case–case probes', pad=16)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker='o', ls='', c=C[k], ms=3.5, label=l) for k, l in [('cc', 'ThC vs BNG (case–case)'), ('thc', 'ThC vs controls'), ('bng', 'BNG vs controls')]], loc='lower left', bbox_to_anchor=(0, 1.0), ncol=3, fontsize=6, handletextpad=0.1, columnspacing=0.7, borderaxespad=0)
ax.text(1.0, -0.2, 'Open marker: HEIDI P < 0.01', transform=ax.transAxes, fontsize=6, ha='right', color='#555555')
# b TSH 阳性对照
T = pd.read_csv(V + 'tsh_mr_v2.tsv', sep='\t'); H = pd.read_csv(V + 'tsh_heterogeneity.tsv', sep='\t')
ax = fig.add_subplot(gs[0, 1]); plab(ax, 'b', x=-0.42, y=1.12)
MS = [('Inverse variance weighted', 'IVW', 'o'), ('Weighted median', 'Weighted median', 's'), ('MR Egger', 'MR-Egger', '^')]
ON = [('thc', 'ThC vs controls'), ('bng', 'BNG vs controls'), ('cc', 'ThC vs BNG')]
yt, yl = [], []
for j, (k, lab) in enumerate(ON):
    h = H[H.outcome == k].iloc[0]
    for i, (m, ml, mk) in enumerate(MS):
        r = T[(T.outcome == k) & (T.method == m)].iloc[0]; y = 11 - (j * 4 + i)
        ax.plot(np.exp([r.b - 1.96 * r.se, r.b + 1.96 * r.se]), [y, y], c=C[k], lw=0.9); ax.scatter(np.exp(r.b), y, marker=mk, c=C[k], s=14, zorder=3)
        ax.text(2.25, y, f'{np.exp(r.b):.2f}   {r.pval:.1e}'.replace('e-0', 'e-'), va='center', fontsize=6)
        yt.append(y); yl.append(ml)
    ax.text(0.27, 11 - j * 4 + 0.75, f'{lab} ({int(h.nsnp)} SNPs; I² {h.I2 * 100:.0f}%; Egger intercept P {h.egger_intercept_p:.2f})', fontsize=6, fontweight='bold', color=C[k], bbox=dict(fc='white', ec='none', pad=0.6))
ax.text(2.25, 12.3, 'OR        P', fontsize=6, fontweight='bold')
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6); ax.set_ylim(0.3, 12.6)
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.25, 0.5, 1, 2]); ax.set_xlim(0.25, 2.1)
ax.set_xlabel('OR per SD higher genetically predicted TSH (95% CI)'); ax.set_title('TSH positive control (Zhou et al. instruments)', pad=16)
save(fig, 'Fig6_SMR_TSH')
