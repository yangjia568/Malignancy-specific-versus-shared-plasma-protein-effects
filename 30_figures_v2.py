# 30：v2 图 1–4（英文标签，供英文稿件）：case-case vs Δ 与全基因组基准、关键蛋白森林图、TSH 阳性对照、MDE vs R²
import pandas as pd, numpy as np, os, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
def logx(ax, ticks):
    ax.set_xscale('log'); ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
V = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'; F = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/figures/v2/'
os.makedirs(F, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'DejaVu Sans'})
x = pd.read_csv(V + 'triangulation_v2.tsv', sep='\t'); bm = pd.read_csv(V + 'P1_slope_null_benchmark.tsv', sep='\t')
ok = x.dropna(subset=['b_cc', 'delta'])
# 图1
fig, ax = plt.subplots(figsize=(5.4, 4.8))
zx, zy = ok.delta / ok.se_delta, ok.b_cc / ok.se_b_cc
ax.scatter(zx, zy, s=5, c='#bbbbbb', lw=0, label=f'All protein–platform pairs (n={len(ok):,})')
CL = {'ThC特异': ('ThC-specific', '#c0392b'), '共享-ThC更强': ('Shared, ThC-stronger', '#e67e22'), '共享': ('Shared', '#2980b9'),
      '共享-BNG更强': ('Shared, BNG-stronger', '#16a085'), 'BNG特异': ('BNG-specific', '#8e44ad')}
for c, (lab, col) in CL.items():
    s = ok[ok['class'] == c]
    if not len(s): continue
    ax.scatter(s.delta / s.se_delta, s.b_cc / s.se_b_cc, s=22, c=col, label=lab, edgecolor='k', lw=0.3)
    for _, r in s.drop_duplicates('gene').iterrows():
        ax.annotate({'KDELC2': 'ATM/KDELC2'}.get(r.gene, r.gene), (r.delta / r.se_delta, r.b_cc / r.se_b_cc), fontsize=6.5,
                    xytext={'SIRPA': (3, -9), 'TYMP': (-8, 5)}.get(r.gene, (3, 2)), textcoords='offset points')
lim = np.nanmax(np.abs(np.r_[zx, zy])) * 1.05
ax.axhline(0, c='k', lw=0.4); ax.axvline(0, c='k', lw=0.4); ax.plot([-lim, lim], [-lim, lim], ls='--', c='grey', lw=0.6)
g = bm.iloc[0]; o = bm.iloc[-1]
ax.text(0.98, 0.04, f'Proteins: slope {o.slope_all:.3f}, r {o.r_all:.3f}\nGenome-wide SNP benchmark:\nslope {g.slope_mean:.3f} ({g.slope_95}), r {g.r_mean:.3f} ({g.r_95})',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=6.5)
ax.set_xlabel('z of Δ (ThC case–control MR − BNG case–control MR)'); ax.set_ylabel('z of case–case MR (ThC vs BNG)')
ax.set_title('Figure 1. Case–case estimates versus Δ', fontsize=9); ax.legend(fontsize=6.5, frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig(F + 'Fig1_triangulation_benchmark.png', dpi=300); plt.close(fig)
# 图2
SEL = [('UKBPPP', 'TYMP'), ('UKBPPP', 'LY9'), ('deCODE', 'SIRPA'), ('deCODE', 'TGM4'), ('deCODE', 'OMG'), ('deCODE', 'GNMT'),
       ('UKBPPP', 'SDCCAG8'), ('UKBPPP', 'CEP170'), ('deCODE', 'KDELC2'), ('UKBPPP', 'SUSD4'), ('UKBPPP', 'TG'), ('UKBPPP', 'VCAM1')]
rows = [x[(x.source == s) & (x.gene == gg)].iloc[0] for s, gg in SEL if ((x.source == s) & (x.gene == gg)).any()]
fig, (ax, a2) = plt.subplots(1, 2, figsize=(9.6, 5.6), sharey=True, gridspec_kw={'width_ratios': [3, 2]})
OUTS = [('thc', 'ThC case–control', '#c0392b', -0.22), ('bng', 'BNG case–control', '#16a085', 0), ('cc', 'ThC vs BNG (case–case)', '#2c3e50', 0.22)]
for i, r in enumerate(rows):
    y = len(rows) - i
    for k, lab, col, off in OUTS:
        b, se = r[f'b_{k}'], r[f'se_b_{k}']
        if not np.isfinite(b): continue
        ax.plot([np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)], [y + off] * 2, c=col, lw=1)
        ax.scatter(np.exp(b), y + off, c=col, s=14, zorder=3, label=lab if i == 0 else None)
nm = {'KDELC2': 'ATM/KDELC2'}
ax.set_yticks(range(len(rows), 0, -1)); ax.set_yticklabels([f"{nm.get(r.gene, r.gene)} ({'UKB-PPP' if r.source == 'UKBPPP' else 'deCODE'})" for r in rows])
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.25, 0.5, 1, 2, 4, 8])
ax.set_xlabel('OR per 1-SD higher genetically predicted protein (95% CI)')
ax.set_title('A. Case–control and case–case MR', fontsize=9); ax.legend(fontsize=7, frameon=False, loc='lower right')
fg = pd.read_csv(V + 'P3_FinnGen_delta.tsv', sep='\t')
for i, r in enumerate(rows):
    y = len(rows) - i
    a2.errorbar(r.delta, y + 0.15, xerr=1.96 * r.se_delta, fmt='o', c='#2c3e50', ms=3.5, lw=1, label='Δ, main (ThC/BNG case–control GWAS)' if i == 0 else None)
    q = fg[(fg.source == r.source) & (fg.gene == r.gene)].dropna(subset=['delta_FG'])
    if len(q): q = q.iloc[0]; a2.errorbar(q.delta_FG, y - 0.15, xerr=1.96 * q.se_delta_FG, fmt='s', c='#d35400', ms=3.5, lw=1, label='Δ, FinnGen R12' if 'FinnGen' not in str(a2.get_legend_handles_labels()[1]) else None)
a2.axvline(0, c='k', lw=0.5, ls='--'); a2.set_xlim(-2, 2); a2.set_xlabel('Δ = β_ThC − β_BNG (log OR, 95% CI)')
a2.set_title('B. Δ in main data and FinnGen', fontsize=9); a2.legend(fontsize=7, frameon=False, loc='lower right')
fig.suptitle('Figure 2. Key proteins across outcomes', fontsize=9); fig.tight_layout(); fig.savefig(F + 'Fig2_key_proteins_forest.png', dpi=300); plt.close(fig)
# 图3
T = pd.read_csv(V + 'tsh_mr_v2.tsv', sep='\t')
fig, ax = plt.subplots(figsize=(5.4, 3.6))
MS = [('Inverse variance weighted', 'IVW', 'o'), ('Weighted median', 'Weighted median', 's'), ('MR Egger', 'MR-Egger', '^')]
ON = [('thc', 'ThC vs controls'), ('bng', 'BNG vs controls'), ('cc', 'ThC vs BNG (case–case)')]
yl = []
for j, (k, lab) in enumerate(ON):
    for i, (m, ml, mk) in enumerate(MS):
        r = T[(T.outcome == k) & (T.method == m)].iloc[0]; y = 12 - (j * 4 + i)
        ax.plot(np.exp([r.b - 1.96 * r.se, r.b + 1.96 * r.se]), [y, y], c='k', lw=1); ax.scatter(np.exp(r.b), y, marker=mk, c='k', s=18, zorder=3)
        ax.text(3.3, y, f'{np.exp(r.b):.2f}  P={r.pval:.2g}  ({r.nsnp} SNPs)', va='center', fontsize=6.5)
        yl.append((y, f'{lab}: {ml}'))
ax.set_yticks([a for a, _ in yl]); ax.set_yticklabels([b for _, b in yl], fontsize=7)
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.25, 0.5, 1, 2]); ax.set_xlim(0.2, 3.2)
ax.set_xlabel('OR per 1-SD higher genetically predicted TSH (95% CI)')
ax.set_title('Figure 3. TSH positive control', fontsize=9); fig.tight_layout(); fig.savefig(F + 'Fig3_TSH_positive_control.png', dpi=300, bbox_inches='tight'); plt.close(fig)
# 图4
M = pd.read_csv(V + 'P1_MDE_per_protein.tsv.gz', sep='\t'); M = M[M.outcome == 'cc']
fig, ax = plt.subplots(figsize=(5.0, 3.8))
for src, col, lab in [('UKBPPP', '#2980b9', 'UKB-PPP'), ('deCODE', '#c0392b', 'deCODE')]:
    s = M[M.source == src]; ax.scatter(s.r2, s.MDE_OR_bonferroni, s=4, c=col, alpha=0.5, lw=0, label=f'{lab} (n={len(s):,}; median MDE {s.MDE_OR_bonferroni.median():.2f})')
ax.set_xscale('log'); ax.set_yscale('log'); ax.yaxis.set_major_locator(FixedLocator([1.2, 1.5, 2, 3, 5, 10, 20])); ax.yaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
for c in (1.2, 1.5): ax.axhline(c, c='grey', lw=0.5, ls=':')
ax.set_xlabel('Instrument R² (variance in protein explained)'); ax.set_ylabel('Minimum detectable case–case OR\n(Bonferroni α, 80% power)')
ax.set_title('Figure 4. Detectable effect size of the case–case analysis', fontsize=9); ax.legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig(F + 'Fig4_MDE.png', dpi=300); plt.close(fig)
print('done')
