# 图 1-4：三角验证散点、关键蛋白森林图、TSH 阳性对照、共定位热图
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
def logx(ax, ticks):
    ax.set_xscale('log'); ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
R, F = '/tmp/tmr/res/', '/home/user/ClawsGO/project-20261126-1/thyroid_mr/figures/'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
x = pd.read_csv(R + 'triangulation.tsv', sep='\t')
ok = x.dropna(subset=['b_cc', 'delta'])
fig, ax = plt.subplots(figsize=(5.2, 4.6))
zx, zy = ok.delta / ok.se_delta, ok.b_cc / ok.se_b_cc
ax.scatter(zx, zy, s=5, c='#bbbbbb', lw=0, label='全部蛋白-平台组合 (n=%d)' % len(ok))
COL = {'ThC特异': '#c0392b', '共享-ThC更强': '#e67e22', '共享': '#2980b9', '共享-BNG更强': '#16a085', 'BNG特异': '#8e44ad'}
for c, col in COL.items():
    s = ok[ok['class'] == c]
    ax.scatter(s.delta / s.se_delta, s.b_cc / s.se_b_cc, s=22, c=col, label=c, edgecolor='k', lw=0.3)
    for _, r in s.iterrows():
        ax.annotate(f"{r.gene}", (r.delta / r.se_delta, r.b_cc / r.se_b_cc), fontsize=7, xytext=(3, 2), textcoords='offset points')
lim = np.nanmax(np.abs(np.r_[zx, zy])) * 1.05
ax.axhline(0, c='k', lw=0.4); ax.axvline(0, c='k', lw=0.4); ax.plot([-lim, lim], [-lim, lim], ls='--', c='grey', lw=0.6)
ax.set_xlabel('Δ 的 z 值（ThC 病例-对照 MR − BNG 病例-对照 MR）'); ax.set_ylabel('case-case MR 的 z 值（ThC vs BNG）')
r = np.corrcoef(zx, zy)[0, 1]
ax.set_title(f'图1 双结局差值与 case-case 估计的一致性（r = {r:.2f}）', fontsize=9)
ax.legend(fontsize=6.5, frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig(F + 'Fig1_triangulation_scatter.png', dpi=300); plt.close(fig)
print('Fig1 ok', round(r, 3))

# 图2 关键蛋白森林图
SEL = [('UKBPPP', 'SDCCAG8'), ('UKBPPP', 'CEP170'), ('deCODE', 'KDELC2'), ('deCODE', 'SIRPA'), ('UKBPPP', 'LY9'),
       ('deCODE', 'GNMT'), ('deCODE', 'OMG'), ('UKBPPP', 'TG'), ('UKBPPP', 'ERI1'), ('UKBPPP', 'MSRA'),
       ('UKBPPP', 'VCAM1'), ('deCODE', 'NANS')]
rows = [x[(x.source == s) & (x.gene == g)].iloc[0] for s, g in SEL if ((x.source == s) & (x.gene == g)).any()]
fig, ax = plt.subplots(figsize=(6.2, 5.4))
OUTS = [('thc', 'ThC 病例-对照', '#c0392b', -0.22), ('bng', 'BNG 病例-对照', '#16a085', 0), ('cc', 'ThC vs BNG（case-case）', '#2c3e50', 0.22)]
for i, r in enumerate(rows):
    y = len(rows) - i
    for k, lab, col, off in OUTS:
        b, se = r[f'b_{k}'], r[f'se_b_{k}']
        if not np.isfinite(b): continue
        lo, hi = np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
        ax.plot([lo, hi], [y + off] * 2, c=col, lw=1)
        ax.scatter(np.exp(b), y + off, c=col, s=14, zorder=3, label=lab if i == 0 else None)
ax.set_yticks(range(len(rows), 0, -1)); ax.set_yticklabels([f"{r.gene} ({'UKB-PPP' if r.source == 'UKBPPP' else 'deCODE'})" for r in rows])
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.25, 0.5, 1, 2, 4, 8])
ax.set_xlabel('OR（每 1 SD 遗传预测血浆蛋白升高，95% CI，Wald 比值）')
ax.set_title('图2 关键蛋白在三套结局中的 MR 估计', fontsize=9)
ax.legend(fontsize=7, frameon=False, loc='lower right')
fig.tight_layout(); fig.savefig(F + 'Fig2_key_proteins_forest.png', dpi=300); plt.close(fig)

# 图3 TSH 阳性对照
t = pd.read_csv(R + 'tsh_mr.tsv', sep='\t')
fig, ax = plt.subplots(figsize=(5.6, 3.0))
LAB = {'thc': 'ThC 病例-对照', 'bng': 'BNG 病例-对照', 'cc': 'ThC vs BNG（case-case）'}
MTH = {'Inverse variance weighted': 'IVW', 'MR Egger': 'MR-Egger', 'Weighted median': '加权中位数'}
yl = []
for i, (k, g) in enumerate(t.groupby('outcome', sort=False)):
    pass
order = ['thc', 'bng', 'cc']; y = 0
for k in order:
    for m in ['Inverse variance weighted', 'Weighted median', 'MR Egger']:
        r = t[(t.outcome == k) & (t.method == m)].iloc[0]
        lo, hi = np.exp(r.b - 1.96 * r.se), np.exp(r.b + 1.96 * r.se)
        ax.plot([lo, hi], [-y] * 2, c='#34495e', lw=1); ax.scatter(np.exp(r.b), -y, c='#34495e', s=12, zorder=3)
        yl.append((-y, f'{LAB[k]} · {MTH[m]}'))
        y += 1
    y += 0.5
ax.set_yticks([a for a, _ in yl]); ax.set_yticklabels([b for _, b in yl], fontsize=7)
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.3, 0.5, 0.7, 1, 1.5, 2])
ax.set_xlabel('OR（每 1 SD 遗传预测 TSH 升高，95% CI；81 个工具变量）')
ax.set_title('图3 阳性对照：TSH 对 ThC、BNG 及 ThC-vs-BNG 的 MR', fontsize=9)
fig.tight_layout(); fig.savefig(F + 'Fig3_TSH_positive_control.png', dpi=300); plt.close(fig)
print('Fig2/3 ok')

# 图4 (A) 共定位 PP.H4 热图；(B) 甲状腺 eQTL SMR 在三结局中的效应
import glob
c = pd.read_csv(R + 'coloc_results.tsv', sep='\t')
c['gene'] = c.label.str.replace(r'^(pQTL|eQTL):', '', regex=True).str.split('_').str[0]
c['src'] = np.where(c.label.str.startswith('pQTL'), np.where(c.label.str.contains('GCST9024'), 'INTERVAL', 'AGES'), 'GTEx甲状腺eQTL')
c = c.sort_values('PP.H4', ascending=False).drop_duplicates(['gene', 'src', 'outcome'])
c['row'] = c.gene + ' · ' + c.src
GO = ['SIRPA', 'LY9', 'GNMT', 'KDELC2', 'SDCCAG8', 'CEP170', 'TG', 'MSRA', 'CTSB', 'ERI1']
c = c[c.gene.isin(GO)]
hm = c.pivot_table(index='row', columns='outcome', values='PP.H4')[['thc', 'bng', 'cc']]
hm = hm.loc[sorted(hm.index, key=lambda s: (GO.index(s.split(' · ')[0]), s))]
fig, axs = plt.subplots(1, 2, figsize=(10, 5.2), gridspec_kw={'width_ratios': [1, 1.15]})
ax = axs[0]
im = ax.imshow(hm.values, cmap='Reds', vmin=0, vmax=1, aspect='auto')
ax.set_xticks(range(3)); ax.set_xticklabels(['ThC', 'BNG', 'ThC vs BNG'])
ax.set_yticks(range(len(hm))); ax.set_yticklabels(hm.index, fontsize=7)
for i in range(hm.shape[0]):
    for j in range(3):
        v = hm.values[i, j]
        if np.isfinite(v): ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=6.5, color='w' if v > 0.6 else 'k')
ax.set_title('A  共定位后验概率 PP.H4（coloc.abf, p12=1e-5）', fontsize=9, loc='left')
fig.colorbar(im, ax=ax, fraction=0.04)
ax = axs[1]
s = pd.read_excel('/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/thyroid_casecase_proteome_MR_results.xlsx', 'T5_SMR_HEIDI')
s = s[s.p_SMR_cc < 0.05 / 11394].head(8)
for i, (_, r) in enumerate(s.iterrows()):
    y = len(s) - i
    for k, lab, colr, off in OUTS:
        b, se = r[f'b_SMR_{k}'], r[f'se_SMR_{k}']
        ax.plot([np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)], [y + off] * 2, c=colr, lw=1)
        ax.scatter(np.exp(b), y + off, c=colr, s=12, zorder=3, label=lab if i == 0 else None)
ax.set_yticks(range(len(s), 0, -1)); ax.set_yticklabels([f'{g} (chr{c})' for g, c in zip(s.Gene, s.ProbeChr)], fontsize=7.5)
ax.axvline(1, c='k', lw=0.5, ls='--'); logx(ax, [0.5, 0.7, 1, 1.5, 2, 3])
ax.set_xlabel('OR（每 1 SD 甲状腺组织表达升高，SMR，95% CI）')
ax.set_title('B  case-case 中 Bonferroni 显著且 HEIDI 通过的基因', fontsize=9, loc='left')
ax.legend(fontsize=6.5, frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig(F + 'Fig4_coloc_and_SMR.png', dpi=300); plt.close(fig)
print('Fig4 ok')
