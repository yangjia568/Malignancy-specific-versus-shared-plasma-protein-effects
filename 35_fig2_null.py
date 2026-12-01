# 35：图 2 主分析（case–case MR）的有界阴性：曼哈顿图、QQ 图、MDE 对 R²、CI 落入区间比例
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np
from scipy.stats import beta as Beta
w = pd.read_csv(V + 'wald_steiger_v2.tsv.gz', sep='\t'); w = w[w.chr.astype(str).isin([str(i) for i in range(1, 23)])].copy()
w['chr'] = w.chr.astype(int)
L = w.groupby('chr').pos.max(); off = pd.Series(np.r_[0, np.cumsum(L.values[:-1] + 5e6)], index=L.index)
w['x'] = w.pos + w.chr.map(off); mid = (off + L / 2)
cc = w[w.outcome == 'cc']
M = pd.read_csv(V + 'P1_MDE_per_protein.tsv.gz', sep='\t'); S = pd.read_csv(V + 'P1_MDE_summary.tsv', sep='\t')
fig = plt.figure(figsize=(W2, 118 * MM))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.55, wspace=0.42, left=0.07, right=0.985, top=0.95, bottom=0.1)
ax = fig.add_subplot(gs[0, :]); plab(ax, 'a', x=-0.045)
for src, mk, lab in [('UKBPPP', 'o', 'UKB-PPP'), ('deCODE', '^', 'deCODE')]:
    d = cc[cc.source == src]
    for c in range(1, 23):
        e = d[d.chr == c]
        ax.scatter(e.x, -np.log10(e.p), s=4 if src == 'UKBPPP' else 5, marker=mk, lw=0, c=C['ukb'] if src == 'UKBPPP' else C['dec'],
                   label=lab if c == 1 else None, alpha=0.75)
for c in range(2, 23, 2): ax.axvspan(off[c] - 2.5e6, off[c] + L[c] + 2.5e6, color='#F3F3F3', lw=0, zorder=0)
for m, ls in [(1850, '--'), (1267, ':')]:
    ax.axhline(-np.log10(0.05 / m), c='k', lw=0.6, ls=ls)
ax.text(w.x.max(), -np.log10(0.05 / 1850) + 0.06, 'Bonferroni, UKB-PPP (0.05/1,850)', ha='right', va='bottom', fontsize=6)
ax.text(w.x.max(), -np.log10(0.05 / 1267) - 0.06, 'Bonferroni, deCODE (0.05/1,267)', ha='right', va='top', fontsize=6)
for _, r in cc.nsmallest(6, 'p').drop_duplicates('gene').iterrows():
    ax.annotate(NM.get(r.gene, r.gene), (r.x, -np.log10(r.p)), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=6, style='italic')
ax.set_xticks(mid.values); ax.set_xticklabels([str(c) if c < 19 or c % 2 == 0 else '' for c in mid.index]); ax.set_xlim(-1e7, w.x.max() + 1e7)
ax.set_ylim(0, 5.4); ax.set_xlabel('Chromosome (position of the cis instrument)'); ax.set_ylabel('−log$_{10}$ P, case–case MR')
ax.set_title('Proteome-wide case–case MR (ThC vs BNG): no protein passes FDR or Bonferroni', pad=6)
ax.legend(loc='upper left', markerscale=2.2, ncol=2, handletextpad=0.2, borderaxespad=0.1)
# b QQ
ax = fig.add_subplot(gs[1, 0]); plab(ax, 'b', x=-0.26)
n = 1850; k = np.arange(1, n + 1); ex = -np.log10(k / (n + 1))
ax.fill_between(ex, -np.log10(Beta.ppf(0.025, k, n - k + 1)), -np.log10(Beta.ppf(0.975, k, n - k + 1)), color=C['light'], lw=0)
for src, col, lab in [('UKBPPP', C['ukb'], 'UKB-PPP'), ('deCODE', C['dec'], 'deCODE')]:
    p = np.sort(cc[cc.source == src].p.values); e = -np.log10(np.arange(1, len(p) + 1) / (len(p) + 1))
    ks = S[(S.outcome == 'cc') & (S.platform == src)].KS_uniform_p.iloc[0]
    ax.scatter(e, -np.log10(p), s=3, c=col, lw=0, label=f'{lab} (KS P = {ks:.2f})')
ax.plot([0, 3.6], [0, 3.6], c='k', lw=0.6); ax.set_xlim(0, 3.6); ax.set_ylim(0, 4.2)
ax.set_xlabel('Expected −log$_{10}$ P'); ax.set_ylabel('Observed −log$_{10}$ P'); ax.set_title('Q–Q plot, case–case MR')
ax.legend(loc='upper left', markerscale=2.5, handletextpad=0.2)
# c MDE 对 R²
ax = fig.add_subplot(gs[1, 1]); plab(ax, 'c', x=-0.33)
Mc = M[M.outcome == 'cc']
for src, col, lab in [('UKBPPP', C['ukb'], 'UKB-PPP'), ('deCODE', C['dec'], 'deCODE')]:
    s = Mc[Mc.source == src]
    ax.scatter(s.r2, s.MDE_OR_bonferroni, s=3, c=col, alpha=0.45, lw=0, label=f'{lab} (median {s.MDE_OR_bonferroni.median():.2f})')
ax.set_xscale('log'); ax.set_yscale('log')
ax.yaxis.set_major_locator(FixedLocator([1.2, 1.5, 2, 3, 5, 10])); ax.yaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}')); ax.set_ylim(1.08, 12)
for c in (1.2, 1.5): ax.axhline(c, c='grey', lw=0.5, ls=':')
ax.set_xlabel('Instrument R²'); ax.set_ylabel('Minimum detectable OR per SD\n(Bonferroni α, 80% power)')
ax.set_title('Detectable case–case effect'); ax.legend(loc='upper right', markerscale=2.5, handletextpad=0.2)
# d CI 落入区间比例（case–case 与两个病例对照结局对比）
ax = fig.add_subplot(gs[1, 2]); plab(ax, 'd', x=-0.3)
B = ['1.2', '1.3', '1.5']; xs = np.arange(3); wd = 0.13
G = [('cc', 'UKBPPP', C['cc'], 'Case–case, UKB-PPP', None), ('cc', 'deCODE', C['cc'], 'Case–case, deCODE', '////'),
     ('thc', 'UKBPPP', C['thc'], 'ThC, UKB-PPP', None), ('thc', 'deCODE', C['thc'], 'ThC, deCODE', '////'),
     ('bng', 'UKBPPP', C['bng'], 'BNG, UKB-PPP', None), ('bng', 'deCODE', C['bng'], 'BNG, deCODE', '////')]
CCV = []
for i, (o, p, col, lab, h) in enumerate(G):
    r = S[(S.outcome == o) & (S.platform == p)].iloc[0]; v = [r[f'frac_CI_within_{b}'] * 100 for b in B]
    ax.bar(xs + (i - 2.5) * wd, v, wd * 0.92, color=col if h is None else 'white', edgecolor=col, hatch=h, lw=0.6)
    if o == 'cc': CCV.append(v)
for xx, a_, b_ in zip(xs - 2 * wd, *CCV): ax.text(xx, max(a_, b_) + 1.5, f'{a_:.0f}/{b_:.0f}', ha='center', fontsize=6)
from matplotlib.patches import Patch
hd = [Patch(fc=C['cc'], label='Case–case'), Patch(fc=C['thc'], label='ThC'), Patch(fc=C['bng'], label='BNG'),
      Patch(fc='#777777', ec='#777777', label='UKB-PPP'), Patch(fc='white', ec='#777777', hatch='////', label='deCODE')]
ax.legend(handles=hd, loc='upper left', ncol=3, fontsize=6, handlelength=1.1, columnspacing=0.8, borderaxespad=0)
ax.set_xticks(xs); ax.set_xticklabels([f'1/{b}–{b}' for b in B]); ax.set_ylim(0, 118); ax.set_yticks(range(0, 101, 20))
ax.set_xlabel('OR interval'); ax.set_ylabel('Proteins with 95% CI inside interval (%)'); ax.set_title('What the null excludes')
save(fig, 'Fig2_primary_bounded_null')
