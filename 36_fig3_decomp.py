# 36：图 3 分解：ThC 与 BNG 病例对照 MR 的 Miami 图、z_ThC 对 z_BNG、case–case 对 Δ 与全基因组基准
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np
w = pd.read_csv(V + 'wald_steiger_v2.tsv.gz', sep='\t'); w = w[w.chr.astype(str).isin([str(i) for i in range(1, 23)])].copy(); w['chr'] = w.chr.astype(int)
L = w.groupby('chr').pos.max(); off = pd.Series(np.r_[0, np.cumsum(L.values[:-1] + 5e6)], index=L.index); w['x'] = w.pos + w.chr.map(off)
x = pd.read_csv(V + 'triangulation_v2.tsv', sep='\t'); bm = pd.read_csv(V + 'P1_slope_null_benchmark.tsv', sep='\t')
x['cls'] = x['class'].fillna('')
fig = plt.figure(figsize=(W2, 150 * MM))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], hspace=0.38, wspace=0.3, left=0.075, right=0.985, top=0.955, bottom=0.075)
ax = fig.add_subplot(gs[0, :]); plab(ax, 'a', x=-0.05)
for c in range(2, 23, 2): ax.axvspan(off[c] - 2.5e6, off[c] + L[c] + 2.5e6, color='#F3F3F3', lw=0, zorder=0)
key = x.drop_duplicates(['source', 'gene', 'rsid']).set_index(['source', 'gene', 'rsid'])['cls'].to_dict()
for o, sg, col in [('thc', 1, C['thc']), ('bng', -1, C['bng'])]:
    done = set()
    d = w[w.outcome == o].copy(); d['cls'] = [key.get((a, b, c), '') for a, b, c in zip(d.source, d.gene, d.rsid)]
    y = sg * np.minimum(-np.log10(d.p), 20)
    ax.scatter(d.x, y, s=3, c=col, alpha=0.35, lw=0)
    for cl, (lab, cc) in CLS.items():
        e = d[(d.cls == cl)]
        e = e[[(x[(x.source == a) & (x.gene == b)]['fdr_' + o] < 0.05).any() for a, b in zip(e.source, e.gene)]]
        ax.scatter(e.x, sg * np.minimum(-np.log10(e.p), 20), s=13, c=cc, edgecolor='k', lw=0.3, zorder=3, label=lab if o == 'thc' else None)
        for _, r in e.sort_values('p').drop_duplicates('gene').iterrows():
            if o == 'bng' and r.gene not in ('TG', 'WASHC3'): continue
            if r.gene in done: continue
            done.add(r.gene); dx = {'MSRA': (2, -6), 'CTSB': (2, -9), 'ABO': (2, 1), 'SIRPA': (-2, 3)}.get(r.gene, (2, 2 * sg))
            ax.annotate(NM.get(r.gene, r.gene), (r.x, sg * min(-np.log10(r.p), 20)), xytext=dx, textcoords='offset points', fontsize=6, style='italic',
                        va='bottom' if sg > 0 else 'top', ha='right' if r.x > 0.97 * w.x.max() or r.gene == 'SIRPA' else 'left')
ax.axhline(0, c='k', lw=0.6)
ax.set_xticks((off + L / 2).values); ax.set_xticklabels([str(c) if c < 19 or c % 2 == 0 else '' for c in L.index]); ax.set_xlim(-1e7, w.x.max() + 1e7)
ax.set_yticks([-20, -10, 0, 10, 20]); ax.set_yticklabels(['≥20', '10', '0', '10', '≥20']); ax.set_ylim(-22, 22)
ax.text(0.003, 0.97, 'ThC case–control', transform=ax.transAxes, color=C['thc'], fontweight='bold', va='top')
ax.text(0.003, 0.03, 'BNG case–control', transform=ax.transAxes, color=C['bng'], fontweight='bold', va='bottom')
ax.set_ylabel('−log$_{10}$ P (MR)'); ax.set_xlabel('Chromosome (position of the cis instrument)')
ax.set_title('Protein–disease MR for each outcome; FDR-significant signals coloured by class', pad=4)
ax.legend(loc='upper right', ncol=6, fontsize=6, handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
# b z_ThC 对 z_BNG
ok = x.dropna(subset=['b_thc', 'b_bng']).copy(); ok['zt'] = ok.b_thc / ok.se_b_thc; ok['zb'] = ok.b_bng / ok.se_b_bng
ax = fig.add_subplot(gs[1, 0]); plab(ax, 'b', x=-0.14)
POS = {'TYMP': (-8.6, 2.6), 'SIRPA': (-10.6, 1.2), 'LY9': (-10.6, -0.9), 'OMG': (-10.6, -2.4), 'KDELC2': (-8.4, -8.6), 'SDCCAG8': (-10.8, -6.9),
       'ABO': (-2.6, -7.8), 'MSRA': (-4.2, -9.8), 'TGM4': (5.0, 0.3), 'WASHC3': (2.2, -6.2)}
ax.scatter(ok.zt, ok.zb, s=3, c=C['grey'], lw=0, label=f'All pairs (n = {len(ok):,})')
for cl, (lab, cc) in CLS.items():
    if cl == '未定': continue
    s = ok[ok.cls == cl]; ax.scatter(s.zt, s.zb, s=16, c=cc, edgecolor='k', lw=0.3, zorder=3, label=lab)
    for _, r in s.drop_duplicates('gene').iterrows():
        t = POS.get(r.gene)
        if t: ax.annotate(NM.get(r.gene, r.gene), (r.zt, r.zb), xytext=t, textcoords='data', fontsize=6, style='italic', ha='left',
                          arrowprops=dict(arrowstyle='-', lw=0.4, color='#555555', shrinkA=0, shrinkB=2))
        else: ax.annotate(NM.get(r.gene, r.gene), (r.zt, r.zb), xytext=(3, 2), textcoords='offset points', fontsize=6, style='italic')
s = ok[ok.cls == '未定']; s = s[s.fdr_thc < 0.05]; ax.scatter(s.zt, s.zb, s=12, facecolor='none', edgecolor='k', lw=0.5, zorder=3, label='Unclassified ThC signal')
ax.axhline(0, c='k', lw=0.4); ax.axvline(0, c='k', lw=0.4); lim = 21; ax.plot([-lim, lim], [-lim, lim], ls='--', c='grey', lw=0.6)
ax.set_xlim(-11, 11); ax.set_ylim(-11, 21)
ax.set_xlabel('z, ThC case–control MR'); ax.set_ylabel('z, BNG case–control MR'); ax.set_title('Most ThC signals also act on BNG')
ax.legend(loc='upper left', fontsize=6, handletextpad=0.1, borderaxespad=0)
# c case–case 对 Δ，附全基因组基准
ax = fig.add_subplot(gs[1, 1]); plab(ax, 'c', x=-0.14)
k = x.dropna(subset=['b_cc', 'delta']); zx, zy = k.delta / k.se_delta, k.b_cc / k.se_b_cc
ax.scatter(zx, zy, s=3, c=C['grey'], lw=0)
for cl, (lab, cc) in CLS.items():
    s = k[k.cls == cl]
    if cl == '未定' or not len(s): continue
    ax.scatter(s.delta / s.se_delta, s.b_cc / s.se_b_cc, s=16, c=cc, edgecolor='k', lw=0.3, zorder=3)
lim = 6.2; ax.plot([-lim, lim], [-lim, lim], ls='--', c='grey', lw=0.6); ax.axhline(0, c='k', lw=0.4); ax.axvline(0, c='k', lw=0.4)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel('z of Δ = β_ThC − β_BNG'); ax.set_ylabel('z, case–case MR'); ax.set_title('Case–case tracks Δ, as random SNPs do')
for g_, (tx, ty) in {'SDCCAG8': (-5.9, -1.6), 'KDELC2': (-5.9, -4.9), 'TYMP': (-2.4, -3.6), 'TGM4': (1.0, 3.7), 'WASHC3': (3.3, 1.6)}.items():
    r = k[k.gene == g_].iloc[0]
    ax.annotate(NM.get(g_, g_), (r.delta / r.se_delta, r.b_cc / r.se_b_cc), xytext=(tx, ty), fontsize=6, style='italic', arrowprops=dict(arrowstyle='-', lw=0.4, color='#555555', shrinkB=2))
ia = ax.inset_axes([0.27, 0.66, 0.3, 0.3]); g, g5 = bm.iloc[0], bm.iloc[1]
P = [('SNPs, ThC file 763', g.slope_mean, g.slope_95, '#7F7F7F'), ('Proteins, 763', 0.982, None, C['cc']),
     ('SNPs, ThC file 775', g5.slope_mean, g5.slope_95, '#BBBBBB'), ('Proteins, 775 (v1)', 0.874, None, '#888888')]
for i, (lab, v, ci, col) in enumerate(P):
    yy = 3 - i
    if ci: lo, hi = [float(t) for t in ci.split('–')]; ia.plot([lo, hi], [yy, yy], c=col, lw=1.2)
    ia.scatter(v, yy, s=10 if ci else 14, c=col, marker='o' if ci else 'D', zorder=3)
ia.set_yticks([3, 2, 1, 0]); ia.set_yticklabels([p[0] for p in P], fontsize=6); ia.tick_params(axis='x', labelsize=6)
ia.set_xlim(0.83, 1.06); ia.set_xlabel('Weighted slope', fontsize=6, labelpad=1); ia.patch.set_alpha(0.85)
save(fig, 'Fig3_decomposition')
