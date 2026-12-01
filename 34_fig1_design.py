# 34：图 1 研究设计（a）与 case–case 估计量的四种来源（b，真实蛋白示例）
import sys; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
HB = 72; HT = 112 + 5 + HB
fig = plt.figure(figsize=(W2, HT * MM)); ax = fig.add_axes([0, HB / HT, 1, 112 / HT]); ax.set_xlim(0, 183); ax.set_ylim(0, 112); ax.axis('off')
def box(x, y, w, h, title, body, fc, ec, tc='k', fs=6.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4,rounding_size=1.6', fc=fc, ec=ec, lw=0.8))
    ax.text(x + 1.6, y + h - 1.6, title, fontsize=6.8, fontweight='bold', va='top', color=tc)
    ax.text(x + 1.6, y + h - 5.6, body, fontsize=fs, va='top', linespacing=1.35)
def arrow(x1, y1, x2, y2, c='#555555'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=7, lw=0.8, color=c, shrinkA=0, shrinkB=0))
for x, t in [(3, 'Exposures: plasma proteins'), (66, 'Outcomes: European-ancestry GWAS'), (127, 'Analyses')]:
    ax.text(x, 108.5, t, fontsize=7.5, fontweight='bold', va='top')
box(3, 80, 52, 20, 'UKB-PPP (Olink Explore 3072)', 'n = 52,363 (combined cohort); lead cis-pQTL (±1 Mb)\n2,031 proteins after MHC exclusion\nMedian F 952', '#EAF1F8', C['ukb'])
box(3, 55, 52, 20, 'deCODE (SomaScan v4)', 'n = 35,559; rank-1 cis signal\n1,859 proteins after MHC exclusion\nMedian F 458', '#F8ECEF', C['dec'])
box(3, 18, 52, 30, 'Harmonisation and attrition', 'Allele matching on GRCh38; palindromes\noriented by frequency\nProxies r² ≥ 0.8 (1000G phase 3 EUR;\nhigh-coverage panel for indels)\nchrX and "!"-coded indels untestable\nTested, case–case: 1,850 / 1,267', '#F4F4F4', '#888888')
box(66, 80, 50, 20, 'ThC vs BNG (case–case) · primary', 'GCST90627758\n8,253 ThC vs 29,742 BNG cases\n9 biobanks; FinnGen not included', '#EFEFEF', C['cc'])
box(66, 55, 50, 20, 'ThC case–control', 'GCST90627763 (includes CCPM)\n14,764 / 2,091,602\n14 biobanks incl. FinnGen, deCODE', '#FBECEB', C['thc'])
box(66, 30, 50, 20, 'BNG case–control', 'GCST90627740\n50,603 / 1,756,950\n13 biobanks incl. FinnGen, EXCEED', '#EAF2FA', C['bng'])
ax.add_patch(FancyBboxPatch((66, 5), 50, 18, boxstyle='round,pad=0.4,rounding_size=1.6', fc='white', ec='#999999', lw=0.6, ls='--'))
ax.text(67.6, 21.4, 'Estimand', fontsize=6.8, fontweight='bold', va='top')
ax.text(67.6, 17.4, 'Case–case log OR ≈ β_ThC − β_BNG: the\ndifference between effects on diagnosed\nThC and diagnosed BNG, not progression\nwithin nodules (detection, overdiagnosis)', fontsize=6.1, va='top', linespacing=1.35)
box(127, 80, 53, 20, '1  Primary: case–case MR', 'Wald ratio; FDR and Bonferroni per platform\nBounded null: MDE (80% power) and\nshare of 95% CIs inside 1/1.3–1.3', '#EFEFEF', C['cc'])
box(127, 52, 53, 23, '2  Decomposition (post hoc Δ test)', 'Δ = β_ThC − β_BNG; ρ = 0.093\n(cross-trait LDSC intercept)\nThC-specific / shared / BNG-specific\nCase–case vs Δ vs genome-wide benchmark', '#FFF4E0', C['fg'])
box(127, 5, 53, 42, '3  Candidate follow-up', 'Colocalization (coloc.abf, SuSiE):\n  INTERVAL, AGES, genome-wide deCODE,\n  UKB-PPP credible sets, GTEx thyroid eQTL\nSMR/HEIDI with GTEx v10 thyroid eQTL\nTSH positive control and look-up\nProtein-altering variant (PAV) flags\nLeave-lead-out secondary cis signals\nFinnGen R12 look-up (component of\n  the case–control GWASs)\nCell-type enrichment (supplementary)', '#F3EEF8', '#7B5EA7')
ax.plot([2.4, 0.9, 0.9], [90, 90, 35], c='#555555', lw=0.8); arrow(0.9, 35, 2.4, 35); arrow(29, 54.2, 29, 48.8)
ax.plot([56, 61, 61], [33, 33, 33], c='#555555', lw=0.8); ax.plot([61, 61], [33, 90], c='#555555', lw=0.8)
for y in (90, 65, 40): arrow(61, y, 65.2, y)
arrow(116.8, 90, 126.2, 90); arrow(116.8, 65, 126.2, 63.5); arrow(116.8, 40, 126.2, 60.5)
arrow(153.5, 79.2, 153.5, 75.8); arrow(153.5, 51.2, 153.5, 47.8)
fig.text(0.004, 1 - 1.2 / HT, 'a', fontsize=8.5, fontweight='bold', va='top')
# b 四种情形：case–case 估计量 ≈ Δ，同样的 case–case P 值可以来自完全不同的病例对照效应
import pandas as pd, numpy as np
x = pd.read_csv(V + 'triangulation_v2.tsv', sep='\t'); x = x[x.source == 'UKBPPP'].set_index('gene')
def fmt(p):
    if p >= 1e-3: return f'{p:.2g}'
    m, e = f'{p:.1e}'.split('e'); return f'{m}×10$^{{{int(e)}}}$'
SC = [('TYMP', 'Pattern in ThC only', CLS['ThC特异'][1], 'Case–case estimate\nreflects ThC association'),
      ('SDCCAG8', 'Shared, larger in ThC', CLS['共享-ThC更强'][1], 'Case–case estimate is the\ndifference of two associations'),
      ('MSRA', 'Shared, no dominant outcome', CLS['共享'][1], 'Strong ThC association,\nno case–case signal'),
      ('WASHC3', 'Pattern in BNG only', CLS['BNG特异'][1], 'Case–case estimate\nreflects BNG association')]
fig.text(0.004, (HB + 1.5) / HT, 'b', fontsize=8.5, fontweight='bold', va='top')
fig.text(0.03, (HB + 1.5) / HT, 'What a case–case estimate can reflect: four UKB-PPP proteins (case–case log OR ≈ Δ = β$_{ThC}$ − β$_{BNG}$)',
         fontsize=7.5, fontweight='bold', va='top')
gb = fig.add_gridspec(1, 4, left=0.135, right=0.99, top=(HB - 14) / HT, bottom=25 / HT, wspace=0.12)
ROWS = [('thc', 'ThC vs controls', C['thc'], 'o'), ('bng', 'BNG vs controls', C['bng'], 'o'), ('cc', 'ThC vs BNG\n(case–case)', C['cc'], 'o'), ('delta', 'Δ = ThC − BNG\n(case–control MRs)', C['cc'], 'D')]
for j, (g, ttl, col, rd) in enumerate(SC):
    r = x.loc[g]; a = fig.add_subplot(gb[0, j])
    a.axvspan(1 / 1.3, 1.3, color='#F3F3F3', lw=0, zorder=0); a.axvline(1, c='k', lw=0.5, ls='--')
    for i, (k, lab, cc, mk) in enumerate(ROWS):
        b, se, p = (r.delta, r.se_delta, r.p_delta) if k == 'delta' else (r[f'b_{k}'], r[f'se_b_{k}'], r[f'p_{k}'])
        y = 3 - i
        a.plot(np.exp([b - 1.96 * se, b + 1.96 * se]), [y, y], c=cc, lw=1.1)
        a.scatter(np.exp(b), y, s=20, marker=mk, c='white' if k == 'delta' else cc, edgecolor=cc, lw=0.9, zorder=3)
        a.text(3.9, y + 0.2, f'P {fmt(p)}', fontsize=6, ha='right', va='bottom', color=cc, fontweight='bold' if p < 0.05 else 'normal')
    logx(a, [0.25, 0.5, 1, 2]); a.set_xlim(0.16, 4); a.set_ylim(-0.6, 3.75)
    a.set_yticks([3, 2, 1, 0]); a.set_yticklabels([t[1] for t in ROWS] if j == 0 else [])
    a.text(0.0, 1.15, g, transform=a.transAxes, style='italic', fontweight='bold', fontsize=7, va='bottom')
    a.text(0.0, 1.03, ttl, transform=a.transAxes, color=col, fontweight='bold', fontsize=7, va='bottom')
    a.set_xlabel('OR per SD (95% CI)', labelpad=1.5)
    a.text(0.5, -0.33, rd, transform=a.transAxes, ha='center', va='top', fontsize=6.5, color=col, fontweight='bold', linespacing=1.2)
fig.text(0.135, 1.2 / HT, 'Grey band, OR 1/1.3–1.3; open diamond, Δ with ρ = 0.093.\nTYMP and WASHC3 have similar case–case P values (0.007, 0.02), but the TYMP estimate reflects a ThC association and the WASHC3 estimate a BNG association.',
         fontsize=6, color='#444444', va='bottom', linespacing=1.3)
save(fig, 'Fig1_study_design')
