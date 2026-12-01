# 37：图 5（TYMP，22q13.33）与补充图（GNMT，6p21.1）区域叠图：pQTL / eQTL / 三结局，按与领头工具变量的 LD 着色
import sys, subprocess; sys.path.insert(0, '/home/user/ClawsGO/project-20261126-1/thyroid_mr/scripts')
from fig_style import *
import pandas as pd, numpy as np, pyarrow.dataset as ds
from matplotlib.colors import ListedColormap, BoundaryNorm
T = '/tmp/tmr/'; BF = '/opt/refdata/mr/ld-1kg-v3/EUR'
LDC = ListedColormap(['#2B3990', '#3AB4E5', '#3AB54A', '#F7931E', '#ED1C24']); LDN = BoundaryNorm([0, 0.2, 0.4, 0.6, 0.8, 1.0001], 5)
def ld(lead):
    o = T + f'res/ld_{lead}'
    subprocess.run(f'plink1.9 --bfile {BF} --r2 --ld-snp {lead} --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0 --out {o} > /dev/null 2>&1', shell=True)
    d = pd.read_csv(o + '.ld', sep=r'\s+'); return dict(zip(d.SNP_B, d.R2))
def outcome(f, ch, lo, hi):
    t = ds.dataset(T + f'outcome/{f}.parquet').to_table(filter=(ds.field('chromosome') == str(ch)) & (ds.field('base_pair_location') >= lo) & (ds.field('base_pair_location') <= hi),
                                                       columns=['rsid', 'base_pair_location', 'p_value']).to_pandas()
    return t.rename(columns={'base_pair_location': 'pos', 'p_value': 'p'})
def track(ax, d, r2, lead, lab, note=None, ylab=True):
    d = d.dropna(subset=['p']).copy(); d['p'] = d.p.clip(lower=1e-300); d['r2'] = d.rsid.map(r2).fillna(-1); d = d.sort_values('r2')
    na = d[d.r2 < 0]; ax.scatter(na.pos / 1e6, -np.log10(na.p), s=3, c='#CCCCCC', lw=0)
    k = d[d.r2 >= 0]; ax.scatter(k.pos / 1e6, -np.log10(k.p), s=5, c=k.r2, cmap=LDC, norm=LDN, lw=0)
    L = d[d.rsid == lead]
    if len(L): ax.scatter(L.pos / 1e6, -np.log10(L.p), s=28, marker='D', c='#7B2C8F', edgecolor='k', lw=0.4, zorder=4)
    ax.text(0.005, 0.93, lab, transform=ax.transAxes, fontsize=6.5, fontweight='bold', va='top')
    if note: ax.text(0.995, 0.93, note, transform=ax.transAxes, fontsize=6, ha='right', va='top')
    ax.set_ylim(0, max(-np.log10(d.p.min()) * 1.18, 3)); ax.tick_params(labelbottom=False)
    if ylab: ax.set_ylabel('−log$_{10}$ P', fontsize=6)
def genes(ax, ch, lo, hi, hl):
    g = pd.read_csv(T + 'genes_hg38_pc.tsv', sep='\t', header=None, names=['chr', 's', 'e', 'str', 'g'])
    g = g[(g.chr == f'chr{ch}') & (g.e > lo) & (g.s < hi) & ~g.g.str.contains('-') & ~g.g.str.startswith('ENSG')].sort_values('s'); rows = []
    for _, r in g.iterrows():
        i = next((j for j, end in enumerate(rows) if r.s > end + 25000), len(rows))
        if i == len(rows): rows.append(0)
        rows[i] = r.e; y = -i; col = C['thc'] if r.g in hl else '#444444'
        ax.plot([max(r.s, lo) / 1e6, min(r.e, hi) / 1e6], [y, y], c=col, lw=2.2 if r.g in hl else 1.4, solid_capstyle='butt')
        ax.text((max(r.s, lo) + min(r.e, hi)) / 2e6, y - 0.32, r.g, ha='center', va='top', fontsize=6, style='italic', color=col, fontweight='bold' if r.g in hl else 'normal')
    ax.set_ylim(-len(rows) + 0.1, 0.6); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xlabel(f'Chromosome {ch} position (Mb, GRCh38)')
ca = pd.read_csv(V + 'coloc_abf_v2.tsv', sep='\t'); nb = pd.read_csv(V + 'coloc_22q13_neighbours.tsv', sep='\t')
def h4(tab, lab, o): q = tab[(tab.label == lab) & (tab.outcome == o)]; return q['PP.H4'].iloc[0] if len(q) else np.nan
def eq(g):
    e = pd.read_csv(T + f'coloc/eqtl_{g}.txt', sep='\t'); return e.rename(columns={'SNP': 'rsid', 'BP': 'pos'})[['rsid', 'pos', 'p']]
def locus(name, ch, lead, lo, hi, tracks, hl, cs=None, foot=None, cbar=1):
    r2 = ld(lead); n = len(tracks) + (1 if cs is not None else 0)
    fig = plt.figure(figsize=(W1 * 1.25, (22 * n + 30) * MM))
    gs = fig.add_gridspec(n + 1, 1, height_ratios=[1] * n + [0.9], hspace=0.12, left=0.14, right=0.97, top=0.97, bottom=0.07)
    axs = [fig.add_subplot(gs[i, 0]) for i in range(n + 1)]; i = 0
    if cs is not None:
        ax = axs[0]
        for (k, s), col in zip(cs.groupby('studyLocusId'), ['#7B2C8F', '#E69F00', '#009E73', '#56B4E9']):
            ax.vlines(s.pos_b38 / 1e6, 0, s.posteriorProbability, color=col, lw=1.2); ax.scatter(s.pos_b38 / 1e6, s.posteriorProbability, s=8, c=col, zorder=3)
            t = s.loc[s.posteriorProbability.idxmax()]
            if t.rsIds == lead: ax.text(t.pos_b38 / 1e6 + 0.004, t.posteriorProbability - 0.05, f'{lead} (PIP {t.posteriorProbability:.2f})', fontsize=6, va='top')
        ax.set_ylim(0, 1.75); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel('PIP', fontsize=6); ax.tick_params(labelbottom=False)
        ax.text(0.005, 0.93, f'UKB-PPP {name} pQTL: SuSiE-inf credible sets (Open Targets)', transform=ax.transAxes, fontsize=6.5, fontweight='bold', va='top')
        if foot: ax.text(0.005, 0.76, foot, transform=ax.transAxes, fontsize=6, ha='left', va='top')
        i = 1
    for d, lab, note in tracks: track(axs[i], d, r2, lead, lab, note); i += 1
    for a in axs: a.set_xlim(lo / 1e6, hi / 1e6)
    genes(axs[-1], ch, lo, hi, hl)
    cax = axs[cbar].inset_axes([0.995 - 0.25, 0.42, 0.25, 0.07])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=LDN, cmap=LDC), cax=cax, orientation='horizontal', ticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    cb.ax.tick_params(labelsize=6, length=1.5); cb.ax.set_title(f'r² with {lead}', fontsize=6, pad=1.5); cb.outline.set_linewidth(0.4)
    return fig
if __name__ == '__main__':
    ch, lead, lo, hi = 22, 'rs131805', 50_350_000, 50_700_000
    ag = pd.read_csv(T + 'coloc/TYMP_GCST90086706.tsv', sep='\t').rename(columns={'hm_rsid': 'rsid', 'hm_pos': 'pos', 'p_value': 'p'})
    oc = {k: outcome(f, ch, lo, hi) for k, f in [('thc', 'GCST90627763'), ('bng', 'GCST90627740'), ('cc', 'casecase')]}
    P9 = pd.read_csv(V + 'P9_ukbppp_cs_coloc.tsv', sep='\t')
    u = P9[(P9.gene == 'TYMP') & (P9.p12 == 5e-6) & (P9.pqtl_lead == 'rs131805')]
    uf = lambda o, m: u[(u.outcome == o) & (u.outcome_model == m)]['PP.H4'].max()
    f = lambda v: f'{v:.2f}' if v >= 0.01 else f'{v:.3f}'
    cs = pd.read_csv('/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/ukbppp_opentargets/ukbppp_cs_TYMP.tsv', sep='\t'); cs = cs[(cs.chr_b38 == 22) & ~cs.isTransQtl & (cs.leadVariantId != '22_50540502_C_T')]
    TR = [(ag, 'AGES pQTL (SomaScan), TYMP', f"PP.H4: ThC {f(h4(ca, 'pQTL:TYMP_GCST90086706', 'thc'))}; BNG {f(h4(ca, 'pQTL:TYMP_GCST90086706', 'bng'))}"),
          (eq('TYMP'), 'GTEx v10 thyroid eQTL, TYMP', f"PP.H4: ThC {f(h4(ca, 'eQTL:TYMP', 'thc'))}; BNG {f(h4(ca, 'eQTL:TYMP', 'bng'))}"),
          (eq('SCO2'), 'GTEx v10 thyroid eQTL, SCO2', f"PP.H4: ThC {f(h4(nb, 'eQTL:SCO2', 'thc'))}; BNG {f(h4(nb, 'eQTL:SCO2', 'bng'))}"),
          (oc['thc'], 'ThC case–control', None), (oc['bng'], 'BNG case–control', None), (oc['cc'], 'ThC vs BNG (case–case)', None)]
    fig = locus('TYMP', ch, lead, lo, hi, TR, {'TYMP', 'SCO2'}, cs, f"PP.H4 with ThC: {f(uf('thc', 'susie'))} (ThC SuSiE), {f(uf('thc', 'abf'))} (ThC ABF); with BNG: {f(uf('bng', 'abf'))}")
    save(fig, 'Fig5_TYMP_locus')
