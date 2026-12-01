# 27：P3 FinnGen R12 独立 Δ（只在候选蛋白上做）。FinnGen 不在 case-case GWAS 的 9 个生物库中，可作为 case-case 方向的外部重复
#   ThC：C3_THYROID_GLAND_EXALLC（2,859 / 378,749）；BNG：E4_GOITREMULTINOD（8,337 / 424,208）；GRCh38，alt 为效应等位基因
#   Δ_FG 的 SE 用两表零效应 SNP 的 z 相关 ρ_FG（取 4 段各 2 Mb 区域、|z|<2 的 SNP 估计）
import pandas as pd, numpy as np, subprocess, io
from scipy.stats import norm
D = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
B = 'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_'
FG = {'thc': B + 'C3_THYROID_GLAND_EXALLC.gz', 'bng': B + 'E4_GOITREMULTINOD.gz'}
H = ['chrom', 'pos', 'ref', 'alt', 'rsids', 'nearest_genes', 'pval', 'mlogp', 'beta', 'sebeta', 'af_alt', 'af_alt_cases', 'af_alt_controls']
def tbx(u, reg):
    o = subprocess.run(['tabix', u, reg], capture_output=True, text=True).stdout
    return pd.read_csv(io.StringIO(o), sep='\t', header=None, names=H) if o else pd.DataFrame(columns=H)
K = ['chrom', 'pos', 'ref', 'alt']
nul = pd.concat([pd.concat([tbx(FG[k], r).set_index(K).eval('beta / sebeta').rename(k) for k in FG], axis=1, join='inner')
                 for r in ['2:100000000-102000000', '7:50000000-52000000', '12:80000000-82000000', '18:30000000-32000000']])
nul = nul[(nul.abs() < 2).all(axis=1)]; RHO = np.corrcoef(nul.thc, nul.bng)[0, 1]
print('ρ_FG =', round(RHO, 4), 'n =', len(nul))
P = pd.read_csv(D + 'P8_TSH_lookup_PAV.tsv', sep='\t')
w = pd.read_csv('/tmp/tmr/res/wald_steiger.tsv', sep='\t', dtype={'chr': str}, low_memory=False).drop_duplicates(['source', 'gene'])
P = P.merge(w[['source', 'gene', 'ea', 'oa', 'beta', 'se']], on=['source', 'gene'])
rows = []
for _, r in P.iterrows():
    out = {}
    for k, u in FG.items():
        g = tbx(u, f'{r.chr}:{r.pos}-{r.pos}')
        g = g[((g.alt == r.ea) & (g.ref == r.oa)) | ((g.alt == r.oa) & (g.ref == r.ea))]
        if len(g): s = 1 if g.alt.iloc[0] == r.ea else -1; out[k] = (s * g.beta.iloc[0], g.sebeta.iloc[0])
    if len(out) < 2: rows.append(dict(source=r.source, gene=r.gene)); continue
    bt, st = out['thc'][0] / r.beta, out['thc'][1] / abs(r.beta); bb, sb = out['bng'][0] / r.beta, out['bng'][1] / abs(r.beta)
    d = bt - bb; sd = np.sqrt(st**2 + sb**2 - 2 * RHO * st * sb)
    rows.append(dict(source=r.source, gene=r.gene, cls=r.cls, delta_main=r.delta, p_delta_main=r.p_delta, b_cc=r.b_cc,
                     b_thc_FG=bt, p_thc_FG=2 * norm.sf(abs(bt / st)), b_bng_FG=bb, p_bng_FG=2 * norm.sf(abs(bb / sb)),
                     delta_FG=d, se_delta_FG=sd, p_delta_FG=2 * norm.sf(abs(d / sd)), same_sign_as_main=np.sign(d) == np.sign(r.delta)))
T = pd.DataFrame(rows); T.to_csv(D + 'P3_FinnGen_delta.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(T.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
ok = T.dropna(subset=['delta_FG']).astype({'same_sign_as_main': bool}); print('同向', int(ok.same_sign_as_main.sum()), '/', len(ok), '| 符号检验 P =', round(__import__('scipy.stats', fromlist=['binomtest']).binomtest(int(ok.same_sign_as_main.sum()), len(ok)).pvalue, 3))
