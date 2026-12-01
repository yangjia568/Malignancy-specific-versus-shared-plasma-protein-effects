# 32：二审 ρ。用跨性状 LD score 回归截距估计 ThC 与 BNG（及 case-case）因样本重叠导致的零效应 z 相关
#   LD score：1000G EUR MAF≥5%，1 Mb 窗口（gcta64 --ld-score，/tmp/tmr/ldsc/ld_*.score.ld）
#   两步法：先用 χ²<30 的 SNP 估截距，权重 1/max(ℓ,1)；200 块 jackknife 求 SE
import pandas as pd, numpy as np, pyarrow.dataset as ds
L = pd.concat([pd.read_csv(f'/tmp/tmr/ldsc/ld_{c}.score.ld', sep=r'\s+', usecols=['SNP', 'chr', 'bp', 'ldscore']) for c in range(1, 23)])
L = L[(L.ldscore > 0) & ~((L.chr == 6) & L.bp.between(25e6, 34e6))].drop_duplicates('SNP')
L = L.iloc[::3]   # 稀疏化回归 SNP（约每 3 个取 1 个），减少 LD 冗余
O = {'thc': 'GCST90627763', 'bng': 'GCST90627740', 'cc': 'casecase'}
N = {'thc': 4 / (1/14764 + 1/2091602), 'bng': 4 / (1/50603 + 1/1756950), 'cc': 4 / (1/8253 + 1/29742)}
def z(k):
    t = ds.dataset(f'/tmp/tmr/outcome/{O[k]}.parquet').to_table(columns=['rsid', 'effect_allele', 'other_allele', 'beta', 'standard_error', 'effect_allele_frequency']).to_pandas()
    t = t[t.rsid.isin(L.SNP) & t.effect_allele_frequency.between(0.05, 0.95)].drop_duplicates('rsid')
    t['z'] = t.beta / t.standard_error; return t.set_index('rsid')[['effect_allele', 'other_allele', 'z']]
Z = {k: z(k) for k in O}
def fit(y, l, w):
    X = np.c_[np.ones_like(l), l]; W = np.sqrt(w); return np.linalg.lstsq(X * W[:, None], y * W, rcond=None)[0]
def ldsc(a, b):
    m = Z[a].join(Z[b], lsuffix='1', rsuffix='2', how='inner').join(L.set_index('SNP'), how='inner')
    m = m[((m.effect_allele1 == m.effect_allele2) & (m.other_allele1 == m.other_allele2)) | ((m.effect_allele1 == m.other_allele2) & (m.other_allele1 == m.effect_allele2))]
    m.loc[m.effect_allele1 != m.effect_allele2, 'z2'] *= -1
    m = m[(m.z1**2 < 30) & (m.z2**2 < 30)].sort_values(['chr', 'bp'])
    y, l = (m.z1 * m.z2).values, m.ldscore.values; w = 1 / np.maximum(l, 1)
    est = fit(y, l, w); blk = np.array_split(np.arange(len(m)), 200)
    jk = np.array([fit(np.delete(y, i), np.delete(l, i), np.delete(w, i)) for i in blk])
    se = np.sqrt((len(blk) - 1) / len(blk) * ((jk - jk.mean(0))**2).sum(0))
    r_all = np.corrcoef(m.z1, m.z2)[0, 1]
    return dict(pair=f'{a}:{b}', nsnp=len(m), intercept=est[0], intercept_se=se[0], slope=est[1], r_z_chi2lt30=r_all)
res = pd.DataFrame([ldsc('thc', 'bng'), ldsc('thc', 'cc'), ldsc('bng', 'cc')])
# 单性状截距（检查 λ 与截距是否合理）
for k in O:
    m = Z[k].join(L.set_index('SNP'), how='inner'); m = m[m.z**2 < 30].sort_values(['chr', 'bp'])
    e = fit((m.z**2).values, m.ldscore.values, 1 / np.maximum(m.ldscore.values, 1)); print(k, '单性状截距', round(e[0], 3), 'n', len(m))
print(res.to_string()); res.to_csv('/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/P6_ldsc_rho.tsv', sep='\t', index=False)
