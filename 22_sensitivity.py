# G1 增强模块 22：敏感性分析（scDRS + MAGMA gene-property）及 Cauchy 合并
# 用法：python 22_sensitivity.py <tag> <label 列>
import os; os.environ['TQDM_DISABLE'] = '1'
import sys, subprocess, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import cauchy
tag, lab = sys.argv[1], sys.argv[2]
P, M, O = "/tmp/tmr/sc/proc", "/tmp/tmr/magma", "/tmp/tmr/sens"; os.makedirs(O, exist_ok=True)
GW = {"casecase": "GCST90627758", "ThC": "GCST90627763", "BNG": "GCST90627740", "TSH": "TSH_Zhou2020"}
GW = {k: v for k, v in GW.items() if os.path.exists(f"{M}/{v}.genes.out")}
loc = pd.read_csv(f"{M}/NCBI37.3.gene.loc", sep="\t", header=None, usecols=[0, 5], names=["GENE", "sym"])
run = lambda c: subprocess.run(c, shell=True, check=True)
a = sc.read_h5ad(f"{P}/{tag}.h5ad"); a.obs[lab] = a.obs[lab].astype(str)
vc = a.obs[lab].value_counts(); a = a[a.obs[lab].isin(vc.index[vc >= 20])].copy()

# MAGMA gene-property：各细胞类型平均 log(CPM+1)，以全体平均为条件，单侧
b = a.copy(); sc.pp.normalize_total(b, target_sum=1e6); sc.pp.log1p(b)
mean = pd.DataFrame({c: np.asarray(b[b.obs[lab] == c].X.mean(0)).ravel() for c in vc.index[vc >= 20]}, index=b.var_names)
mean.columns = ["ct_" + "".join(ch if ch.isalnum() else "_" for ch in c) for c in mean.columns]
mean["Average"] = mean.mean(1); cmap = dict(zip(mean.columns, list(vc.index[vc >= 20]) + ["Average"]))
cov = loc.drop_duplicates("sym").merge(mean, left_on="sym", right_index=True).drop(columns="sym")
cov.to_csv(f"{O}/{tag}_{lab}.covar", sep=" ", index=False)
gp = []
for k, g in GW.items():
    run(f"magma --gene-results {M}/{g}.genes.raw --gene-covar {O}/{tag}_{lab}.covar --model condition-hide=Average direction=greater --out {O}/gp_{tag}_{lab}_{k} > /dev/null")
    r = pd.read_csv(f"{O}/gp_{tag}_{lab}_{k}.gsa.out", sep=r"\s+", comment="#")
    gp.append(pd.DataFrame({"gwas": k, "cell_type": r.VARIABLE.map(cmap), "P_magma": r.P}))
gp = pd.concat(gp)

# scDRS（Python API；等同 munge-gs --weight zscore --n-max 1000）：MAGMA z 前 1000 基因、权重 = z（上限 10），
#   1000 组均值-方差匹配的对照基因集，协变量 = 截距 + 检出基因数
np.float_ = np.float64   # scDRS 1.0.2 仍调用 NumPy 2 已移除的 np.float_
import scdrs
z = pd.concat([pd.read_csv(f"{M}/{g}.genes.out", sep=r"\s+").merge(loc, on="GENE").groupby("sym").ZSTAT.mean().rename(k) for k, g in GW.items()], axis=1)
c = a.copy(); c.obs["n_genes"] = np.asarray((c.X > 0).sum(1)).ravel(); c.obs["const"] = 1.0
sc.pp.normalize_total(c, target_sum=1e4); sc.pp.log1p(c)
c = c[:, c.var_names.isin(z.index)].copy()
scdrs.preprocess(c, cov=c.obs[["const", "n_genes"]], n_mean_bin=20, n_var_bin=20, copy=False)
dr = []
for k in GW:
    zz = z[k].dropna(); zz = zz[zz.index.isin(c.var_names)].sort_values(ascending=False).head(1000)
    import glob; prev = [f for f in glob.glob(f"{O}/scdrs_{tag}_*_{k}.tsv.gz")]
    fs = pd.read_csv(prev[0], sep="\t", index_col=0) if prev else None      # 细胞分数与注释粒度无关，可复用
    if fs is not None and not fs.index.equals(c.obs_names): fs = None
    if fs is None: fs = scdrs.score_cell(c, list(zz.index), gene_weight=list(zz.clip(upper=10).values), ctrl_match_key="mean_var",
                          n_ctrl=1000, weight_opt="vs", return_ctrl_raw_score=False, return_ctrl_norm_score=True, random_seed=2026)
    if not prev: fs.to_csv(f"{O}/scdrs_{tag}_{lab}_{k}.tsv.gz", sep="\t")
    # 组水平关联按 scDRS downstream 的 assoc_mcp 定义：组内 norm_score 的 99% 分位数与对照分数比较（MC P）
    #   （库自带函数在新版 SciPy 下的异质性检验报错，这里只复现关联检验）
    ctrl = fs[[x for x in fs.columns if x.startswith("ctrl_norm_score_")]].values
    for g_ in c.obs[lab].unique():
        w = (c.obs[lab] == g_).values; t = np.quantile(fs.norm_score.values[w], 0.99); q = np.quantile(ctrl[w], 0.99, axis=0)
        dr.append(dict(gwas=k, cell_type=g_, P_scdrs=(1 + (q >= t).sum()) / (1 + ctrl.shape[1])))
dr = pd.DataFrame(dr)

# 与 seismic 合并：Cauchy 组合（等权）
se = pd.read_csv(f"/tmp/tmr/seismic/assoc_{tag}_{lab}.tsv", sep="\t").rename(columns={"pvalue": "P_seismic", "FDR": "FDR_seismic"})
m = se.merge(gp, on=["gwas", "cell_type"], how="outer").merge(dr, on=["gwas", "cell_type"], how="outer")
ps = m[["P_seismic", "P_magma", "P_scdrs"]].clip(1e-300, 1 - 1e-12)
m["P_cauchy"] = cauchy.sf(np.tan((0.5 - ps) * np.pi).mean(1))
m.to_csv(f"{O}/combined_{tag}_{lab}.tsv", sep="\t", index=False)
print(m.pivot(index="cell_type", columns="gwas", values="P_cauchy").round(4).to_string())
