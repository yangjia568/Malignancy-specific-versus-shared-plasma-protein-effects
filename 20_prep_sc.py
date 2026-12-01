# G1 增强模块 20：甲状腺单细胞 → 稀疏矩阵（seismic 用 MTX，scDRS 用 h5ad）
#   GSE182416：正常甲状腺 7 例，剔除 Low quality；两级注释 global / sub
#   GSE193581：PTC/ATC/癌旁正常，作者 celltype 注释 + 样本类型（NORM/PTC/ATC）
import os, sys, tarfile, gzip, io, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio, anndata as ad
S = "/tmp/tmr/sc"; O = "/tmp/tmr/sc/proc"; os.makedirs(O, exist_ok=True)

def dense_txt_to_csr(fh, chunk=2000):
    it = pd.read_csv(fh, sep="\t", index_col=0, chunksize=chunk)
    genes, blocks, cells = [], [], None
    for ch in it:
        ch = ch.drop(columns=[c for c in ch.columns if ch[c].dtype == object])   # GSE182416 每行多一列重复的基因名
        cells = ch.columns if cells is None else cells
        genes += list(ch.index); blocks.append(sp.csr_matrix(ch.values.astype(np.float32)))
    return sp.vstack(blocks).T.tocsr(), np.array(genes), np.array(cells)   # 细胞 × 基因

def save(X, genes, obs, tag):
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)); a.var_names_make_unique()
    a.write_h5ad(f"{O}/{tag}.h5ad", compression="gzip")
    sio.mmwrite(f"{O}/{tag}_counts.mtx", a.X.T.tocsc())          # 基因 × 细胞，供 R
    pd.Series(a.var_names).to_csv(f"{O}/{tag}_genes.txt", index=False, header=False)
    a.obs.to_csv(f"{O}/{tag}_obs.tsv", sep="\t"); print(tag, a.shape, flush=True)

if "hong" in sys.argv:
    m = pd.read_csv(f"{S}/GSE182416_Thyroid_normal_7samples_metadata.txt.gz", sep="\t", index_col=0)
    X, g, c = dense_txt_to_csr(f"{S}/GSE182416_Thyroid_normal_7samples_54726cells_raw_count.txt.gz")
    obs = m.reindex(c); assert obs.celltype_global.notna().all(), "barcode 不匹配"
    keep = ~obs.celltype_sub.isin(["Low quality", "Low-quality"]).values
    obs = obs[keep].rename(columns={"orig.ident_new": "donor", "celltype_global": "ct_global", "celltype_sub": "ct_sub"})
    save(X[keep], g, obs[["donor", "ct_global", "ct_sub"]], "hong")

if "lu" in sys.argv:
    ann = pd.read_csv(f"{S}/GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    Xs, obs_l, G = [], [], None
    with tarfile.open(f"{S}/GSE193581_RAW.tar") as t:
        for mbr in t.getmembers():
            if "UMI" not in mbr.name: continue
            X, g, c = dense_txt_to_csr(io.BytesIO(gzip.decompress(t.extractfile(mbr).read())))
            sid = mbr.name.split("_")[1]; bc = np.array([f"{sid}_{x}" if not str(x).startswith(sid) else x for x in c])
            k = pd.Index(bc).isin(ann.index); print(mbr.name, X.shape, "annotated", k.sum(), flush=True)
            if G is None: G = g
            X = X[:, pd.Index(g).get_indexer(G)] if not np.array_equal(g, G) else X
            Xs.append(X[k]); obs_l.append(ann.loc[bc[k]])
    obs = pd.concat(obs_l); obs.columns = ["sample", "ct"]
    obs["tissue"] = obs["sample"].str.extract(r"^(NORM|PTC|ATC)")[0]
    obs["ct_tissue"] = np.where(obs.ct.str.contains("pithel|hyro|umor|alig", case=False), obs.tissue + "_" + obs.ct, obs.ct)
    save(sp.vstack(Xs).tocsr(), G, obs, "lu")
