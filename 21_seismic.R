# G1 增强模块 21：seismic 细胞类型-性状关联 + 影响基因
# 用法：Rscript 21_seismic.R <tag> <label 列>   例：hong ct_sub
suppressMessages({.libPaths(c("/tmp/rlib", .libPaths())); library(seismicGWAS); library(Matrix)
  library(SingleCellExperiment); library(scuttle); library(data.table)})
a <- commandArgs(TRUE); tag <- a[1]; lab <- a[2]
P <- "/tmp/tmr/sc/proc"; M <- "/tmp/tmr/magma"; out <- "/tmp/tmr/seismic"; dir.create(out, FALSE)
GW <- c(casecase = "GCST90627758", ThC = "GCST90627763", BNG = "GCST90627740", TSH = "TSH_Zhou2020")
X <- readMM(sprintf("%s/%s_counts.mtx", P, tag)); X <- as(X, "CsparseMatrix")
rownames(X) <- readLines(sprintf("%s/%s_genes.txt", P, tag))
obs <- fread(sprintf("%s/%s_obs.tsv", P, tag), data.table = FALSE, header = TRUE); colnames(X) <- obs[[1]]
sce <- SingleCellExperiment(list(counts = X), colData = DataFrame(obs[, -1, drop = FALSE]))
sce <- logNormCounts(sce)                       # 与 seismic 教程一致：scuttle 库大小归一化 + log2
sce$idents <- as.character(colData(sce)[[lab]])
ss <- calc_specificity(sce, ct_label_col = "idents")
fwrite(data.table(gene = rownames(ss), as.data.table(ss)), sprintf("%s/spec_%s_%s.tsv.gz", out, tag, lab), sep = "\t")
loc <- fread(sprintf("%s/NCBI37.3.gene.loc", M), header = FALSE)[, .(GENE = V1, sym = V6)]
res <- list(); inf <- list()
for (k in names(GW)) {
  f <- sprintf("%s/%s.genes.out", M, GW[k]); if (!file.exists(f)) next
  mg <- merge(fread(f), loc, by = "GENE")[, .(ZSTAT = mean(ZSTAT)), by = sym]   # 同名基因取平均（同原文）
  r <- as.data.table(get_ct_trait_associations(ss, mg, magma_gene_col = "sym", magma_z_col = "ZSTAT"))
  r[, gwas := k]; res[[k]] <- r
  for (ct in r[FDR < 0.05, cell_type]) {
    ig <- as.data.table(find_inf_genes(ct, ss, mg, magma_gene_col = "sym", magma_z_col = "ZSTAT"))
    ig[, `:=`(gwas = k, cell_type = ct)]; inf[[paste(k, ct)]] <- ig
  }
}
R <- rbindlist(res, fill = TRUE); fwrite(R, sprintf("%s/assoc_%s_%s.tsv", out, tag, lab), sep = "\t")
if (length(inf)) fwrite(rbindlist(inf, fill = TRUE), sprintf("%s/infgenes_%s_%s.tsv", out, tag, lab), sep = "\t")
print(dcast(R, cell_type ~ gwas, value.var = "FDR")[order(casecase)], digits = 3)
