# 阳性对照：遗传预测 TSH 对 ThC、BNG 与 ThC-vs-BNG 的 MR（IVW、MR-Egger、加权中位数）
suppressMessages({library(data.table); library(TwoSampleMR)})
iv <- fread("/tmp/tmr/tsh/tsh_iv.tsv")
exp <- format_data(as.data.frame(iv), type = "exposure", snp_col = "SNP", beta_col = "Effect", se_col = "SE",
                   effect_allele_col = "Allele1", other_allele_col = "Allele2", eaf_col = "Freq", pval_col = "P",
                   samplesize_col = "N")
exp$effect_allele.exposure <- toupper(exp$effect_allele.exposure); exp$other_allele.exposure <- toupper(exp$other_allele.exposure)
exp$exposure <- "TSH"
res <- list(); het <- list(); egg <- list()
for (k in c("cc", "thc", "bng")) {
  o <- fread(sprintf("/tmp/tmr/outcome/%s.ma", k))[SNP %in% exp$SNP]
  out <- format_data(as.data.frame(o), type = "outcome", snp_col = "SNP", beta_col = "b", se_col = "se",
                     effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "freq", pval_col = "p", samplesize_col = "n")
  out$outcome <- k
  h <- harmonise_data(exp, out, action = 2)
  r <- mr(h, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
  res[[k]] <- r; het[[k]] <- mr_heterogeneity(h); egg[[k]] <- mr_pleiotropy_test(h)
}
r <- rbindlist(res); r[, OR := exp(b)]
print(r[, .(outcome, method, nsnp, b = round(b, 3), se = round(se, 3), OR = round(OR, 2), pval = signif(pval, 2))])
print(rbindlist(egg)[, .(outcome, egger_intercept, pval)])
fwrite(r, "/tmp/tmr/res/tsh_mr.tsv", sep = "\t")
# 二审：异质性（Cochran Q、I²）与 MR-Egger 截距，另存
hh <- rbindlist(het)[method == "Inverse variance weighted"][, I2 := pmax(0, (Q - Q_df) / Q)]
ee <- rbindlist(egg)[, .(outcome, egger_intercept, egger_intercept_se = se, egger_intercept_p = pval)]
q <- merge(hh[, .(outcome, nsnp = Q_df + 1, Q, Q_df, Q_pval, I2)], ee, by = "outcome"); print(q)
fwrite(q, "/tmp/tmr/res/tsh_heterogeneity.tsv", sep = "\t")
