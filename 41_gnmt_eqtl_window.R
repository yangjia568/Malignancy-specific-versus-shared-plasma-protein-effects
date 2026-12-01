# 41：GNMT 甲状腺 eQTL 共定位窗口敏感性。原 ±1 Mb cis 窗口内 ThC 最强信号在 43.93 Mb（VEGFA 区，距 GNMT 约 0.97 Mb）
suppressMessages({library(data.table); library(arrow); library(coloc); library(dplyr)})
e <- fread("/tmp/tmr/coloc/eqtl_GNMT.txt")[Freq > 0.01 & Freq < 0.99]
OUT <- list(thc = c("GCST90627763", 14764, 2091602), bng = c("GCST90627740", 50603, 1756950), cc = c("casecase", NA, NA))
res <- list()
for (w in c(1e6, 5e5, 2.5e5)) for (k in names(OUT)) {
  lo <- 42962309 - w; hi <- 42962309 + w
  x <- open_dataset(paste0("/tmp/tmr/outcome/", OUT[[k]][1], ".parquet")) |> filter(chromosome == "6", base_pair_location >= lo, base_pair_location <= hi) |> collect() |> as.data.table()
  m <- merge(e[BP >= lo & BP <= hi, .(snp = SNP, b, SE, Freq)], x[!is.na(rsid), .(snp = rsid, bo = beta, so = standard_error)], by = "snp")[!duplicated(snp)]
  d2 <- if (k == "cc") list(beta = m$bo, varbeta = m$so^2, type = "cc", snp = m$snp) else
    list(beta = m$bo, varbeta = m$so^2, type = "cc", snp = m$snp, s = as.numeric(OUT[[k]][2]) / (as.numeric(OUT[[k]][2]) + as.numeric(OUT[[k]][3])))
  r <- suppressMessages(coloc.abf(list(beta = m$b, varbeta = m$SE^2, type = "quant", N = 681, MAF = pmin(m$Freq, 1 - m$Freq), snp = m$snp), d2))
  res[[length(res) + 1]] <- data.table(window_kb = w / 1000, outcome = k, nsnp = nrow(m), PP.H3 = r$summary["PP.H3.abf"], PP.H4 = r$summary["PP.H4.abf"],
                                       top_out = m$snp[which.min(m$so / abs(m$bo))])
}
r <- rbindlist(res); print(r)
fwrite(r, "/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/P10_GNMT_eqtl_window.tsv", sep = "\t")
