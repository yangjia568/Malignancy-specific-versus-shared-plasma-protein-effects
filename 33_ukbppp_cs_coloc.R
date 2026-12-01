# 33：二审 Q3。发现平台（UKB-PPP，Olink）cis 可信集与三结局的共定位
#   蛋白侧：Open Targets Platform 26.09 的 UKB-PPP SuSiE-inf 95% 可信集（成员 logBF；非成员记 0）
#   结局侧：(a) SuSiE（L=5，1000G EUR LD）的 lbf_variable；(b) 单信号 ABF（W=0.2²）
#   coloc.bf_bf，先验 p1=p2=1e-4，p12=5e-6（与 coloc.susie 默认一致）；另报 p12=1e-5
suppressMessages({library(data.table); library(arrow); library(coloc); library(susieR); library(dplyr)})
O <- "/tmp/tmr/outcome/"; Q <- "/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/ukbppp_opentargets/"; BF <- "/opt/refdata/mr/ld-1kg-v3/EUR"
OUT <- list(cc = list(f = "casecase", n = 37995), thc = list(f = "GCST90627763", n = round(4 / (1/14764 + 1/2091602))),
            bng = list(f = "GCST90627740", n = round(4 / (1/50603 + 1/1756950))))
bim <- fread(paste0(BF, ".bim"), col.names = c("chr", "rsid", "cm", "pos19", "a1", "a2"))
DROP <- c("1_223547414_G_A", "22_50540502_C_T")   # SUSD4 伪信号（β −2.99，logBF 异常）；TYMP 纯度 0.48 的可信集
res <- list()
for (g in c("TYMP", "LY9", "SDCCAG8", "SUSD4")) {
  cs <- fread(paste0(Q, "ukbppp_cs_", g, ".tsv"))[isTransQtl == FALSE & !(leadVariantId %in% DROP)]
  ch <- cs$chr_b38[1]; lo <- min(cs$locusStart); hi <- max(cs$locusEnd)
  cs <- cs[pos_b38 >= lo & pos_b38 <= hi]
  o <- lapply(names(OUT), function(k) {
    x <- open_dataset(paste0(O, OUT[[k]]$f, ".parquet")) |>
      filter(chromosome == as.character(ch), base_pair_location >= lo, base_pair_location <= hi) |> collect() |> as.data.table()
    x <- x[effect_allele_frequency > 0.01 & effect_allele_frequency < 0.99 & !is.na(rsid)]
    m <- merge(x[, .(rsid, ea = effect_allele, oa = other_allele, b = beta, se = standard_error)], bim[, .(rsid, a1, a2)], by = "rsid")
    m <- m[(ea == a1 & oa == a2) | (ea == a2 & oa == a1)][!(paste0(a1, a2) %in% c("AT", "TA", "CG", "GC"))][!duplicated(rsid)]
    m[ea == a2, b := -b]; m[, .(rsid, z = b / se, se)]
  }); names(o) <- names(OUT)
  common <- Reduce(intersect, lapply(o, `[[`, "rsid"))
  f <- paste0("/tmp/tmr/res/ukbcs_", g); fwrite(data.table(common), paste0(f, ".snps"), col.names = FALSE)
  system(sprintf("plink1.9 --bfile %s --extract %s.snps --maf 0.01 --r square spaces --make-just-bim --out %s > /dev/null 2>&1", BF, f, f))
  R <- as.matrix(fread(paste0(f, ".ld"))); keep <- fread(paste0(f, ".bim"))$V2; dimnames(R) <- list(keep, keep)
  # 蛋白 lbf 矩阵：每个 cis 可信集一行
  sets <- split(cs, by = "studyLocusId")   # 按 studyLocusId 拆分（credibleSetIndex 在不同区段间会重复）
  B1 <- t(sapply(sets, function(s) { v <- setNames(rep(0, length(keep)), keep); h <- s[rsIds %in% keep]; v[h$rsIds] <- h$logBF; v }))
  if (is.null(dim(B1))) B1 <- matrix(B1, nrow = 1, dimnames = list(names(sets), keep))
  mass <- sapply(sets, function(s) sum(s[rsIds %in% keep]$posteriorProbability))
  for (k in names(OUT)) {
    z <- setNames(o[[k]]$z, o[[k]]$rsid)[keep]; se <- setNames(o[[k]]$se, o[[k]]$rsid)[keep]
    abf <- matrix(-0.5 * log(1 + 0.04 / se^2) + 0.5 * z^2 * (0.04 / (se^2 + 0.04)), nrow = 1, dimnames = list("abf", keep))
    s <- tryCatch(susie_rss(z = z, R = R, n = OUT[[k]]$n, L = 5, max_iter = 500, estimate_residual_variance = FALSE), error = function(e) NULL)
    B2s <- if (!is.null(s) && length(s$sets$cs) > 0) { m <- s$lbf_variable[s$sets$cs_index, , drop = FALSE]; colnames(m) <- keep; m } else NULL
    for (typ in c("susie", "abf")) {
      B2 <- if (typ == "susie") B2s else abf
      if (is.null(B2)) { res[[length(res) + 1]] <- data.table(gene = g, outcome = k, outcome_model = typ, note = "无结局 SuSiE 可信集"); next }
      for (p12 in c(5e-6, 1e-5)) {
        r <- suppressMessages(coloc.bf_bf(B1, B2, p12 = p12))$summary
        r <- as.data.table(r)[, .(gene = g, outcome = k, outcome_model = typ, p12, pqtl_set = idx1, pqtl_lead = sapply(sets, function(s) s$rsIds[which.max(s$posteriorProbability)])[idx1], out_set = idx2, hit1, hit2,
                                  PP.H3 = PP.H3.abf, PP.H4 = PP.H4.abf, pqtl_mass_in_panel = mass[idx1], nsnp = length(keep),
                                  out_min_p = min(2 * pnorm(-abs(z)), na.rm = TRUE))]
        res[[length(res) + 1]] <- r
      }
    }
  }
}
r <- rbindlist(res, fill = TRUE); print(r[p12 == 5e-6 | is.na(p12)], nrows = 200)
fwrite(r, "/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/P9_ukbppp_cs_coloc.tsv", sep = "\t")
