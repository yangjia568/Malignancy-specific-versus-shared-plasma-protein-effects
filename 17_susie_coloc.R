# SuSiE 多信号共定位（coloc.susie）：暴露 pQTL/eQTL 与三结局，LD 取 1000G EUR（敏感性分析）
suppressMessages({library(data.table); library(arrow); library(coloc); library(susieR); library(dplyr)})
O <- "/tmp/tmr/outcome/"; D <- "/tmp/tmr/coloc/"; BF <- "/opt/refdata/mr/ld-1kg-v3/EUR"
OUT <- list(cc = list(f = "casecase", n = 37995), thc = list(f = "GCST90627763", n = round(4 / (1/14764 + 1/2091602))),   # v2
            bng = list(f = "GCST90627740", n = round(4 / (1/50603 + 1/1756950))))
bim <- fread(paste0(BF, ".bim"), col.names = c("chr", "rsid", "cm", "pos19", "a1", "a2"))
align <- function(x) {   # x: rsid, ea, oa, z ；按 bim a1 对齐
  m <- merge(x, bim[, .(rsid, a1, a2)], by = "rsid")
  m <- m[(ea == a1 & oa == a2) | (ea == a2 & oa == a1)]
  m[ea == a2, z := -z]
  m[!(paste0(a1, a2) %in% c("AT", "TA", "CG", "GC"))][!duplicated(rsid), .(rsid, z)]
}
read_exp <- function(lab) {
  if (startsWith(lab, "eqtl_")) {
    x <- fread(paste0(D, lab, ".txt")); return(list(d = x[, .(rsid = SNP, ea = toupper(A1), oa = toupper(A2), z = b / SE)], n = 681, ch = x$Chr[1], lo = min(x$BP), hi = max(x$BP)))
  }
  x <- fread(paste0(D, lab, ".tsv")); n <- if (grepl("deCODE", lab)) median(x$N) else if (grepl("GCST9024", lab)) 3301 else 5368
  list(d = x[, .(rsid = hm_rsid, ea = toupper(hm_effect_allele), oa = toupper(hm_other_allele), z = hm_beta / standard_error)][is.finite(z)],
       n = n, ch = x$hm_chrom[1], lo = min(x$hm_pos), hi = max(x$hm_pos))
}
read_out <- function(k, ch, lo, hi) {
  o <- open_dataset(paste0(O, OUT[[k]]$f, ".parquet")) |>
    filter(chromosome == as.character(ch), base_pair_location >= lo, base_pair_location <= hi) |> collect() |> as.data.table()
  o <- o[effect_allele_frequency > 0.01 & effect_allele_frequency < 0.99]
  o[, .(rsid, ea = effect_allele, oa = other_allele, z = beta / standard_error)]
}
ldmat <- function(snps, tag) {
  f <- paste0("/tmp/tmr/res/susie_", tag)
  fwrite(data.table(snps), paste0(f, ".snps"), col.names = FALSE)
  system(sprintf("plink1.9 --bfile %s --extract %s.snps --maf 0.01 --r square spaces --out %s > /dev/null 2>&1", BF, f, f))
  system(sprintf("plink1.9 --bfile %s --extract %s.snps --maf 0.01 --make-just-bim --out %s > /dev/null 2>&1", BF, f, f))
  R <- as.matrix(fread(paste0(f, ".ld"))); b <- fread(paste0(f, ".bim"))
  dimnames(R) <- list(b$V2, b$V2); R
}

fit <- function(z, R, n) {
  s <- tryCatch(susie_rss(z = z, R = R, n = n, L = 5, max_iter = 500, estimate_residual_variance = FALSE), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  s$ncs <- length(s$sets$cs); s
}
LABS <- strsplit(Sys.getenv("SUSIE_LABS", "KDELC2_GCST90090109,KDELC2_GCST90241684,SIRPA_GCST90089033,SIRPA_GCST90243222,LY9_GCST90242966,GNMT_GCST90241293,GNMT_GCST90087711,TYMP_GCST90086706,eqtl_SDCCAG8,eqtl_CEP170,eqtl_TYMP,eqtl_SUSD4"), ",")[[1]]
res <- list()
for (lab in LABS) {
  e <- read_exp(lab); ea <- align(e$d)
  outs <- lapply(names(OUT), function(k) align(read_out(k, e$ch, e$lo, e$hi))); names(outs) <- names(OUT)
  common <- Reduce(intersect, c(list(ea$rsid), lapply(outs, `[[`, "rsid")))
  R <- ldmat(common, lab); keep <- rownames(R)
  zE <- setNames(ea$z, ea$rsid)[keep]
  sE <- fit(zE, R, e$n)
  for (k in names(OUT)) {
    zO <- setNames(outs[[k]]$z, outs[[k]]$rsid)[keep]
    sO <- fit(zO, R, OUT[[k]]$n)
    row <- data.table(label = lab, outcome = k, nsnp = length(keep), cs_exp = if (is.null(sE)) NA else sE$ncs, cs_out = if (is.null(sO)) NA else sO$ncs,
                      max_H4 = NA_real_, max_H3 = NA_real_, hit1 = NA_character_, hit2 = NA_character_)
    if (!is.null(sE) && !is.null(sO) && sE$ncs > 0 && sO$ncs > 0) {
      cs <- suppressMessages(coloc.susie(sE, sO))$summary
      if (!is.null(cs) && nrow(cs) > 0) {
        j <- which.max(cs$PP.H4.abf)
        row[, `:=`(max_H4 = cs$PP.H4.abf[j], max_H3 = cs$PP.H3.abf[j], hit1 = cs$hit1[j], hit2 = cs$hit2[j])]
      }
    }
    res[[length(res) + 1]] <- row; print(row)
  }
}
r <- rbindlist(res); fwrite(r, Sys.getenv("SUSIE_OUT", "/tmp/tmr/res/susie_coloc.tsv"), sep = "\t")
