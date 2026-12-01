# coloc.abf：候选蛋白 cis 区段（INTERVAL/AGES pQTL，GTEx V10 甲状腺 eQTL）× 三套结局
suppressMessages({library(data.table); library(arrow); library(coloc); library(dplyr)})
O <- "/tmp/tmr/outcome/"; D <- "/tmp/tmr/coloc/"
OUT <- list(cc = list(f = "casecase", s = 8253 / 37995),
            thc = list(f = "GCST90627763", s = 14764 / (14764 + 2091602)),   # v2：完整欧裔 ThC（含 CCPM）
            bng = list(f = "GCST90627740", s = 50603 / (50603 + 1756950)))
get_out <- function(k, ch, lo, hi) {
  open_dataset(paste0(O, OUT[[k]]$f, ".parquet")) |>
    filter(chromosome == as.character(ch), base_pair_location >= lo, base_pair_location <= hi) |>
    collect() |> as.data.table()
}
run1 <- function(ex, k, label) {
  ch <- ex$chr[1]; o <- get_out(k, ch, min(ex$pos), max(ex$pos))
  m <- merge(ex, o, by.x = "pos", by.y = "base_pair_location")
  m <- m[(toupper(ea) == effect_allele & toupper(oa) == other_allele) |
         (toupper(ea) == other_allele & toupper(oa) == effect_allele)]
  m[, by := ifelse(toupper(ea) == effect_allele, beta, -beta)]
  m <- m[is.finite(b) & is.finite(se) & se > 0 & is.finite(by) & standard_error > 0]
  m[, maf := pmin(effect_allele_frequency, 1 - effect_allele_frequency)]
  m <- m[is.finite(maf) & maf > 0.001]
  m <- m[!duplicated(pos)]
  m[, snp := paste0(ch, ":", pos)]
  if (nrow(m) < 50) return(NULL)
  d1 <- list(beta = m$b, varbeta = m$se^2, type = "quant", N = ex$N[1], MAF = m$maf, snp = m$snp)
  d2 <- list(beta = m$by, varbeta = m$standard_error^2, type = "cc", s = OUT[[k]]$s, snp = m$snp)
  r <- lapply(c(1e-5, 5e-6), function(p12) suppressMessages(coloc.abf(d1, d2, p12 = p12))$summary)
  top1 <- m[which.max(abs(b / se))]; top2 <- m[which.max(abs(by / standard_error))]
  data.table(label = label, outcome = k, nsnp = nrow(m),
             PP.H3 = r[[1]]["PP.H3.abf"], PP.H4 = r[[1]]["PP.H4.abf"], PP.H4_p12_5e6 = r[[2]]["PP.H4.abf"],
             top_exp = top1$rsid, p_exp = min(m$p), top_out = top2$rsid, p_out = min(m$p_value),
             r_same_top = top1$pos == top2$pos)
}

load_pqtl <- function(f) {
  x <- fread(f)
  N <- if (grepl("deCODE", f)) median(x$N) else if (grepl("GCST9024", f)) 3301 else 5368   # deCODE（31 截取）/ INTERVAL / AGES
  x[, .(chr = hm_chrom, pos = hm_pos, ea = hm_effect_allele, oa = hm_other_allele, b = hm_beta,
        se = standard_error, p = p_value, N = N)][is.finite(b) & is.finite(se)]
}
SMR <- "/tmp/tmr/bin/smr-1.4.3-linux-x86_64/squashfs-root/AppRun"
load_eqtl <- function(gene) {
  epi <- rbindlist(lapply(1:22, function(c) fread(sprintf("/tmp/tmr/eqtl/Thyroid.v10.eQTL.cis_qtl_pairs.%d.epi", c))[, chrf := c]))
  hit <- epi[V5 == gene]
  if (nrow(hit) == 0) return(NULL)
  pr <- hit$V2[1]; c <- hit$chrf[1]; out <- paste0(D, "eqtl_", gene)
  system(sprintf("%s --beqtl-summary /tmp/tmr/eqtl/Thyroid.v10.eQTL.cis_qtl_pairs.%d --query 1 --probe %s --out %s > /dev/null 2>&1",
                 SMR, c, pr, out))
  x <- fread(paste0(out, ".txt"))
  x <- x[, .(chr = Chr, pos = BP, ea = A1, oa = A2, b = b, se = SE, p = p, N = 681)]
  w <- as.numeric(Sys.getenv("EQTL_WIN", "0"))   # 二审敏感性：EQTL_WIN=5e5 时只取 eQTL 领头 SNP ±500 kb，与 pQTL 区段一致
  if (w > 0) x <- x[abs(pos - x[which.min(p)]$pos) <= w]
  x
}
res <- list()
for (f in if (Sys.getenv("SKIP_PQTL") == "") list.files(D, pattern = Sys.getenv("PQTL_PATTERN", "^[A-Z0-9]+_GCST[0-9]+\\.tsv$"), full.names = TRUE) else character(0)) {   # SKIP_PQTL=1：只跑 eQTL
  ex <- load_pqtl(f); lab <- sub("\\.tsv$", "", basename(f))
  for (k in names(OUT)) res[[length(res) + 1]] <- run1(ex, k, paste0("pQTL:", lab))
}
GENES <- strsplit(Sys.getenv("EQTL_GENES", "SDCCAG8,CEP170,KDELC2,SIRPA,LY9,TG,ERI1,MSRA,BCL2L15,OMG,GNMT,CTSB,VAT1,TMEM106A,TYMP,TGM4,SUSD4,FAM171A1,TIMP4,ABO"), ",")[[1]]
for (g in GENES) {
  ex <- tryCatch(load_eqtl(g), error = function(e) NULL)
  if (is.null(ex)) { message("无 eQTL 探针: ", g); next }
  for (k in names(OUT)) res[[length(res) + 1]] <- run1(ex, k, paste0("eQTL:", g))
}
r <- rbindlist(res)
fwrite(r, Sys.getenv("COLOC_OUT", "/tmp/tmr/res/coloc_results.tsv"), sep = "\t")
print(r[, .(label, outcome, nsnp, PP.H3 = round(PP.H3, 3), PP.H4 = round(PP.H4, 3), PP.H4_p12_5e6 = round(PP.H4_p12_5e6, 3), top_exp, p_exp = signif(as.numeric(p_exp), 2), top_out, p_out = signif(p_out, 2), r_same_top)])
