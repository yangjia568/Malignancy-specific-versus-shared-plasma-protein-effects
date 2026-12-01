# 指示事件（collider）偏倚校正：SlopeHunter（主）与 Dudbridge CWLS（对照）
suppressMessages({library(data.table); library(SlopeHunter, lib.loc = "/tmp/tmr/Rlib")})
d <- fread("/tmp/tmr/res/sh_input.tsv")
set.seed(2026)
sh <- hunt(dat = as.data.frame(d), snp_col = "SNP", xbeta_col = "b_x", xse_col = "se_x", xp_col = "p_x",
           ybeta_col = "b_y", yse_col = "se_y", yp_col = "p_y", xp_thresh = 0.001, Bootstrapping = TRUE, M = 200, show_adjustments = FALSE, seed = 2026)
print(sh$b); print(sh$bse)
# Dudbridge 2019 CWLS：IVW 回归斜率经回归稀释校正（全部修剪 SNP）
w <- 1 / d$se_y^2
b_ivw <- sum(w * d$b_x * d$b_y) / sum(w * d$b_x^2)
dil <- sum(w * d$b_x^2) / (sum(w * d$b_x^2) - sum(w * d$se_x^2))
b_cwls <- b_ivw * dil
cat("SlopeHunter b =", sh$b, "SE =", sh$bse, "\nCWLS b =", b_cwls, "(IVW", b_ivw, "dilution", dil, ")\n")
fwrite(data.table(method = c("SlopeHunter", "CWLS"), b = c(sh$b, b_cwls), se = c(sh$bse, NA), n_snp = c(sum(d$p_x < 1e-3), nrow(d))),
       "/tmp/tmr/res/collider_slope.tsv", sep = "\t")
