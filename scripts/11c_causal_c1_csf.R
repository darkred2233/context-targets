# 实验 C1 第 5 步：用 grf 的因果生存森林做“数据驱动”的异质性检验（RATE / AUTOC + 最佳线性投影）
#
# 安装：install.packages(c("grf", "survival"))
# 运行：Rscript scripts/11c_causal_c1_csf.R
# 输入：results/tables/causal/c1_cm025_for_grf.csv（由 11b 导出）
# 输出：results/tables/causal/c1_step5_csf_*.csv 与 TOC 曲线 PDF
#
# 读法：
#   - average_treatment_effect：nivolumab 相对 everolimus 在 HORIZON 内多活的平均月数（双稳健估计）
#   - RATE(AUTOC) 显著 > 0：按森林预测的 CATE 排序，确实能找出获益更大的人 → 存在可利用的异质性
#   - best_linear_projection：CATE 在预设变量上的线性投影，系数 = 该变量每增加 1 SD，获益（月）变化多少

suppressPackageStartupMessages({ library(grf) })
set.seed(20261201)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
out <- file.path(root, "results", "tables", "causal")
d <- read.csv(file.path(out, "c1_cm025_for_grf.csv"))

HORIZON <- if (min(tapply(d$os_m >= 24, d$nivo, mean)) < .10) 18 else 24                       # 与预注册一致
xcols <- intersect(c("cd8", "nk", "mhc_resid", "ctl_ifn", "emt", "age_z", "mskcc_int", "prior_tx"), names(d))
X <- as.matrix(d[, xcols]); Y <- d$os_m; D <- d$os_event; W <- d$nivo
W.hat <- 0.5                    # 随机对照：倾向得分已知，传常数

# 1) 全样本森林：ATE 与 BLP（BLP 用森林自带的双稳健分数，样本外性质由 honest 分裂保证）
cs_all <- causal_survival_forest(X, Y, W, D, W.hat = W.hat, target = "RMST", horizon = HORIZON,
                                 num.threads=3, num.trees = 4000, seed = 20261201)
ate <- average_treatment_effect(cs_all)
blp <- best_linear_projection(cs_all, X[, intersect(c("cd8", "mhc_resid", "nk"), xcols), drop = FALSE])
print(ate); print(blp)
write.csv(data.frame(estimate = ate[1], std.err = ate[2]), file.path(out, "c1_step5_csf_ate.csv"), row.names = FALSE)
write.csv(as.data.frame(unclass(blp)), file.path(out, "c1_step5_csf_blp.csv"))

# 2) RATE：一半样本训练“排序器”，另一半样本评估；重复 R 次，报告中位数与全部结果
R <- 20
rate_rows <- list()
for (r in seq_len(R)) {
  idx <- sample(nrow(d)); tr <- idx[1:floor(nrow(d) / 2)]; te <- setdiff(idx, tr)
  cs_tr <- causal_survival_forest(X[tr, ], Y[tr], W[tr], D[tr], W.hat = W.hat, target = "RMST",
                                  horizon = HORIZON, num.threads=3, num.trees = 2000, seed = 20261201 + r)
  cs_te <- causal_survival_forest(X[te, ], Y[te], W[te], D[te], W.hat = W.hat, target = "RMST",
                                  horizon = HORIZON, num.threads=3, num.trees = 2000, seed = 20261201 + r)
  pri_forest <- predict(cs_tr, X[te, ])$predictions
  pri_cd8 <- X[te, "cd8"]                       # 预设单变量排序：CD8 越高越优先
  for (nm in c("forest", "cd8")) {
    pri <- if (nm == "forest") pri_forest else pri_cd8
    rt <- rank_average_treatment_effect(cs_te, pri, target = "AUTOC")
    rate_rows[[length(rate_rows) + 1]] <- data.frame(rep = r, priority = nm, estimate = rt$estimate,
                                                     std.err = rt$std.err)
    if (r == 1) {
      pdf(file.path(out, paste0("c1_step5_toc_", nm, ".pdf")), width=7, height=5, useDingbats=FALSE)
      method_label <- if (nm == "forest") "Causal survival forest" else "Baseline CD8 score"
      plot(rt, main=paste(method_label, "ranking"), xlab="Fraction of patients prioritized",
           ylab="Excess 24-month RMST benefit (months)", col="#176B78", lwd=2,
           sub="First held-out split; dashed lines show pointwise 95% intervals",
           ci.args=list(col="#60848A", lwd=1))
      dev.off()
    }
  }
}
rates <- do.call(rbind, rate_rows)
rates$z <- rates$estimate / rates$std.err
write.csv(rates, file.path(out, "c1_step5_csf_rate.csv"), row.names = FALSE)
print(aggregate(cbind(estimate, z) ~ priority, data = rates, FUN = median))
cat("\n判断标准（预注册写死）：中位 z > 1.645 才算“存在可利用异质性”；否则报告为未检出，而不是“无异质性”。\n")
