# ======================================================
# Linear SReFT pipeline (exact version, with PCA init)
# ======================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(missMDA)
})

#options(browserNLdisabled = TRUE)
#compiler::enableJIT(0)                 # 念のためJIT無効（trace/debugが効きやすい）

# ---- 自作関数の読み込み ----
source("utils_paths.r")
source("synthetic_data.r")        # generate_example_data
source("core_linear_sreft_exact.r") # fit_sreft_exact
source("posthoc.r")              
source("deprecated.r")              

# ---- 出力ディレクトリ作成 ----
ensure_dirs()

# デバッグ用コマンド　(うまくいかない）
#trace(center_disease_time,
#      tracer = quote({ cat("\n[trace] enter center_disease_time\n"); browser() }),
#      print = FALSE)
#debug(center_disease_time)

# ---- 1. 合成データ生成 ----
df <- generate_sreft_data(
  n_subjects   = 300,
  obs_count_dist = "uniform",   # or "poisson"
  time_max = 3,                 # 観測値の最大
  obs_min = 3, obs_max = 5,     # 観測点数はこの範囲でランダム。min >= 1
  t0_range = c(0, 30),          # オフセット時間範囲
  biomarkers   = c("BM1","BM2","BM3","BM4"),
  slopes       = c(-0.5,-0.8,-0.3, +0.5),
  intercepts   = c(10, 15, 5, -10),
  cor_matrix   = matrix(c(
    1.0, 0.3, -0.1, 0.7,
    0.3, 1.0,  0.5, 0.4,
    -0.1, 0.5,  1.0, -0.5,
    0.7, 0.4,  -0.5, 1.0), 4, 4, byrow = TRUE),
  std_devs     = c(2.9,0.8,1.3,1.9),
  miss_rate    = c(0.3, 0.2, 0.5, 0.3),      # BMごとの欠測率
  drop_bm_prob = c(0.0, 0.0, 0.0, 0.0),  # 被験者ごとにBM丸ごと欠測
  write_csv_path = "synthetic_sreft_data.csv",
  center_to_zero = TRUE
)

# ---- 2. 差分化 ----
pp <- diff_and_save(df)
# loaded <- load_diffed()

# ---- 3. 厳密フィット（PCA初期値＋非線形最小二乗）----
fit <- fit_linear_sreft(pp$diffed,
                       pp$subject_means,
                       weights="invvar")
adj <- center_fit_axis_deprecated(fit, df)  # df は観測データ（obs_time, biomarker, value を含む）

# 2-1) VPC：推定 disease time（中心化後）で描く
plot_vpc_sreft_deprecated(fit, adj, df, facet = FALSE) #estimated t0
res <- plot_t0_true_vs_est_deprecated(adj)
print(res$plot)
res$r.squared
coef(res$lm)

#plot_biomarker_vs_diseasetime(df, fit$t0_df, t0_source = "true", facet = "FALSE")
#plot_biomarker_vs_diseasetime(df, fit$t0_df, t0_source = "estimated", facet = "FALSE")

# 2-2) b（centered）の真値と比較
true_b_cent <- attr(df, "true_b_centered")  # generate_example_data(center_to_zero=TRUE) で付与される想定

# フィッシャー行列由来の不確かさ（b_cent の SE）
# Var(b + a*shift) = Var(b) + 2*shift*Cov(b,a) + shift^2*Var(a)
fi <- compute_fisher_info_deprecated(fit$nls, pp$diffed, pp$subject_means, weights="invvar")

bm  <- names(fit$a)
M   <- length(bm)
ref <- if (!is.null(fit$ref_bm)) fit$ref_bm else bm[1]

# Fisher 共分散のインデックスを “名前で” 構築（2M-1 次元）
# a は常に全BM分ある
idx_a <- setNames(seq_len(M), bm)

# b_free は ref を除いた (M-1) 本だけがパラメータ空間に存在
b_free <- setdiff(bm, ref)
idx_b  <- setNames(M + seq_along(b_free), b_free)

# b_cent の分散（デルタ法、shift の分散は無視）
get_var_bcent <- function(k) {
  va  <- fi$cov[idx_a[k], idx_a[k]]            # Var(a_k)
  if (k %in% b_free) {
    vb  <- fi$cov[idx_b[k], idx_b[k]]          # Var(b_k)   （k ≠ ref）
    cab <- fi$cov[idx_b[k], idx_a[k]]          # Cov(b_k,a_k)
  } else {
    vb  <- 0                                   # ref は最適化パラメータに無い
    cab <- 0
  }
  vb + 2 * fit$t0_shift * cab + (fit$t0_shift^2) * va
}

se_b_cent <- sapply(bm, function(k) sqrt(get_var_bcent(k)))

# 確認用のテーブル（true_b_centered があるなら比較）
tab_b <- tibble::tibble(
  biomarker       = bm,
  #  est_b_centered  = as.numeric(fit$b_cent[bm]),
  est_b_centered  = as.numeric(adj$b_cent_centered[bm]),
  se_b_centered   = as.numeric(se_b_cent),
  ci95_low        = est_b_centered - 1.96 * se_b_centered,
  ci95_high       = est_b_centered + 1.96 * se_b_centered
)
print(tab_b)
readr::write_csv(tab_b, path_results("b_centered_comparison.csv"))

message("Done: results written to results/ and plots/")
