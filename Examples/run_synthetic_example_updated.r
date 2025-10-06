# ======================================================
# Linear SReFT pipeline (for Version 1.01)
# ======================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(missMDA)
})

# ---- 自作関数の読み込み ----
source("utils_paths.r")
source("synthetic_data.r")        # generate_example_data
source("core_linear_sreft_exact.r") # fit_sreft_exact
source("posthoc.r")              

# ---- 出力ディレクトリ作成 ----
ensure_dirs()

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
adj <- center_fit_axis(fit, df)             # ①中心化（O(N)）
check_centering(adj, df)                    # ②ゼロ確認（任意）
plot_vpc_estimated(adj, df)                 # ③VPC（推定軸）
plot_t0_scatter(adj, df)             # ④t0 散布図（45°線＋回帰）

# ---- 4. Fisher行列近似 ----
fi <- compute_fisher_info(
  fit             = fit,
  diffed          = pp$diffed,
  subject_means   = pp$subject_means,
  weights         = "invvar"
)

# b_cent を再構成
b_cent <- fit$b + fit$a * adj$shift_est  # <- ★これを追加★

# 結果まとめ
delta  <- adj$shift_est
bm     <- names(fit$a)
b_cent <- fit$b + fit$a * delta

se_a      <- sqrt(pmax(0, fi$var_a[bm]))
se_b_raw  <- fi$var_b[bm]          # ref は NA のはず
se_b      <- sqrt(pmax(0, se_b_raw))

# b_cent のSE：非refは var_b + delta^2 var_a、refは delta^2 var_a のみ
ref_bm <- if (!is.null(fit$ref_bm)) fit$ref_bm else bm[1]
var_b_cent <- se_b_raw + (delta^2) * fi$var_a[bm]
var_b_cent[ref_bm] <- (delta^2) * fi$var_a[ref_bm]

se_b_cent <- sqrt(pmax(0, var_b_cent))

tab <- tibble::tibble(
  biomarker = bm,
  a_hat     = as.numeric(fit$a[bm]),
  se_a      = se_a,
  b_cent    = as.numeric(b_cent[bm]),
  se_b_cent = se_b_cent
)

print(tab)
readr::write_csv(tab, path_results("fisher_summary.csv"))

message("Done: results written to results/ and plots/")
