# R/posthoc.R
# ============================================================
# VPC 検証: t0 推定値 vs 真値 （疾患時間の平均を0補正した基準）
# ============================================================
# 推定t0の座標（disease time = obs_time + t0_est）を平均0に再中心化し、
# それに整合する b を同じ中心に合わせて返す。
center_fit_axis <- function(fit, obs_df,
                                 t0_col = "t0_est",
                                 time_col = "obs_time") {
  # 1) shift_est = mean(obs_time + t0_est)
  tmp <- dplyr::left_join(
    obs_df[, c("subject", time_col)],
    fit$t0_df[, c("subject", t0_col)],
    by = "subject"
  )
  disease_time_est_raw <- tmp[[time_col]] + tmp[[t0_col]]
  shift_est <- mean(disease_time_est_raw, na.rm = TRUE)
  
  # 2) 推定 t0 を中心化
  t0_df_centered <- fit$t0_df |>
    dplyr::mutate(!!t0_col := .data[[t0_col]] - shift_est)
  
  # 3) 最小の診断だけ残す
  list(
    shift_est = shift_est,
    t0_df_centered = t0_df_centered[, c("subject", t0_col), drop = FALSE],
    diag = list(
      n_used = sum(!is.na(disease_time_est_raw)),
      mean_obs_time = mean(obs_df[[time_col]], na.rm = TRUE)
    )
  )
}

# ============================================================
# 散布図プロット: t0_est vs t0_true （どちらも補正済み）
# ============================================================

plot_vpc_estimated <- function(adj, obs_df,
                                    time_col = "obs_time",
                                    alpha = 0.5, size = 1.3, facet = FALSE) {
  tmp <- dplyr::left_join(
    obs_df[, c("subject", time_col, "biomarker", "value")],
    adj$t0_df_centered,
    by = "subject"
  ) |>
    dplyr::mutate(disease_time_est_centered = .data[[time_col]] + t0_est)
  
  p <- ggplot2::ggplot(
    tmp, ggplot2::aes(x = disease_time_est_centered, y = value, color = biomarker)
  ) +
    ggplot2::geom_point(alpha = alpha, size = size, na.rm = TRUE) +
    ggplot2::labs(x = "Disease time (estimated, centered)", y = "Biomarker value") +
    ggplot2::theme_bw() +
    { if (facet) ggplot2::facet_wrap(~ biomarker, scales = "free_y") else ggplot2::theme() }
  
  p
}

plot_t0_scatter <- function(adj, obs_df,
                                 t0_col = "t0_est",
                                 point_alpha = 0.6, point_size = 1.5) {
  # true の中心化方針
  attr_shift_true <- attr(obs_df, "time_shift_applied")
  true_tbl <- obs_df |>
    dplyr::distinct(subject, true_t0) |>
    dplyr::mutate(
      true_t0_centered =
        if (!is.null(attr_shift_true)) true_t0 else true_t0 - adj$shift_est
    )
  
  df_plot <- dplyr::left_join(
    true_tbl[, c("subject", "true_t0_centered")],
    adj$t0_df_centered[, c("subject", t0_col)],
    by = "subject"
  ) |>
    dplyr::rename(est_t0_centered = !!t0_col) |>
    dplyr::filter(is.finite(true_t0_centered), is.finite(est_t0_centered))
  
  # 回帰（傾き・切片・R^2）
  fit_lm <- stats::lm(est_t0_centered ~ true_t0_centered, data = df_plot)
  smry <- summary(fit_lm)
  
  # 45度線（平均を揃えて描く）
  m_true <- mean(df_plot$true_t0_centered, na.rm = TRUE)
  m_est  <- mean(df_plot$est_t0_centered,  na.rm = TRUE)
  b_eq   <- m_est - m_true  # y = x + b_eq
  
  p <- ggplot2::ggplot(df_plot,
                       ggplot2::aes(x = true_t0_centered, y = est_t0_centered)) +
    ggplot2::geom_point(alpha = point_alpha, size = point_size) +
    ggplot2::geom_abline(slope = 1, intercept = b_eq,
                         linetype = "dashed", color = "red") +
    ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black") +
    ggplot2::labs(
      title = sprintf(
        "True vs Estimated t0 (centered)\nLM: est = %.3f + %.3f * true  (R^2=%.3f)",
        coef(fit_lm)[1], coef(fit_lm)[2], smry$r.squared
      ),
      x = "True t0 (centered, est-axis)",
      y = "Estimated t0 (centered)"
    ) +
    ggplot2::theme_bw()
  
  list(plot = p, lm = fit_lm, r.squared = smry$r.squared)
}

# フィッシャー情報（a,b）: J = ∂r/∂θ の数値ヤコビアンで近似
# - fit_nls : fit$nls を渡す（minpack.lm::nls.lm の返り値）
# - diffed_df: diff_and_save() の diffed
# - means_df : diff_and_save() の subject_means（mean_time, ybar, n_obs_total を含む）
# - weights  : "none" / "invvar" / "custom"
# - custom_weights: named numeric (names=bm), r に sqrt(w) を掛ける
# 置換版：ゲージ固定（b_ref = 0）に対応した Fisher
# ---- Fisher (lite) ---------------------------------------------------------
# 必要: dplyr, tibble, purrr
# 前提:
#  - diffed: 差分化データ（列例）
#       biomarker, dt, dy, (任意)w  または var から w=1/var を作る
#  - subject_means: 被験者平均（列例）
#       subject, biomarker, ybar, tbar_est  （tbar_est は中心化後でなくてOK。式の中で補正します）
#  - fit: fit_linear_sreft() の戻り（$a, $b, $ref_bm, $t0_shift など）
#
compute_fisher_info <- function(fit, diffed, subject_means, weights=c("invvar","equal")) {
  weights <- match.arg(weights)
  bm <- names(fit$a)
  ref_bm <- if (!is.null(fit$ref_bm)) fit$ref_bm else bm[1]
  
  var_a <- setNames(rep(NA_real_, length(bm)), bm)
  var_b <- setNames(rep(NA_real_, length(bm)), bm)
  
  for (k in bm) {
    dsub <- diffed[diffed$biomarker == k, ]
    
    dx <- dsub$dx
    dy <- dsub$dy
    w  <- if ("w" %in% names(dsub) && weights=="invvar") {
      # w は “分散の逆数“ を想定。0や非有限を避ける
      ww <- dsub$w
      ww[!is.finite(ww) | ww <= 0] <- NA_real_
      1 / ww
    } else {
      rep(1, nrow(dsub))
    }
    
    ok <- is.finite(dx) & is.finite(dy) & is.finite(w)
    dx <- dx[ok]; dy <- dy[ok]; w <- w[ok]
    
    if (length(dy) < 3 || sd(dx) < 1e-8) {
      next  # ここは既定の NA のまま返す
    }
    
    X <- cbind(dx, 1)
    # WLS の正規方程式
    Xw <- X * sqrt(w)
    XtWX <- crossprod(Xw, Xw)
    ridge <- 1e-8
    G <- XtWX + diag(ridge, 2L)
    
    Ginv <- tryCatch(solve(G), error = function(e) MASS::ginv(G))
    
    # 対角が Var 推定
    var_a[k] <- Ginv[1,1]
    var_b[k] <- Ginv[2,2]
  }
  
  # ref の b は最適化空間に無い → NA を明示
  var_b[ref_bm] <- NA_real_
  
  # NaN を NA に正規化（sqrt で NaN が残らないように）
  var_a[!is.finite(var_a)] <- NA_real_
  var_b[!is.finite(var_b)] <- NA_real_
  
  list(var_a = var_a, var_b = var_b)
}

# b_centered のSE（lite近似; Cov(a,b)=0）を計算
se_b_centered <- function(fit, fisher_lite, delta = 0) {
  bm <- names(fit$a)
  va <- fisher_lite$var_a[bm]
  vb <- fisher_lite$var_b[bm]
  se <- sqrt(pmax(0, vb + (delta^2) * va))
  setNames(se, bm)
}

check_centering <- function(adj, obs_df,
                          t0_col = "t0_est", time_col = "obs_time") {
  tmp <- dplyr::left_join(
    obs_df[, c("subject", time_col)],
    adj$t0_df_centered[, c("subject", t0_col)],
    by = "subject"
  )
  cat("[lite checks]\n")
  cat(" shift_est =", adj$shift_est, "\n")
  cat(" mean(obs_time)        =", mean(obs_df[[time_col]], na.rm = TRUE), "\n")
  cat(" mean(t0_est_centered) =", mean(tmp[[t0_col]], na.rm = TRUE), "\n")
  cat(" mean(centered disease_time est) =",
      mean(tmp[[time_col]] + tmp[[t0_col]], na.rm = TRUE), "\n") # ← ≈ 0 が期待値
}

