# R/deprecated.R : deprecated functions from posthoc.R
# ============================================================
# VPC 検証: t0 推定値 vs 真値 （疾患時間の平均を0補正した基準）
# ============================================================
# 推定t0の座標（disease time = obs_time + t0_est）を平均0に再中心化し、
# それに整合する b を同じ中心に合わせて返す。
center_fit_axis_deprecated <- function(fit, obs_df,
                            t0_col  = "t0_est",
                            time_col= "obs_time",
                            method  = c("sample"),
                            tol = 1e-8) {
  method <- match.arg(method)
  
  # --- 1) 推定側の中心（shift_est） ---
  tmp <- obs_df %>%
    dplyr::left_join(fit$t0_df %>% dplyr::select(subject, !!t0_col), by = "subject") %>%
    dplyr::mutate(disease_time_est_raw = .data[[time_col]] + .data[[t0_col]])
  shift_est <- mean(tmp$disease_time_est_raw, na.rm = TRUE)
  
  # --- 2) 推定 t0 を中心化 ---
  t0_df_centered <- fit$t0_df %>%
    dplyr::mutate(!!t0_col := .data[[t0_col]] - shift_est)
  
  # --- 3) true 側の取り扱い（中心化済みかどうかを判定） ---
  shift_true_attr <- attr(obs_df, "time_shift_applied")
  mean_true_raw   <- mean(obs_df[[time_col]] + obs_df[["true_t0"]], na.rm = TRUE)
  already_centered_true <- isTRUE(abs(mean_true_raw) < tol)
  
  # 比較用DF（同一軸：推定軸）を作る
  # - 既に中心化済みなら true_t0 はそのまま（追加シフトなし）
  # - 未中心化なら true_t0 を推定軸で中心化（-shift_est）
  true_t0_on_est_axis <- obs_df %>%
    dplyr::distinct(subject, true_t0) %>%
    dplyr::mutate(
      true_t0_on_est_axis =
        if (already_centered_true) true_t0 else (true_t0 - shift_est)
    )
  
  t0_compare_df <- dplyr::left_join(
    true_t0_on_est_axis,
    t0_df_centered %>% dplyr::select(subject, dplyr::all_of(t0_col)),
    by = "subject"
  ) %>%
    dplyr::rename(
      true_t0_centered = true_t0_on_est_axis,
      est_t0_centered  = !!t0_col
    )
  
  # --- 4) b の座標平行移動（推定軸基準） ---
  delta <- shift_est - fit$t0_shift
  b_cent_centered <- fit$b_cent + fit$a * delta
  
  # --- 5) 確認メッセージ ---
  cat("[center_fit_axis_deprecated: checks]\n")
  cat("  shift_est (mean(obs_time + t0_est)) =", shift_est, "\n")
  cat("  mean(obs_time + true_t0)            =", mean_true_raw,
      if (already_centered_true) " (≈ 0 ⇒ true は中心化済み)" else " (≠ 0 ⇒ true は未中心化)",
      "\n")
  if (!is.null(shift_true_attr)) {
    cat("  attr(obs_df,'time_shift_applied')    =", shift_true_attr, "\n")
  }
  cat("  mean(est_t0_centered)                =", mean(t0_compare_df$est_t0_centered, na.rm=TRUE), "\n")
  cat("  mean(true_t0_centered on est-axis)   =", mean(t0_compare_df$true_t0_centered, na.rm=TRUE), "\n")
  cat("  n_used (rows)                        =", sum(!is.na(tmp$disease_time_est_raw)), "\n")
  
  list(
    t0_df_centered      = t0_df_centered,
    t0_compare_df       = t0_compare_df,         # ← プロット/回帰は基本これを使う
    b_cent_centered     = b_cent_centered,
    shift_new           = shift_est,
    delta               = delta,
    meta = list(
      method = method,
      mean_true_raw = mean_true_raw,
      already_centered_true = already_centered_true,
      shift_true_attr = shift_true_attr
    )
  )
}

# ============================================================
# 散布図プロット: t0_est vs t0_true （どちらも補正済み）
# ============================================================
plot_vpc_sreft_deprecated <- function(fit, adj, obs_df,
                           facet = TRUE,
                           alpha = 0.3, size = 1.2) {
  
  # --- 1) 推定座標を再中心化 ---
#  adj <- center_fit_axis_deprecated(fit, obs_df)
  
  # --- 2) 観測データに中心化後の t0 を join ---
  vpc_df <- obs_df %>%
    dplyr::left_join(
      adj$t0_df_centered %>% dplyr::select(subject, t0_est),
      by = "subject"
    ) %>%
    dplyr::mutate(disease_time_est = obs_time + t0_est)
  
  # --- 3) 平均確認（≈0になるはず） ---
  cat("mean disease_time_est = ",
      mean(vpc_df$disease_time_est, na.rm = TRUE), "\n")
  
  # --- 4) プロット ---
  g <- ggplot2::ggplot(vpc_df,
                       ggplot2::aes(x = disease_time_est,
                                    y = value, color = biomarker)) +
    ggplot2::geom_point(alpha = alpha, size = size, na.rm = TRUE) +
    ggplot2::labs(x = "Disease time (estimated, centered)",
                  y = "Biomarker value", color = "Biomarker") +
    ggplot2::theme_bw()
  
  if (facet) g <- g + ggplot2::facet_wrap(~ biomarker, scales = "free_y")
  return(g)
}

plot_t0_true_vs_est_deprecated <- function(adj) {
  stopifnot(!is.null(adj$t0_compare_df))
  
  dfp <- adj$t0_compare_df %>% dplyr::filter(is.finite(true_t0_centered),
                                             is.finite(est_t0_centered))
  
  # 回帰（CI付き）
  fit_lm <- lm(est_t0_centered ~ true_t0_centered, data = dfp)
  summ   <- summary(fit_lm)
  
  # 45°線は平均を揃えた直線：y = x + (mean(est)-mean(true))
  mu_true <- mean(dfp$true_t0_centered, na.rm = TRUE)
  mu_est  <- mean(dfp$est_t0_centered , na.rm = TRUE)
  off     <- mu_est - mu_true
  
  p <- ggplot2::ggplot(dfp, ggplot2::aes(true_t0_centered, est_t0_centered)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.6) +
    ggplot2::geom_abline(intercept = off, slope = 1, linetype = "dashed", color = "red") +
    ggplot2::geom_smooth(method = "lm", se = TRUE, color = "black") +
    ggplot2::labs(
      title = sprintf("True vs Estimated t0 (centered by center_fit_axis)\nLM: est = %.3f + %.3f * true  (R^2=%.3f)",
                      coef(fit_lm)[1], coef(fit_lm)[2], summ$r.squared),
      x = "True t0 (centered, est-axis)", y = "Estimated t0 (centered, est-axis)"
    ) +
    ggplot2::theme_bw()
  
  list(plot = p, lm = fit_lm, r.squared = summ$r.squared)
}

plot_biomarker_vs_diseasetime <- function(
    obs_df,
    t0_df = NULL,
    t0_source = c("true","estimated"),
    alpha = 0.6, size = 1.7, facet = FALSE
){
  t0_source <- match.arg(t0_source)
  
  # 必須列
  need <- c("subject","obs_time","biomarker","value")
  miss <- setdiff(need, names(obs_df))
  if (length(miss)) stop("obs_df に必要な列がありません: ", paste(miss, collapse=", "))
  
  if (t0_source == "true") {
    # ① 既に中心化済みの disease_time があるならそれをそのまま使う
    if ("disease_time" %in% names(obs_df)) {
      df_plot <- obs_df %>% mutate(disease_time_plot = disease_time)
    } else {
      # 無い場合は shift 属性があれば使って中心化
      if (!"true_t0" %in% names(obs_df))
        stop("t0_source='true' ですが obs_df に true_t0 列がありません。")
      shift_true <- attr(obs_df, "time_shift_applied")
      if (!is.null(shift_true)) {
        df_plot <- obs_df %>%
          mutate(disease_time_plot = obs_time + (true_t0 - shift_true))
      } else {
        df_plot <- obs_df %>% mutate(disease_time_plot = obs_time + true_t0)
      }
    }
  } else {
    # ② 推定 t0 はここで再中心化してから描く
    if (is.null(t0_df) || !"subject" %in% names(t0_df) || !"t0_est" %in% names(t0_df))
      stop("t0_source='estimated' では t0_df に subject, t0_est が必要です。")
    
    tmp <- obs_df %>%
      dplyr::left_join(t0_df %>% dplyr::select(subject, t0_est), by="subject") %>%
      dplyr::mutate(disease_time_est = obs_time + t0_est)
    
    shift_est <- mean(tmp$disease_time_est, na.rm = TRUE)
    df_plot <- tmp %>% mutate(disease_time_plot = disease_time_est - shift_est)
  }
  
  ggplot2::ggplot(df_plot,
                  ggplot2::aes(x = disease_time_plot, y = value, color = biomarker)) +
    ggplot2::geom_point(alpha = alpha, size = size, na.rm = TRUE) +
    ggplot2::labs(x = "Disease time", y = "Biomarker value", color = "Biomarker") +
    ggplot2::theme_bw() +
    { if (facet) ggplot2::facet_wrap(~ biomarker, scales = "free_y") else ggplot2::theme() }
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
# Fisher情報行列（lite）

compute_fisher_info_deprecated <- function(fit, diffed_df, means_df,
                                weights = c("none","invvar","custom"),
                                custom_weights = NULL) {
  stopifnot(is.list(fit), !is.null(fit$par) || !is.null(fit$nls$par))
  # nls.lm のオブジェクトを取り出す（互換）
  fit_nls <- if (!is.null(fit$nls)) fit$nls else fit
  
  bm_levels <- sort(unique(as.character(diffed_df$biomarker)))
  M  <- length(bm_levels)
  ref_bm <- if (!is.null(fit$ref_bm)) fit$ref_bm else bm_levels[1]
  stopifnot(ref_bm %in% bm_levels)
  b_names_free <- setdiff(bm_levels, ref_bm)
  
  # 残差重み
  weights <- match.arg(weights)
  if (weights == "none") {
    w_vec <- setNames(rep(1, M), bm_levels)
  } else if (weights == "invvar") {
    w_df <- diffed_df %>%
      dplyr::group_by(biomarker) %>%
      dplyr::summarise(v = stats::var(dy, na.rm = TRUE), .groups="drop") %>%
      dplyr::mutate(w = ifelse(is.finite(v) & v > 0, 1/v, 1))
    w_vec <- setNames(w_df$w, as.character(w_df$biomarker))
    w_vec[setdiff(bm_levels, names(w_vec))] <- 1
  } else {
    stopifnot(!is.null(custom_weights),
              setequal(names(custom_weights), bm_levels))
    w_vec <- custom_weights[bm_levels]
  }
  
  # パラメータの並び：a_全M, b_free_(M-1)
  idx_a <- seq_len(M)
  idx_b <- M + seq_along(b_names_free)
  
  assemble_b <- function(b_free) {
    b <- setNames(numeric(M), bm_levels)
    if (length(b_free)) b[names(b_free)] <- b_free
    b[ref_bm] <- 0
    b
  }
  
  # 残差関数（★中心化しない：最適化時と同じゲージで評価）
  res_fun <- function(p) {
    a <- setNames(p[idx_a], bm_levels)
    b_free <- setNames(p[idx_b], b_names_free)
    b <- assemble_b(b_free)
    
    K_df <- compute_K_from_means(means_df, a, b)      # 未中心化
    z <- diffed_df %>%
      dplyr::left_join(K_df, by = "subject") %>%
      dplyr::mutate(x = dx + K,
                    y = dy + ybar)
    
    r <- a[z$biomarker] * z$x + b[z$biomarker] - z$y
    r <- sqrt(w_vec[z$biomarker]) * r
    r[is.na(r)] <- 0
    r
  }
  
  p_hat <- as.numeric(fit_nls$par)   # 長さ = 2M-1
  r_hat <- res_fun(p_hat)
  N <- length(r_hat); P <- length(p_hat)
  
  J <- numDeriv::jacobian(res_fun, p_hat)
  rss    <- sum(r_hat^2)
  sigma2 <- rss / max(1, (N - P))
  fisher <- t(J) %*% J
  covmat <- tryCatch(solve(fisher) * sigma2,
                     error = function(e) matrix(NA_real_, nrow=P, ncol=P))
  
  # 名前（a_M + b_(M-1)）
  nm <- c(paste0("a_", bm_levels), paste0("b_", b_names_free))
  se <- sqrt(diag(covmat))
  names(se) <- nm
  coef_vec <- setNames(p_hat, nm)
  
  list(
    fisher = fisher,
    cov    = covmat,
    se     = se,
    coef   = coef_vec,
    rss    = rss,
    dof    = N - P,
    ref_bm = ref_bm
  )
}


