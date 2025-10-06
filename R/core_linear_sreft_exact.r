# ======================================================
# Linear SReFT 厳密実装版 Version 1.01 Oct 5/2025
# ======================================================
# 必須: center_and_save() で Δx, Δy を含む CSV を作成
# 依存: dplyr, minpack.lm
# ======================================================

compute_K_from_means <- function(means_df, a, b) {
  den <- sum(a^2, na.rm = TRUE)
  stopifnot(den > 0)
  means_df %>%
    dplyr::mutate(term = a[biomarker] * (ybar - b[biomarker])) %>%
    dplyr::group_by(subject) %>%
    dplyr::summarise(K = sum(term, na.rm = TRUE) / den, .groups = "drop")
}

# ---------------------------------------------
# init_ab_pca : PCA で a,b の初期値を作る（means_df 専用）
# 必須列: subject, biomarker, ybar
# ncp: 整数 1 個 or "auto"
# ---------------------------------------------
init_ab_pca <- function(means_df, ncp = "auto") {
  stopifnot(is.data.frame(means_df))
  need <- c("subject","biomarker","ybar")
  if (!all(need %in% names(means_df))) {
    stop("init_ab_pca: means_df must have columns: subject, biomarker, ybar")
  }
  
  # subject×BM の ȳ 行列
  subj_mat <- means_df %>%
    tidyr::pivot_wider(names_from = biomarker, values_from = ybar) %>%
    tibble::column_to_rownames("subject") %>%
    as.matrix()
  
  # --- ncp を安全に単一整数へ ---
  if (is.character(ncp) && length(ncp) == 1 && tolower(ncp) == "auto") {
    suppressPackageStartupMessages(library(missMDA))
    est <- try(missMDA::estim_ncpPCA(subj_mat, scale = TRUE), silent = TRUE)
    ncp <- if (!inherits(est, "try-error") && length(est$ncp)>=1 && is.finite(est$ncp[1])) est$ncp[1] else 1L
  }
  ncp <- as.integer(ncp[1])
  nr <- nrow(subj_mat); nc <- ncol(subj_mat)
  ub <- suppressWarnings(min(nr - 2L, nc - 1L)); if (!is.finite(ub)) ub <- 0L
  ncp <- max(0L, min(ncp, ub))
  
  # --- 欠測補完（失敗/ゼロなら列平均でフォールバック） ---
  ok <- FALSE; subj_mat_filled <- NULL
  if (ncp >= 1L) {
    suppressPackageStartupMessages(library(missMDA))
    imp <- try(missMDA::imputePCA(subj_mat, ncp = ncp), silent = TRUE)
    if (!inherits(imp, "try-error")) {
      subj_mat_filled <- if (is.matrix(imp)) imp else imp$completeObs
      ok <- is.matrix(subj_mat_filled)
    }
  }
  if (!ok) {
    cm <- matrix(rep(colMeans(subj_mat, na.rm = TRUE), each = nr), nrow = nr)
    subj_mat_filled <- ifelse(is.na(subj_mat), cm, subj_mat)
  }
  
  # --- PCA で a,b 初期値 ---
  pca <- stats::prcomp(subj_mat_filled, scale. = TRUE, center = TRUE)
  a_init <- pca$rotation[, 1]
  if (mean(a_init, na.rm = TRUE) > 0) a_init <- -a_init  # 符号合わせ
  b_init <- colMeans(subj_mat_filled, na.rm = TRUE)
  
  list(a = a_init, b = b_init)
}

# ======================================================
# fit_sreft_exact : 線形SReFT（厳密版）
#   - a を差分式＋最小二乗で推定
#   - b は最適化中にプロファイル化せず、最終で「被験者平均」から閉形式で再推定
#   - K は b に依存するので、b 更新後に K・shift を 1 回だけ再計算（自己整合）
#   - 残差の二乗和は weights により加重（"invvar" は BM 逆分散）
# 必要な列:
#   diffed_df : subject, biomarker, dx, dy, ybar
#   means_df  : subject, biomarker, mean_time, ybar, n_obs_total
# 依存関数 : init_ab_pca(), compute_K_from_means()
# ======================================================
fit_linear_sreft <- function(diffed_df, means_df,
                            init_ab = NULL, maxiter = 200,
                            weights = c("none","invvar","custom"),
                            custom_weights = NULL,
                            ref_bm = NULL,           # ★ 追加：基準BM（NULLなら最初のBM）
                            ncp_init = "auto") {     # ★ PCA初期値のncp
  
  weights <- match.arg(weights)
  bm_levels <- sort(unique(as.character(diffed_df$biomarker)))
  M <- length(bm_levels)
  if (is.null(ref_bm)) ref_bm <- bm_levels[1]
  stopifnot(ref_bm %in% bm_levels)
  
  # --- 残差重み（∑ w r^2 を最小化） ---
  if (weights == "none") {
    w_vec <- setNames(rep(1, M), bm_levels)
  } else if (weights == "invvar") {
    w_df <- diffed_df |>
      dplyr::group_by(biomarker) |>
      dplyr::summarise(v = stats::var(dy, na.rm=TRUE), .groups="drop") |>
      dplyr::mutate(w = ifelse(is.finite(v) & v>0, 1/v, 1))
    w_vec <- setNames(w_df$w, as.character(w_df$biomarker))
    w_vec[setdiff(bm_levels, names(w_vec))] <- 1
  } else {
    stopifnot(!is.null(custom_weights),
              setequal(names(custom_weights), bm_levels))
    w_vec <- custom_weights[bm_levels]
  }
  
  # --- 初期値（PCAを ȳ から。b は ref を 0 にゲージ固定） ---
  if (is.null(init_ab)) {
    init <- init_ab_pca(means_df, ncp = ncp_init)  # ← means_df 専用に直してあります
    a0 <- init$a[bm_levels]
    b0 <- init$b[bm_levels]
  } else {
    a0 <- init_ab$a[bm_levels]; b0 <- init_ab$b[bm_levels]
  }
  # ゲージ固定：b0_ref = 0 に
  b0 <- b0 - b0[ref_bm]
  
  # パラメータ：a は全部、b は ref を除く M-1 を最適化
  idx_a <- seq_len(M)
  b_names_free <- setdiff(bm_levels, ref_bm)
  idx_b <- M + seq_along(b_names_free)
  p0 <- c(as.numeric(a0),
          as.numeric(b0[b_names_free]))
  
  # b_free → b（full, b_ref=0）に復元
  assemble_b <- function(b_free) {
    b <- setNames(numeric(M), bm_levels)
    b[names(b_free)] <- b_free
    b[ref_bm] <- 0
    b
  }
  
  # --- 残差関数（★中心化なし★） ---
  res_fun <- function(p) {
    a <- setNames(p[idx_a], bm_levels)
    b_free <- setNames(p[idx_b], b_names_free)
    b <- assemble_b(b_free)
    
    K_df <- compute_K_from_means(means_df, a, b)   # subject, K（未中心化）
    z <- diffed_df |>
      dplyr::left_join(K_df, by="subject") |>
      dplyr::mutate(x = dx + K,
                    y = dy + ybar)
    r <- a[z$biomarker] * z$x + b[z$biomarker] - z$y
    r <- sqrt(w_vec[z$biomarker]) * r
    r[is.na(r)] <- 0
    r
  }
  
  fit <- minpack.lm::nls.lm(par = p0, fn = res_fun,
                            control = list(maxiter = maxiter))
  
  p_hat <- as.numeric(fit$par)
  a_hat <- setNames(p_hat[idx_a], bm_levels)
  b_free_hat <- setNames(p_hat[idx_b], b_names_free)
  b_hat <- assemble_b(b_free_hat)  # ★未中心化b（ゲージ：b_ref=0）
  
  # --- 中心化は「最適化後に一回だけ」 ---
  K_hat <- compute_K_from_means(means_df, a_hat, b_hat)  # 未中心化
  base  <- means_df |>
    dplyr::left_join(K_hat, by="subject")
  shift_hat <- stats::weighted.mean(base$mean_time + base$K,
                                    w = base$n_obs_total, na.rm=TRUE)
  
  K_hat$K <- K_hat$K - shift_hat
  b_cent <- b_hat + a_hat * shift_hat   # ★中心化後の切片
  
  t0_df <- means_df |>
    dplyr::distinct(subject, mean_time) |>
    dplyr::left_join(K_hat, by="subject") |>
    dplyr::mutate(t0_est = K - mean_time)
  
  list(
    a        = a_hat,
    b        = b_hat,        # ゲージ付き（b_ref=0）の未中心化b
    b_cent   = b_cent,       # ★中心化後のb（理論の座標系）
    K_df     = K_hat,        # 中心化後K（平均疾患時間=0）
    t0_df    = t0_df,        # 中心化後t0
    nls      = fit,
    t0_shift = shift_hat,
    ref_bm   = ref_bm
  )
}

# ======================================================
# 差分化: 被験者ごとの平均値を基準に Δx, Δy を計算
# - Δx_ij = t_ij - μ_t,j
# - Δy_ijk = y_ijk - ȳ_{j,k}
# ======================================================

diff_and_save <- function(df,
                          diffed_path = file.path("results","diffed_long.csv"),
                          means_path  = file.path("results","subject_means.csv")) {
  if (!dir.exists("results")) dir.create("results", recursive=TRUE)
  
  mean_time_df <- df %>%
    dplyr::group_by(subject) %>%
    dplyr::summarise(mean_time = mean(obs_time, na.rm=TRUE), .groups="drop")
  
  ybar_df <- df %>%
    dplyr::group_by(subject, biomarker) %>%
    dplyr::summarise(ybar = mean(value, na.rm=TRUE), .groups="drop")
  
  diffed <- df %>%
    dplyr::left_join(mean_time_df, by="subject") %>%
    dplyr::mutate(dx = obs_time - mean_time) %>%
    dplyr::left_join(ybar_df, by=c("subject","biomarker")) %>%
    dplyr::mutate(dy = value - ybar)
  
  readr::write_csv(diffed, diffed_path)
  
  subj_total <- df %>%
    dplyr::group_by(subject) %>%
    dplyr::summarise(n_obs_total = dplyr::n(), .groups="drop")
  
  subject_means <- df %>%
    dplyr::group_by(subject, biomarker) %>%
    dplyr::summarise(
      mean_time = mean(obs_time, na.rm=TRUE),
      ybar      = mean(value, na.rm=TRUE),
      .groups   = "drop"
    ) %>%
    dplyr::left_join(subj_total, by="subject")
  
  readr::write_csv(subject_means, means_path)
  
  invisible(list(diffed=diffed, subject_means=subject_means))
 }

 load_diffed <- function(diffed_path="results/diffed_long.csv",
                        means_path ="results/subject_means.csv") {
  list(diffed      = readr::read_csv(diffed_path, show_col_types=FALSE),
       subject_means = readr::read_csv(means_path, show_col_types=FALSE))
}

 # Backward-compatible alias
 fit_sreft_exact <- fit_linear_sreft
 