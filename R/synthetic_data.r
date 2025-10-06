# synthetic_data.R

suppressPackageStartupMessages({
  library(MASS)      # mvrnorm
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(rlang)
  library(readr)
})

center_disease_time <- function(df, a = NULL, b = NULL, method = c("sample","subject_weighted")) {
  method <- match.arg(method)
  if (method == "sample") {
    shift <- mean(df$disease_time, na.rm = TRUE)
  } else {
    # 被験者平均（参考）：各被験者の disease_time 平均を等重み平均
    shift <- df %>%
      dplyr::group_by(subject) %>%
      dplyr::summarise(mu = mean(disease_time, na.rm=TRUE), .groups="drop") %>%
      dplyr::summarise(s = mean(mu, na.rm=TRUE)) %>% dplyr::pull(s)
  }
  
  cat(sprintf("  mean of original disease time = %.6f\n", shift))
  cat(sprintf("  mean of original true_t0 = %.6f\n", mean(df$true_t0, na.rm=TRUE)))
  df2 <- df %>%
    dplyr::mutate(
      disease_time = disease_time - shift,
      true_t0      = true_t0 - shift  # obs_time - true_t0 = disease_time を維持
    )
  cat(sprintf("  mean of disease time = %.6f\n", mean(df2$disease_time, na.rm=TRUE)))
  cat(sprintf("  mean of true_t0 = %.6f\n", mean(df2$true_t0, na.rm=TRUE)))
  
  true_b_centered <- NULL
  if (!is.null(a) && !is.null(b)) {
    # b' = b + a * shift （BMごと）
    true_b_centered <- stats::setNames(b + a * shift, names(a))
  }
  
  list(df = df2, shift = shift, true_b_centered = true_b_centered)
}

generate_sreft_data <- function(
    n_subjects      = 100,
    obs_count_dist  = c("uniform","poisson"),  # 観測回数の分布
    obs_min         = 3,    # uniform用: 最小観測数
    obs_max         = 12,   # uniform用: 最大観測数
    lambda          = 6,    # poisson用: 期待観測数
    time_max        = 10,   # 観測時間の上限（0〜time_max）
    biomarkers      = c("BM1","BM2","BM3"),
    slopes          = c(-0.5,-1.0,-0.2),
    intercepts      = c(10, 15, 8),
    t0_range        = c(5, 40),
    cor_matrix      = diag(length(biomarkers)),
    std_devs        = rep(0.3, length(biomarkers)),
    # 欠測制御：
    miss_rate       = rep(0.20, length(biomarkers)),  # 各時点の独立欠測確率（BMごと）
    drop_bm_prob    = rep(0.05, length(biomarkers)),  # 被験者×BMで丸ごと欠測にする確率
    # 付帯：
    seed            = 123,
    zero_pad_width  = 0,      # 0なら"ID1", 2なら"ID01"
    ensure_min_rows = TRUE,   # 全欠測被験者を極力避ける（弱いガード）
    write_csv_path  = NULL,   # NULLで保存せず返すのみ
    center_to_zero  = FALSE   # ★ 引数名を変更（関数と衝突回避）
){
  # 必要パッケージ: dplyr, tidyr, tibble, purrr, MASS
  set.seed(seed)
  K <- length(biomarkers)
  stopifnot(length(slopes)==K, length(intercepts)==K,
            all(dim(cor_matrix)==K), length(std_devs)==K,
            length(miss_rate)==K, length(drop_bm_prob)==K)
  
  # 共分散
  Sigma <- diag(std_devs) %*% cor_matrix %*% diag(std_devs)
  colnames(Sigma) <- rownames(Sigma) <- biomarkers
  
  # IDフォーマット
  id_fmt <- if (zero_pad_width>0) paste0("ID%0", zero_pad_width, "d") else "ID%d"
  
  # 観測回数サンプラ
  obs_sampler <- match.arg(obs_count_dist)
  draw_n_obs <- function(){
    if (obs_sampler=="uniform"){
      max(1, sample(obs_min:obs_max, size=1))
    } else {
      max(1, rpois(1, lambda=lambda))
    }
  }
  
  # 1被験者
  gen_one <- function(i){
    subj  <- sprintf(id_fmt, i)
    n_i   <- draw_n_obs()
    times <- sort(stats::runif(n_i, 0, time_max))
    t0    <- stats::runif(1, t0_range[1], t0_range[2])
    dtime <- times + t0
    
    # 真値 (n_i x K)
    means_t <- t(vapply(dtime, function(tt) intercepts + slopes * tt, numeric(K)))
    
    # ノイズ (n_i x K) — n_i=1 のときのベクトル落ちを防ぐ
    noise <- MASS::mvrnorm(n = n_i, mu = rep(0, K), Sigma = Sigma)
    if (n_i == 1) noise <- matrix(noise, nrow = 1, ncol = K, byrow = FALSE,
                                  dimnames = list(NULL, biomarkers))
    vals  <- means_t + noise
    
    df_i <- tibble::tibble(
      subject      = subj,
      obs_time     = times,
      disease_time = dtime,
      true_t0      = t0
    ) |>
      dplyr::bind_cols(tibble::as_tibble(vals, .name_repair = ~biomarkers)) |>
      tidyr::pivot_longer(dplyr::all_of(biomarkers), names_to="biomarker", values_to="value")
    
    # 丸ごと欠測（被験者×BM）
    drop_mask <- stats::rbinom(K, size = 1, prob = drop_bm_prob) == 1
    if (any(drop_mask)) {
      df_i <- df_i |>
        dplyr::mutate(value = dplyr::if_else(biomarker %in% biomarkers[drop_mask],
                                             NA_real_, value))
    }
    
    # 時点欠測（BMごと独立）
    df_i <- df_i |>
      dplyr::group_by(biomarker) |>
      dplyr::mutate(value = dplyr::if_else(
        stats::rbinom(dplyr::n(), 1, miss_rate[match(biomarker, biomarkers)]) == 1,
        NA_real_, value)) |>
      dplyr::ungroup()
    
    # 全NA回避（弱いガード）
    if (ensure_min_rows && all(is.na(df_i$value))) {
      idx <- sample(seq_len(nrow(df_i)), 1)
      bm_idx <- match(df_i$biomarker[idx], biomarkers)
      time_idx <- ((idx - 1) %/% K) + 1  # pivot_longer後の行→元の時点インデックス
      df_i$value[idx] <- means_t[time_idx, bm_idx]
    }
    df_i
  }
  
  df <- purrr::map_dfr(seq_len(n_subjects), gen_one) |>
    dplyr::select(subject, obs_time, disease_time, true_t0, biomarker, value)
  
  # --- 疾患時間の平均を0に揃える（任意） ---
#  browser()
  if (isTRUE(center_to_zero)) {
    r <- center_disease_time(
      df,
      a = stats::setNames(slopes, biomarkers),
      b = stats::setNames(intercepts, biomarkers),
      method = "sample"
    )
    df <- r$df
    attr(df, "time_shift_applied") <- r$shift
    attr(df, "true_b_centered")    <- r$true_b_centered
  }
  
  if (!is.null(write_csv_path)) {
    readr::write_csv(df, write_csv_path)
  }
  df
}
