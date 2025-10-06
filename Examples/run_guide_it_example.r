# ======================================================
# Linear SReFT pipeline for GUIDE-IT dataset
# ======================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(missMDA)
  library(tidyr)
})

# ---- 自作関数の読み込み ----
source("R/utils_paths.r")
source("R/synthetic_data.r")        # generate_example_data
source("R/core_linear_sreft_exact.r") # fit_sreft_exact
source("R/posthoc.r")              
source("R/deprecated.r")              

# ---- 出力ディレクトリ作成 ----
ensure_dirs()

# ---- 1. GUIDE-ITデータセットの読み込み ----
data_path <- "/Users/tamutomo/Library/CloudStorage/OneDrive-千葉大学/lab/SReFT/ROOT/data/GUIDE-IT/DataSet/data_GUIDE-IT_6bbab34cdf32cd98efd791520bac57351f018472.csv"

# データ読み込み
df_raw <- readr::read_csv(data_path, show_col_types = FALSE)

# 列名の確認
cat("Original columns:\n")
print(names(df_raw))

# ---- 2. データの前処理 ----
# sreft_ml_cppの設定に従って列名を変更
rename_dict <- list(
  "vTIME_y" = "TIME",
  "deidnum" = "ID",
  "HR" = "心拍数",
  "CREATVAL" = "クレアチニン値",
  "BPDIA" = "拡張期血圧",
  "BPSYS" = "収縮期血圧",
  "NYHA" = "NYHA分類",
  "CCr" = "クレアチニンクリアランス",
  "PULSE" = "脈圧",
  "LVEF" = "左心駆出率",
  "K" = "カリウム濃度",
  "Na" = "ナトリウム濃度",
  "RS" = "呼吸数",
  "LYMP" = "リンパ球",
  "HEMAT" = "ヘマトクリット値",
  "HEMO" = "ヘモグロビン",
  "WBC" = "白血球数",
  "TCHOL" = "全コレステロール",
  "URIC" = "尿酸値"
)

# 重複列名の確認と修正
cat("Checking for duplicate column names...\n")
duplicated_cols <- names(df_raw)[duplicated(names(df_raw))]
if(length(duplicated_cols) > 0) {
  cat("Duplicate columns found:", duplicated_cols, "\n")
  # 重複列名に番号を付ける
  names(df_raw) <- make.unique(names(df_raw), sep = "_")
}

# 列名変更
for(old_name in names(rename_dict)) {
  if(old_name %in% names(df_raw)) {
    names(df_raw)[names(df_raw) == old_name] <- rename_dict[[old_name]]
  }
}

# 重複列名の再確認
cat("Checking for duplicate column names after renaming...\n")
duplicated_cols_after <- names(df_raw)[duplicated(names(df_raw))]
if(length(duplicated_cols_after) > 0) {
  cat("Duplicate columns after renaming:", duplicated_cols_after, "\n")
  names(df_raw) <- make.unique(names(df_raw), sep = "_")
}

# 必要な列のみを選択
required_cols <- c("ID", "TIME", "心拍数", "拡張期血圧", "NYHA分類", "NTproBNP_log", 
                   "脈圧", "adjusted_eGFR", "左心駆出率", "カリウム濃度", "ナトリウム濃度", 
                   "呼吸数", "リンパ球", "白血球数", "ヘマトクリット値", "ヘモグロビン")

# 存在する列のみを選択
available_cols <- intersect(required_cols, names(df_raw))
cat("Available columns after renaming:\n")
print(available_cols)

# 最終的な重複チェック
final_cols <- c("ID", "TIME", available_cols)
duplicated_final <- final_cols[duplicated(final_cols)]
if(length(duplicated_final) > 0) {
  cat("Final duplicate columns:", duplicated_final, "\n")
  # IDとTIMEは重複させない
  base_cols <- c("ID", "TIME")
  other_cols <- setdiff(final_cols, base_cols)
  other_cols_unique <- make.unique(other_cols, sep = "_")
  final_cols <- c(base_cols, other_cols_unique)
}

df <- df_raw[, final_cols]
cat("Final data frame columns:\n")
print(names(df))

# 欠測データの処理
df <- df %>%
  filter(!is.na(ID), !is.na(TIME))

# バイオマーカーの分散チェック
cat("Checking biomarker variance...\n")
biomarker_vars <- sapply(available_cols, function(col) {
  if(col %in% names(df)) {
    var(df[[col]], na.rm = TRUE)
  } else {
    NA
  }
})

low_var_biomarkers <- names(biomarker_vars)[biomarker_vars < 1e-10 | is.na(biomarker_vars)]

if(length(low_var_biomarkers) > 0) {
  cat("Low variance biomarkers removed:", low_var_biomarkers, "\n")
  available_cols <- setdiff(available_cols, low_var_biomarkers)
}

# 最終的なデータフレームの作成
df <- df[, c("ID", "TIME", available_cols)]
df <- df[complete.cases(df), ]

cat("Available biomarkers after preprocessing:\n")
print(available_cols[available_cols != "ID" & available_cols != "TIME"])

# ---- 3. データをLinear-SReFT形式に変換 ----
# バイオマーカーを縦長形式に変換
biomarkers <- available_cols[available_cols != "ID" & available_cols != "TIME"]

df_long <- df %>%
  pivot_longer(
    cols = all_of(biomarkers),
    names_to = "biomarker",
    values_to = "value"
  ) %>%
  rename(
    subject = ID,
    obs_time = TIME
  ) %>%
  filter(!is.na(value)) %>%
  arrange(subject, obs_time, biomarker)

# データの確認
cat("Data structure:\n")
cat("Number of subjects:", length(unique(df_long$subject)), "\n")
cat("Number of observations per subject:\n")
print(table(table(df_long$subject)))
cat("Biomarkers:", unique(df_long$biomarker), "\n")

# ---- 4. 差分化処理 ----
pp <- diff_and_save(df_long)

# ---- 5. 厳密フィット（PCA初期値＋非線形最小二乗）----
cat("Starting Linear-SReFT fitting...\n")

# PCA初期化をスキップして、ランダム初期値を使用
set.seed(123)
n_biomarkers <- length(unique(pp$diffed$biomarker))
init_ab <- list(
  a = rnorm(n_biomarkers, 0, 0.1),
  b = rnorm(n_biomarkers, 0, 0.1)
)
names(init_ab$a) <- unique(pp$diffed$biomarker)
names(init_ab$b) <- unique(pp$diffed$biomarker)

fit <- fit_linear_sreft(pp$diffed,
                       pp$subject_means,
                       weights="invvar",
                       init_ab = init_ab)

# ---- 6. 中心化処理 ----
adj <- center_fit_axis(fit, df_long)

# ---- 7. 結果の可視化 ----
cat("Creating plots...\n")

# VPCプロット（推定疾患時間でのバイオマーカー変化）
vpc_plot <- plot_vpc_estimated(adj, df_long, facet = TRUE)
ggsave("plots/vpc_estimated_guide_it.png", vpc_plot, width = 12, height = 8, dpi = 300)

# バイオマーカー vs 疾患時間プロット
biomarker_plot <- plot_biomarker_vs_diseasetime(df_long, fit$t0_df, t0_source = "estimated", facet = TRUE)
ggsave("plots/biomarker_vs_diseasetime_guide_it.png", biomarker_plot, width = 12, height = 8, dpi = 300)

# ---- 8. 結果の保存 ----
cat("Saving results...\n")

# 推定パラメータ
params_df <- data.frame(
  biomarker = names(fit$a),
  slope = as.numeric(fit$a),
  intercept = as.numeric(fit$b_cent),
  stringsAsFactors = FALSE
)

readr::write_csv(params_df, "results/estimated_parameters_guide_it.csv")

# 推定された疾患時間
readr::write_csv(adj$t0_df_centered, "results/estimated_disease_times_guide_it.csv")

# バイオマーカーの統計情報
biomarker_stats <- df_long %>%
  group_by(biomarker) %>%
  summarise(
    n_obs = n(),
    mean_value = mean(value, na.rm = TRUE),
    sd_value = sd(value, na.rm = TRUE),
    min_value = min(value, na.rm = TRUE),
    max_value = max(value, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(biomarker_stats, "results/biomarker_statistics_guide_it.csv")

# ---- 9. 結果の表示 ----
cat("\n=== Linear-SReFT Results for GUIDE-IT Dataset ===\n")
cat("Number of subjects:", length(unique(df_long$subject)), "\n")
cat("Number of biomarkers:", length(unique(df_long$biomarker)), "\n")
cat("Total observations:", nrow(df_long), "\n")

cat("\nEstimated parameters (slopes and intercepts):\n")
print(params_df)

cat("\nEstimated disease times (first 10 subjects):\n")
print(head(adj$t0_df_centered, 10))

cat("\nBiomarker statistics:\n")
print(biomarker_stats)

cat("\n=== Analysis completed successfully! ===\n")
cat("Results saved to:\n")
cat("- results/estimated_parameters_guide_it.csv\n")
cat("- results/estimated_disease_times_guide_it.csv\n")
cat("- results/biomarker_statistics_guide_it.csv\n")
cat("- plots/vpc_estimated_guide_it.png\n")
cat("- plots/biomarker_vs_diseasetime_guide_it.png\n")
