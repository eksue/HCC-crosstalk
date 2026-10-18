# =============================================================================
# TCGA-LIHC：21个多Hallmark差异基因的Ridge-Cox、KM与oncoPredict分析
# =============================================================================
# 分析链：
#   1. 输入固定为新版热图筛出的21个基因；
#   2. 21个基因全部进入Ridge-Cox模型（alpha = 0），不进行特征删除；
#   3. 使用全队列风险评分中位数划分高低风险组；
#   4. 通过Kaplan-Meier、Cox模型和比例风险诊断描述OS差异；
#   5. 使用同一高低风险分组比较oncoPredict计算药物反应。
#
# 统计边界：
#   - 模型拟合、lambda选择、风险分组和结局评估使用同一TCGA队列，
#     因此属于模型构建队列中的关联分析，不是独立验证；
#   - Ridge的L2惩罚保留全部21个基因，但不表示每个基因均具有独立预后意义；
#   - 中位数截点不使用生存结局搜索，避免最优截点偏倚；
#   - 药敏采用双侧Wilcoxon检验和Cliff's delta，BH-FDR在全部药物中校正；
#   - oncoPredict结果为计算预测，不等于真实患者治疗反应。
# =============================================================================

options(stringsAsFactors = FALSE, timeout = 600)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(survival)
  library(glmnet)
  library(survminer)
  library(gridExtra)
  library(effsize)
  library(ragg)
})

# ------------------------------- 1. 路径 ------------------------------------
project_dir <- "D:/codexworkplace/P02_HCC_link"
upstream_dir <- file.path(project_dir, "output", "2.9_selected9_90gene_DEG")
output_dir <- file.path(project_dir, "output", "2.11_DEG21_multihallmark_prognostic_drug")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
qa_dir <- file.path(output_dir, "qa")
ascii_temp_dir <- "D:/codexworkplace/tmp_deg21_ridgecox"

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ascii_temp_dir, recursive = TRUE, showWarnings = FALSE)

gene_file <- file.path(upstream_dir, "tables", "11_All90_DEG_multihallmark_selected_genes.csv")
expr_file <- file.path(upstream_dir, "tables", "12_All90_DEG_multihallmark_log2TPMplus1_matrix.csv")
manifest_file <- file.path(upstream_dir, "tables", "02_TCGA_sample_manifest.csv")
survival_file <- file.path(project_dir, "data", "runtime_ascii", "TCGA-LIHC.survival.tsv")
drug_file <- file.path(project_dir, "data", "TCGADrugPredictions.csv")

required_files <- c(gene_file, expr_file, manifest_file, survival_file, drug_file)
if (any(!file.exists(required_files))) {
  stop("缺少必要输入文件：", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

# ------------------------------ 2. 固定参数 ----------------------------------
set.seed(20261016)
cv_folds <- 10L
risk_colors <- c("Low risk" = "#4C9BB0", "High risk" = "#D76B5F")
direction_colors <- c(
  "Greater predicted sensitivity in high risk" = "#3D7EA6",
  "Greater predicted resistance in high risk" = "#B23A48"
)

theme_pub <- theme_classic(base_size = 8, base_family = "sans") +
  theme(
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    plot.title = element_text(size = 9, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 7.2, colour = "#444444"),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7, colour = "black"),
    legend.title = element_text(size = 7.2),
    legend.text = element_text(size = 7),
    panel.grid = element_blank()
  )

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(p < 0.001, format(p, scientific = TRUE, digits = 2), sprintf("%.3f", p))
  )
}

cliff_summary <- function(high_values, low_values) {
  high_values <- high_values[is.finite(high_values)]
  low_values <- low_values[is.finite(low_values)]
  if (length(high_values) < 2L || length(low_values) < 2L) {
    return(c(delta = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  ans <- suppressWarnings(
    effsize::cliff.delta(high_values, low_values, conf.level = 0.95)
  )
  c(
    delta = unname(ans$estimate),
    lower = unname(ans$conf.int[1]),
    upper = unname(ans$conf.int[2])
  )
}

save_gg <- function(plot_object, stem, width_mm, height_mm, qa_name) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  grDevices::cairo_pdf(
    filename = paste0(stem, ".pdf"),
    width = width_in,
    height = height_in,
    family = "Helvetica"
  )
  print(plot_object)
  grDevices::dev.off()

  grDevices::tiff(
    filename = paste0(stem, ".tiff"),
    width = width_in,
    height = height_in,
    units = "in",
    res = 600,
    compression = "lzw",
    type = "cairo"
  )
  print(plot_object)
  grDevices::dev.off()

  # PNG仅用于本地视觉QA。
  preview_temp <- file.path(ascii_temp_dir, paste0(qa_name, ".png"))
  preview_final <- file.path(qa_dir, paste0(qa_name, ".png"))
  ragg::agg_png(
    preview_temp,
    width = width_in,
    height = height_in,
    units = "in",
    res = 220
  )
  print(plot_object)
  grDevices::dev.off()
  if (!file.copy(preview_temp, preview_final, overwrite = TRUE)) {
    stop("复制视觉QA预览失败：", qa_name)
  }
}

save_km <- function(ggsurv_object, stem, width_mm, height_mm, qa_name) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  combined_grob <- gridExtra::arrangeGrob(
    ggsurv_object$plot,
    ggsurv_object$table,
    ncol = 1,
    heights = c(0.76, 0.24)
  )

  grDevices::cairo_pdf(
    filename = paste0(stem, ".pdf"),
    width = width_in,
    height = height_in,
    family = "Helvetica"
  )
  grid::grid.draw(combined_grob)
  grDevices::dev.off()

  grDevices::tiff(
    filename = paste0(stem, ".tiff"),
    width = width_in,
    height = height_in,
    units = "in",
    res = 600,
    compression = "lzw",
    type = "cairo"
  )
  grid::grid.draw(combined_grob)
  grDevices::dev.off()

  preview_temp <- file.path(ascii_temp_dir, paste0(qa_name, ".png"))
  preview_final <- file.path(qa_dir, paste0(qa_name, ".png"))
  ragg::agg_png(
    preview_temp,
    width = width_in,
    height = height_in,
    units = "in",
    res = 220
  )
  grid::grid.draw(combined_grob)
  grDevices::dev.off()
  if (!file.copy(preview_temp, preview_final, overwrite = TRUE)) {
    stop("复制KM视觉QA预览失败。")
  }
}

# -------------------------- 3. 21基因与生存队列 -----------------------------
selected_gene_table <- read.csv(gene_file, check.names = FALSE, stringsAsFactors = FALSE)
required_gene_columns <- c(
  "Gene", "MeetsDEThreshold", "MeetsMultiHallmarkThreshold", "SelectedForFigure"
)
if (!all(required_gene_columns %in% colnames(selected_gene_table))) {
  stop("21基因筛选表缺少必要字段。")
}

candidate_genes <- selected_gene_table %>%
  filter(SelectedForFigure) %>%
  pull(Gene) %>%
  unique()
if (length(candidate_genes) != 21L) {
  stop("预期21个多Hallmark差异基因，实际为", length(candidate_genes), "个。")
}

write.csv(
  selected_gene_table %>% filter(Gene %in% candidate_genes),
  file.path(table_dir, "01_Ridge21_input_genes.csv"),
  row.names = FALSE
)

manifest <- read.csv(manifest_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  filter(Group == "Tumor") %>%
  mutate(SampleShort = substr(Sample, 1, 16))
if (nrow(manifest) != 371L || anyDuplicated(manifest$Patient)) {
  stop("肿瘤样本清单应包含371位唯一患者。")
}

expr_wide <- read.csv(expr_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(expr_wide) <- expr_wide$Gene
expr_wide$Gene <- NULL
missing_genes <- setdiff(candidate_genes, rownames(expr_wide))
missing_samples <- setdiff(manifest$Sample, colnames(expr_wide))
if (length(missing_genes) > 0L || length(missing_samples) > 0L) {
  stop("21基因表达矩阵与候选基因或样本不完全匹配。")
}
expr21 <- as.matrix(expr_wide[candidate_genes, manifest$Sample, drop = FALSE])
storage.mode(expr21) <- "double"

surv_raw <- read.delim(survival_file, check.names = FALSE, stringsAsFactors = FALSE)
surv_consistency <- surv_raw %>%
  group_by(.data[["_PATIENT"]]) %>%
  summarise(
    n_time = n_distinct(OS.time),
    n_event = n_distinct(OS),
    .groups = "drop"
  )
if (any(surv_consistency$n_time > 1L | surv_consistency$n_event > 1L)) {
  stop("同一患者存在不一致的生存记录。")
}

surv_patient <- surv_raw %>%
  transmute(
    Patient = .data[["_PATIENT"]],
    OS_time = as.numeric(OS.time),
    OS = as.integer(OS)
  ) %>%
  distinct(Patient, .keep_all = TRUE) %>%
  filter(is.finite(OS_time), OS_time > 0, OS %in% c(0L, 1L))

analysis_meta <- manifest %>%
  select(Sample, SampleShort, Patient) %>%
  inner_join(surv_patient, by = "Patient")
if (nrow(analysis_meta) < 350L) {
  stop("可用生存队列异常偏小：", nrow(analysis_meta))
}

x_all <- t(expr21[, analysis_meta$Sample, drop = FALSE])
stopifnot(identical(rownames(x_all), analysis_meta$Sample))
y_all <- Surv(analysis_meta$OS_time, analysis_meta$OS)

# ------------------------- 4. 全队列Ridge-Cox -------------------------------
# OS事件与删失样本分别轮转分配折号，使10折中的事件比例尽量接近。
foldid <- integer(nrow(analysis_meta))
for (event_value in sort(unique(analysis_meta$OS))) {
  idx <- which(analysis_meta$OS == event_value)
  foldid[idx] <- sample(rep(seq_len(cv_folds), length.out = length(idx)))
}

cvfit <- cv.glmnet(
  x = x_all,
  y = y_all,
  family = "cox",
  alpha = 0,
  nfolds = cv_folds,
  foldid = foldid,
  standardize = TRUE,
  type.measure = "deviance",
  cox.ties = "efron"
)

chosen_lambda <- cvfit$lambda.min
coef_mat <- as.matrix(coef(cvfit, s = chosen_lambda))
coef_vec <- coef_mat[, 1]
coef_vec <- coef_vec[candidate_genes]
if (length(coef_vec) != 21L || any(!is.finite(coef_vec))) {
  stop("Ridge-Cox未返回完整的21基因系数。")
}

risk_raw <- as.numeric(
  predict(cvfit, newx = x_all, s = chosen_lambda, type = "link")
)
risk_cutoff <- median(risk_raw)
risk_sd <- sd(risk_raw)
if (!is.finite(risk_sd) || risk_sd <= 0) stop("风险评分标准差无效。")

analysis_meta <- analysis_meta %>%
  mutate(
    RiskScore = risk_raw,
    RiskScoreZ = as.numeric(scale(RiskScore)),
    RiskGroup = factor(
      ifelse(RiskScore > risk_cutoff, "High risk", "Low risk"),
      levels = c("Low risk", "High risk")
    )
  )

coef_table <- tibble(
  Gene = candidate_genes,
  Coefficient = as.numeric(coef_vec),
  AbsoluteCoefficient = abs(Coefficient),
  Direction = ifelse(
    Coefficient > 0,
    "Higher expression increases score",
    "Higher expression decreases score"
  )
) %>%
  arrange(desc(AbsoluteCoefficient))

write.csv(coef_table, file.path(table_dir, "02_Ridge21_all_gene_coefficients.csv"), row.names = FALSE)
write.csv(analysis_meta, file.path(table_dir, "03_Ridge21_patient_scores.csv"), row.names = FALSE)
writeLines(
  c(
    paste0("Candidate genes retained: ", paste(candidate_genes, collapse = ", ")),
    "Model: Ridge-Cox (alpha = 0)",
    "Lambda rule: lambda.min from 10-fold event-stratified cross-validation",
    paste0("Chosen lambda: ", signif(chosen_lambda, 10)),
    paste0("Full-cohort median cutoff: ", signif(risk_cutoff, 10)),
    paste0(
      "Risk score = ",
      paste(sprintf("(%+.10f x %s)", coef_vec, candidate_genes), collapse = " ")
    )
  ),
  con = file.path(table_dir, "04_Ridge21_risk_score_formula.txt"),
  useBytes = TRUE
)

# --------------------------- 5. OS关联与诊断 -------------------------------
fit_group <- coxph(Surv(OS_time, OS) ~ RiskGroup, data = analysis_meta, ties = "efron")
fit_cont <- coxph(Surv(OS_time, OS) ~ RiskScoreZ, data = analysis_meta, ties = "efron")
sum_group <- summary(fit_group)
sum_cont <- summary(fit_cont)

logrank <- survdiff(Surv(OS_time, OS) ~ RiskGroup, data = analysis_meta)
logrank_p <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1L)
ph_group <- cox.zph(fit_group)
ph_cont <- cox.zph(fit_cont)

survival_stats <- tibble(
  N = nrow(analysis_meta),
  Events = sum(analysis_meta$OS),
  LowRiskN = sum(analysis_meta$RiskGroup == "Low risk"),
  HighRiskN = sum(analysis_meta$RiskGroup == "High risk"),
  MedianCutoff = risk_cutoff,
  HighVsLow_HR = unname(sum_group$conf.int[1, "exp(coef)"]),
  HighVsLow_CI_low = unname(sum_group$conf.int[1, "lower .95"]),
  HighVsLow_CI_high = unname(sum_group$conf.int[1, "upper .95"]),
  HighVsLow_CoxP = unname(sum_group$coefficients[1, "Pr(>|z|)"]),
  LogRankP = logrank_p,
  ContinuousPerSD_HR = unname(sum_cont$conf.int[1, "exp(coef)"]),
  ContinuousPerSD_CI_low = unname(sum_cont$conf.int[1, "lower .95"]),
  ContinuousPerSD_CI_high = unname(sum_cont$conf.int[1, "upper .95"]),
  ContinuousPerSD_P = unname(sum_cont$coefficients[1, "Pr(>|z|)"]),
  Apparent_C_index = unname(sum_cont$concordance[1]),
  Apparent_C_index_SE = unname(sum_cont$concordance[2]),
  PH_group_P = unname(ph_group$table["RiskGroup", "p"]),
  PH_continuous_P = unname(ph_cont$table["RiskScoreZ", "p"])
)
write.csv(survival_stats, file.path(table_dir, "05_Ridge21_survival_statistics.csv"), row.names = FALSE)

# 如果比例风险假设不满足，使用预先规定的时间窗解释HR随时间的变化。
split_dat <- survSplit(
  Surv(OS_time, OS) ~ .,
  data = analysis_meta %>% mutate(HighRisk = as.integer(RiskGroup == "High risk")),
  cut = c(365, 1095),
  episode = "IntervalCode",
  id = "SplitID"
) %>%
  mutate(
    Interval = factor(
      IntervalCode,
      levels = 1:3,
      labels = c("0-1 year", "1-3 years", ">3 years")
    )
  )

time_varying_stats <- lapply(levels(split_dat$Interval), function(interval_label) {
  dat_i <- split_dat %>% filter(Interval == interval_label)
  fit_i <- coxph(Surv(tstart, OS_time, OS) ~ HighRisk, data = dat_i, ties = "efron")
  sum_i <- summary(fit_i)
  tibble(
    Interval = interval_label,
    RiskSetRows = nrow(dat_i),
    Events = sum(dat_i$OS),
    HR = unname(sum_i$conf.int[1, "exp(coef)"]),
    CI_low = unname(sum_i$conf.int[1, "lower .95"]),
    CI_high = unname(sum_i$conf.int[1, "upper .95"]),
    P = unname(sum_i$coefficients[1, "Pr(>|z|)"])
  )
}) %>%
  bind_rows()
write.csv(time_varying_stats, file.path(table_dir, "06_Ridge21_time_interval_HR.csv"), row.names = FALSE)

# ---------------------------- 6. oncoPredict -------------------------------
drug_raw <- read.csv(drug_file, check.names = FALSE, stringsAsFactors = FALSE)
if (colnames(drug_raw)[1] != "sample") colnames(drug_raw)[1] <- "sample"

drug_raw <- drug_raw %>%
  mutate(SampleShort = substr(sample, 1, 16)) %>%
  filter(substr(SampleShort, 14, 15) == "01")

drug_columns <- setdiff(colnames(drug_raw), c("sample", "SampleShort"))
drug_long <- drug_raw %>%
  select(SampleShort, all_of(drug_columns)) %>%
  pivot_longer(-SampleShort, names_to = "Drug", values_to = "PredictedResponse") %>%
  mutate(PredictedResponse = as.numeric(PredictedResponse)) %>%
  inner_join(
    analysis_meta %>% select(SampleShort, Patient, RiskGroup),
    by = "SampleShort"
  ) %>%
  filter(is.finite(PredictedResponse))

drug_stats <- drug_long %>%
  group_by(Drug) %>%
  group_modify(~ {
    high <- .x$PredictedResponse[.x$RiskGroup == "High risk"]
    low <- .x$PredictedResponse[.x$RiskGroup == "Low risk"]
    delta_ci <- cliff_summary(high, low)
    tibble(
      HighRiskN = sum(is.finite(high)),
      LowRiskN = sum(is.finite(low)),
      HighMedian = median(high, na.rm = TRUE),
      LowMedian = median(low, na.rm = TRUE),
      MedianDifference = HighMedian - LowMedian,
      CliffDelta = delta_ci["delta"],
      CliffCI_low = delta_ci["lower"],
      CliffCI_high = delta_ci["upper"],
      PValue = wilcox.test(high, low, exact = FALSE)$p.value
    )
  }) %>%
  ungroup() %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    Direction = case_when(
      FDR >= 0.05 ~ "Not significant after BH correction",
      CliffDelta < 0 ~ "Greater predicted sensitivity in high risk",
      CliffDelta > 0 ~ "Greater predicted resistance in high risk",
      TRUE ~ "No directional difference"
    )
  ) %>%
  arrange(FDR, desc(abs(CliffDelta)))

write.csv(drug_stats, file.path(table_dir, "07_Ridge21_all_drug_statistics.csv"), row.names = FALSE)

drug_display <- drug_stats %>%
  filter(FDR < 0.05, is.finite(CliffDelta), is.finite(CliffCI_low), is.finite(CliffCI_high)) %>%
  arrange(desc(abs(CliffDelta)), FDR, Drug) %>%
  slice_head(n = 50) %>%
  mutate(
    RankByAbsoluteEffect = row_number(),
    DisplayDrug = str_replace(Drug, "_([0-9]+)$", " [\\1]"),
    Direction = ifelse(
      CliffDelta < 0,
      "Greater predicted sensitivity in high risk",
      "Greater predicted resistance in high risk"
    ),
    DisplayDrug = factor(DisplayDrug, levels = rev(DisplayDrug))
  )

if (nrow(drug_display) == 0L) {
  stop("21基因风险组之间没有BH-FDR < 0.05的药物差异。")
}
write.csv(drug_display, file.path(table_dir, "08_Ridge21_top50_drug_display.csv"), row.names = FALSE)

# ------------------------------- 7. 绘图 -------------------------------------
p_coef <- ggplot(
  coef_table,
  aes(x = Coefficient, y = reorder(Gene, Coefficient), colour = Coefficient > 0)
) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "#7A7A7A") +
  geom_segment(
    aes(x = 0, xend = Coefficient, yend = reorder(Gene, Coefficient)),
    linewidth = 0.65
  ) +
  geom_point(size = 1.9) +
  scale_colour_manual(
    values = c(`TRUE` = "#B23A48", `FALSE` = "#3D7EA6"),
    guide = "none"
  ) +
  labs(
    x = "Ridge-Cox coefficient",
    y = NULL,
    title = "All 21 multi-Hallmark genes retained in the Ridge-Cox score",
    subtitle = paste0("Full TCGA-LIHC derivation cohort; lambda.min = ", signif(chosen_lambda, 3))
  ) +
  theme_pub

save_gg(
  p_coef,
  file.path(plot_dir, "01_Ridge21_all_gene_coefficients"),
  width_mm = 135,
  height_mm = 118,
  qa_name = "01_Ridge21_coefficients_preview"
)

fit_km <- survfit(Surv(OS_time, OS) ~ RiskGroup, data = analysis_meta)
p_text <- paste0("Log-rank P = ", format_p(logrank_p))
x_max <- max(analysis_meta$OS_time, na.rm = TRUE)

km <- ggsurvplot(
  fit_km,
  data = analysis_meta,
  risk.table = TRUE,
  risk.table.height = 0.24,
  conf.int = FALSE,
  censor = TRUE,
  censor.shape = 3,
  censor.size = 1.5,
  pval = p_text,
  pval.size = 3,
  pval.coord = c(x_max * 0.05, 0.20),
  palette = unname(risk_colors),
  xlab = "Overall survival (days)",
  ylab = "Overall survival probability",
  legend.title = NULL,
  legend.labs = c("Low risk", "High risk"),
  break.time.by = 500,
  xlim = c(0, x_max),
  ggtheme = theme_pub + theme(legend.position = c(0.78, 0.84)),
  tables.theme = theme_cleantable(base_size = 7.2)
)

km$plot <- km$plot +
  labs(
    title = "Overall survival by the 21-gene Ridge-Cox risk score",
    subtitle = paste0(
      "Full TCGA-LIHC derivation cohort; median cutoff; n = ", nrow(analysis_meta),
      ", events = ", sum(analysis_meta$OS)
    )
  ) +
  theme(legend.title = element_blank())
km$table <- km$table +
  scale_y_discrete(labels = c("High risk", "Low risk")) +
  theme(axis.title.y = element_blank())

save_km(
  km,
  file.path(plot_dir, "02_Ridge21_fullcohort_KM"),
  width_mm = 135,
  height_mm = 112,
  qa_name = "02_Ridge21_KM_preview"
)

p_drug <- ggplot(
  drug_display,
  aes(x = CliffDelta, y = DisplayDrug, colour = Direction)
) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = 2, colour = "#777777") +
  geom_errorbar(
    aes(xmin = CliffCI_low, xmax = CliffCI_high),
    orientation = "y",
    width = 0.12,
    linewidth = 0.42
  ) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = direction_colors) +
  labs(
    x = "Cliff's delta (high risk - low risk)",
    y = NULL,
    colour = NULL,
    title = "Predicted drug-response differences defined by the 21-gene risk state",
    subtitle = paste0(
      "Top ", nrow(drug_display),
      " absolute effects among BH-FDR < 0.05 drugs; lower response denotes greater predicted sensitivity"
    )
  ) +
  theme_pub +
  theme(legend.position = "bottom")

save_gg(
  p_drug,
  file.path(plot_dir, "03_Ridge21_oncoPredict_top50_drug_response"),
  width_mm = 183,
  height_mm = 230,
  qa_name = "03_Ridge21_drug_top50_preview"
)

# -------------------------- 8. 图注、结果与审计 -----------------------------
km_legend <- paste0(
  "Overall survival stratified by the 21-gene multi-Hallmark risk score. A Ridge-penalized ",
  "Cox model was fitted using all 21 genes in ", nrow(analysis_meta),
  " TCGA-LIHC primary tumors with available overall-survival data (",
  sum(analysis_meta$OS), " events). Patients were divided using the cohort median score into ",
  sum(analysis_meta$RiskGroup == "High risk"), " high-risk and ",
  sum(analysis_meta$RiskGroup == "Low risk"), " low-risk patients. Curves were compared by ",
  "a two-sided log-rank test. The high-versus-low Cox hazard ratio was ",
  sprintf("%.2f", survival_stats$HighVsLow_HR), " (95% CI ",
  sprintf("%.2f", survival_stats$HighVsLow_CI_low), "-",
  sprintf("%.2f", survival_stats$HighVsLow_CI_high), "); log-rank P = ",
  format_p(survival_stats$LogRankP), ". The proportional-hazards assumption was not satisfied ",
  "for the binary risk group (Schoenfeld-residual test P = ",
  format_p(survival_stats$PH_group_P), "); the overall hazard ratio is therefore interpreted ",
  "as an average association over follow-up. Plus symbols indicate censoring, and the number at ",
  "risk is shown below. This same-cohort analysis represents model derivation rather than ",
  "independent validation."
)
writeLines(km_legend, file.path(output_dir, "Figure_Ridge21_KM_legend.txt"), useBytes = TRUE)

drug_legend <- paste0(
  "Predicted drug-response differences associated with the 21-gene risk state. The ",
  nrow(drug_display), " compounds with the largest absolute Cliff's delta among drugs ",
  "passing BH-FDR < 0.05 are shown. Cliff's delta was calculated as high risk minus low ",
  "risk; negative values indicate lower predicted response values and therefore greater ",
  "predicted sensitivity in the high-risk group, whereas positive values indicate greater ",
  "predicted resistance. Points denote Cliff's delta and horizontal bars show 95% confidence ",
  "intervals. Predictions are computational and should not be interpreted as observed clinical responses."
)
writeLines(drug_legend, file.path(output_dir, "Figure_Ridge21_drug_legend.txt"), useBytes = TRUE)

n_drug_sig <- sum(drug_stats$FDR < 0.05, na.rm = TRUE)
n_sensitivity <- sum(drug_stats$FDR < 0.05 & drug_stats$CliffDelta < 0, na.rm = TRUE)
n_resistance <- sum(drug_stats$FDR < 0.05 & drug_stats$CliffDelta > 0, na.rm = TRUE)

results_text <- c(
  "# 21-gene Ridge-Cox, survival and drug-response analysis",
  "",
  paste0("- Input genes: ", length(candidate_genes), " multi-Hallmark differentially expressed genes; all were retained in Ridge-Cox."),
  paste0("- Cohort: ", nrow(analysis_meta), " TCGA-LIHC tumors; ", sum(analysis_meta$OS), " OS events."),
  paste0("- Median risk cutoff: ", signif(risk_cutoff, 6), "; low/high groups: ",
         sum(analysis_meta$RiskGroup == "Low risk"), "/",
         sum(analysis_meta$RiskGroup == "High risk"), "."),
  paste0("- High versus low risk HR: ", sprintf("%.3f", survival_stats$HighVsLow_HR),
         " (95% CI ", sprintf("%.3f", survival_stats$HighVsLow_CI_low), "-",
         sprintf("%.3f", survival_stats$HighVsLow_CI_high), "); log-rank P = ",
         format_p(survival_stats$LogRankP), "."),
  paste0("- Continuous score per SD HR: ", sprintf("%.3f", survival_stats$ContinuousPerSD_HR),
         " (95% CI ", sprintf("%.3f", survival_stats$ContinuousPerSD_CI_low), "-",
         sprintf("%.3f", survival_stats$ContinuousPerSD_CI_high), "); P = ",
         format_p(survival_stats$ContinuousPerSD_P), "."),
  paste0("- Apparent C-index: ", sprintf("%.3f", survival_stats$Apparent_C_index), "."),
  paste0("- Proportional-hazards diagnostic P: group = ", format_p(survival_stats$PH_group_P),
         "; continuous score = ", format_p(survival_stats$PH_continuous_P), "."),
  paste0("- Interval-specific high-versus-low HRs: 0-1 year ",
         sprintf("%.3f", time_varying_stats$HR[time_varying_stats$Interval == "0-1 year"]),
         "; 1-3 years ",
         sprintf("%.3f", time_varying_stats$HR[time_varying_stats$Interval == "1-3 years"]),
         "; >3 years ",
         sprintf("%.3f", time_varying_stats$HR[time_varying_stats$Interval == ">3 years"]),
         "."),
  paste0("- oncoPredict compounds tested: ", n_distinct(drug_stats$Drug),
         "; BH-significant: ", n_drug_sig, "; sensitivity direction: ", n_sensitivity,
         "; resistance direction: ", n_resistance, "."),
  "",
  "Interpretation boundary: the survival estimates are apparent associations from the same cohort used for model fitting. Drug-response estimates are computational hypotheses and require experimental or clinical validation."
)
writeLines(results_text, file.path(output_dir, "RESULTS_RIDGE21_KM_DRUG.md"), useBytes = TRUE)

qa_notes <- c(
  "Analysis input is fixed by the preceding 90-gene differential-expression and multi-Hallmark filter.",
  "All 21 genes entered Ridge-Cox; no survival-driven feature deletion was performed.",
  "Risk cutoff is the full-cohort median; no outcome-optimized cutpoint was searched.",
  "Independent unit is the patient; 365 patients with valid OS data were expected from the existing TCGA cohort.",
  "Drug multiplicity family is all available oncoPredict compounds; BH correction was applied across that family.",
  "Reviewer risks: same-cohort model assessment, no external validation and computational rather than observed drug response."
)
writeLines(qa_notes, file.path(qa_dir, "ANALYSIS_CONTRACT_AND_LIMITS.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(qa_dir, "sessionInfo.txt"))

message("Ridge21 survival and drug analysis completed: ", output_dir)
