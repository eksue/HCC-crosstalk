# =============================================================================
# 21基因风险状态的oncoPredict药物反应差异：Top 30展示版
# =============================================================================
# 用途：
#   - 保留原Top 50结果；
#   - 从全部药物统计结果中筛选BH-FDR < 0.05的药物；
#   - 按|Cliff's delta|由大到小展示前30种药物。
#
# 统计口径与Top 50版完全一致：
#   - Cliff's delta = high risk - low risk；
#   - 负值表示高风险组预测反应值更低，即预测更敏感；
#   - 正值表示高风险组预测反应值更高，即预测更耐药；
#   - 水平线为Cliff's delta的95%置信区间。
# =============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ragg)
})

# ------------------------------- 1. 路径 ------------------------------------
project_dir <- "D:/codexworkplace/P02_HCC_link"
output_dir <- file.path(project_dir, "output", "2.11_DEG21_multihallmark_prognostic_drug")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
qa_dir <- file.path(output_dir, "qa")
ascii_temp_dir <- "D:/codexworkplace/tmp_deg21_top30"

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ascii_temp_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(table_dir, "07_Ridge21_all_drug_statistics.csv")
if (!file.exists(input_file)) {
  stop("缺少全部药物统计表：", input_file)
}

# ---------------------------- 2. Top 30筛选 ---------------------------------
drug_stats <- read.csv(input_file, check.names = FALSE)

required_columns <- c(
  "Drug", "CliffDelta", "CliffCI_low", "CliffCI_high", "FDR"
)
if (any(!required_columns %in% colnames(drug_stats))) {
  stop("输入表缺少必要字段：", paste(setdiff(required_columns, colnames(drug_stats)), collapse = "; "))
}

drug_display <- drug_stats %>%
  filter(
    FDR < 0.05,
    is.finite(CliffDelta),
    is.finite(CliffCI_low),
    is.finite(CliffCI_high)
  ) %>%
  arrange(desc(abs(CliffDelta)), FDR, Drug) %>%
  slice_head(n = 30) %>%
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

if (nrow(drug_display) != 30L) {
  stop("BH-FDR < 0.05且置信区间完整的药物不足30种，实际为：", nrow(drug_display))
}

write.csv(
  drug_display,
  file.path(table_dir, "09_Ridge21_top30_drug_display.csv"),
  row.names = FALSE
)

# ------------------------------- 3. 绘图 ------------------------------------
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
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

p_drug <- ggplot(
  drug_display,
  aes(
    x = CliffDelta,
    y = DisplayDrug,
    colour = Direction
  )
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "#777777") +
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
  theme_pub

stem <- file.path(plot_dir, "03_Ridge21_oncoPredict_top30_drug_response")
width_in <- 183 / 25.4
height_in <- 165 / 25.4

grDevices::cairo_pdf(
  filename = paste0(stem, ".pdf"),
  width = width_in,
  height = height_in,
  family = "Helvetica"
)
print(p_drug)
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
print(p_drug)
grDevices::dev.off()

# PNG仅用于屏幕端视觉QA，不作为正式投稿交付。
preview_temp <- file.path(ascii_temp_dir, "03_Ridge21_drug_top30_preview.png")
preview_final <- file.path(qa_dir, "03_Ridge21_drug_top30_preview.png")
ragg::agg_png(
  preview_temp,
  width = width_in,
  height = height_in,
  units = "in",
  res = 220
)
print(p_drug)
grDevices::dev.off()
if (!file.copy(preview_temp, preview_final, overwrite = TRUE)) {
  stop("复制Top 30视觉QA预览失败。")
}

# ------------------------------ 4. 图注 -------------------------------------
drug_legend <- paste0(
  "Predicted drug-response differences associated with the 21-gene risk state. The ",
  nrow(drug_display), " compounds with the largest absolute Cliff's delta among drugs ",
  "passing BH-FDR < 0.05 are shown. Cliff's delta was calculated as high risk minus low ",
  "risk; negative values indicate lower predicted response values and therefore greater ",
  "predicted sensitivity in the high-risk group, whereas positive values indicate greater ",
  "predicted resistance. Points denote Cliff's delta and horizontal bars show 95% confidence ",
  "intervals. Predictions are computational and should not be interpreted as observed clinical responses."
)
writeLines(
  drug_legend,
  file.path(output_dir, "Figure_Ridge21_drug_top30_legend.txt"),
  useBytes = TRUE
)

message("Top 30药敏图已生成：", paste0(stem, ".pdf"))
