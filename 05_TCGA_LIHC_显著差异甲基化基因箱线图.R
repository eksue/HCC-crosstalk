
rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ragg)
})

# ------------------------------ 1. 路径与参数 -------------------------------
cmd_args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", cmd_args, value = TRUE)
if (length(script_arg) != 1L) stop("请使用 Rscript 运行本脚本。")
script_file <- normalizePath(sub("^--file=", "", script_arg), winslash = "/")
project_dir <- normalizePath(file.path(dirname(script_file), "..", ".."), winslash = "/")

methylation_file <- "D:/TCGA_20220305/TCGA/methy/LIHC.txt"
gene_file <- file.path(project_dir, "data", "geneBrowser90.txt")
differential_file <- file.path(
  project_dir, "output", "2.2_90基因甲基化分析", "tables",
  "90_gene_differential_methylation_full.csv"
)
output_dir <- file.path(project_dir, "output", "2.2_90基因甲基化分析")
plot_dir <- file.path(output_dir, "plots")
table_dir <- file.path(output_dir, "tables")
qa_dir <- file.path(output_dir, "qa")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.05
delta_beta_cutoff <- 0.10

clean_gene_symbol <- function(x) {
  trimws(gsub("\u00A0", " ", x, fixed = TRUE))
}

fdr_to_star <- function(x) {
  ifelse(is.na(x), "", ifelse(x < 0.001, "***", ifelse(x < 0.01, "**", ifelse(x < 0.05, "*", "ns"))))
}

# ----------------------- 2. 确定显著差异甲基化基因 --------------------------
gene_records <- clean_gene_symbol(readLines(gene_file, encoding = "UTF-8", warn = FALSE)[-1])
gene_records <- gene_records[nzchar(gene_records)]
gene_90 <- unique(gene_records)
if (length(gene_90) != 90L) stop("目标基因去重后应为90个。")

diff_result <- read.csv(differential_file, check.names = FALSE)
significant_result <- diff_result %>%
  filter(FDR < fdr_cutoff, abs(DeltaBeta) >= delta_beta_cutoff) %>%
  arrange(desc(DeltaBeta), FDR)

if (nrow(significant_result) == 0L) stop("未检测到满足预设阈值的差异甲基化基因。")
significant_genes <- significant_result$Gene

# --------------------------- 3. 读取甲基化矩阵 ------------------------------
# 源文件数据行比表头多一个索引列，fread完整读取后将该列补名为V1。
meth_raw <- data.table::fread(
  methylation_file,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = TRUE
)
if (!all(c("V1", "rn") %in% colnames(meth_raw))) {
  stop("甲基化矩阵未检测到预期的V1索引列和rn基因列。")
}
meth_raw$rn <- clean_gene_symbol(as.character(meth_raw$rn))
sample_columns <- setdiff(colnames(meth_raw), c("V1", "rn"))

# 对旧版矩阵中的历史符号进行明确的一对一映射；图中仍使用目标基因名称。
symbol_alias <- c(CCN2 = "CTGF", ADAR1 = "ADAR", ADGRG1 = "GPR56")
matrix_symbol <- ifelse(
  gene_90 %in% names(symbol_alias),
  symbol_alias[gene_90],
  gene_90
)
gene_mapping <- data.frame(
  TargetGene = gene_90,
  MatrixGene = unname(matrix_symbol),
  stringsAsFactors = FALSE
)

meth_subset <- meth_raw[
  meth_raw$rn %in% gene_mapping$MatrixGene,
  c("rn", sample_columns),
  drop = FALSE
]

# 同一基因若存在多行，对每个样本取中位β值，避免重复记录导致样本被重复计数。
beta_matrix <- t(vapply(
  gene_90,
  function(gene_name) {
    source_name <- gene_mapping$MatrixGene[match(gene_name, gene_mapping$TargetGene)]
    gene_block <- as.matrix(meth_subset[meth_subset$rn == source_name, sample_columns, drop = FALSE])
    storage.mode(gene_block) <- "double"
    if (nrow(gene_block) == 0L) return(rep(NA_real_, length(sample_columns)))
    if (nrow(gene_block) == 1L) as.numeric(gene_block[1, ]) else apply(gene_block, 2, median, na.rm = TRUE)
  },
  numeric(length(sample_columns))
))
rownames(beta_matrix) <- gene_90
colnames(beta_matrix) <- sample_columns

if (any(beta_matrix < 0 | beta_matrix > 1, na.rm = TRUE)) {
  stop("检测到超出[0,1]范围的β值。")
}

# --------------------------- 4. 样本分组与去重复 ----------------------------
# TCGA样本类型01=主肿瘤，11=实体正常组织；其他类型不进入本图。
sample_hyphen <- gsub("\\.", "-", colnames(beta_matrix))
sample_meta <- data.frame(
  Sample = colnames(beta_matrix),
  Patient = substr(sample_hyphen, 1, 12),
  SampleTypeCode = substr(sample_hyphen, 14, 15),
  Group = ifelse(
    substr(sample_hyphen, 14, 15) == "01", "Tumor",
    ifelse(substr(sample_hyphen, 14, 15) == "11", "Normal", NA)
  ),
  MissingFraction = colMeans(is.na(beta_matrix)),
  stringsAsFactors = FALSE
)

# 每位患者每组保留缺失率最低的一个样本，避免技术重复导致伪重复。
sample_meta <- sample_meta %>%
  filter(!is.na(Group)) %>%
  arrange(Patient, Group, MissingFraction, Sample) %>%
  distinct(Patient, Group, .keep_all = TRUE)
beta_matrix <- beta_matrix[, sample_meta$Sample, drop = FALSE]

# 转成长表并合并每个基因的效应量与FDR，作为完整作图源数据。
plot_data_all <- as.data.frame(t(beta_matrix), check.names = FALSE) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(select(sample_meta, Sample, Patient, Group), by = "Sample") %>%
  pivot_longer(cols = all_of(gene_90), names_to = "Gene", values_to = "Beta") %>%
  left_join(
    diff_result %>% select(Gene, MeanBeta_Normal, MeanBeta_Tumor, DeltaBeta, PValue, FDR),
    by = "Gene"
  ) %>%
  mutate(
    Group = factor(Group, levels = c("Normal", "Tumor")),
    Gene = as.character(Gene)
  )

plot_data <- plot_data_all %>%
  filter(Gene %in% significant_genes, is.finite(Beta)) %>%
  mutate(Gene = factor(Gene, levels = significant_genes))

# ------------------------------- 5. 绘图 ------------------------------------
annotation_data <- significant_result %>%
  transmute(
    Gene = factor(Gene, levels = significant_genes),
    Label = fdr_to_star(FDR),
    LabelY = 1.025
  )

group_colors <- c(Normal = "#39B7BE", Tumor = "#EE6670")

p_box <- ggplot(plot_data, aes(x = Gene, y = Beta, fill = Group, color = Group)) +
  # 小提琴图展示组内分布密度；scale="width"让各组最大宽度一致，避免把宽度误解为样本量。
  geom_violin(
    position = position_dodge(width = 0.78),
    width = 0.88, scale = "width", trim = TRUE,
    linewidth = 0.38, alpha = 0.60
  ) +
  # 在小提琴内部叠加窄箱体，突出中位数、四分位距与1.5×IQR须线。
  geom_boxplot(
    position = position_dodge(width = 0.78),
    width = 0.13, outlier.shape = NA,
    linewidth = 0.38, alpha = 0.90
  ) +
  geom_text(
    data = annotation_data,
    aes(x = Gene, y = LabelY, label = Label),
    inherit.aes = FALSE,
    size = 2.35, fontface = "bold", vjust = 0
  ) +
  scale_fill_manual(values = group_colors, name = "Sample type") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, 1.075),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "DNA methylation beta value",
    title = "Differentially methylated genes in TCGA-LIHC",
    subtitle = paste0(
      "Primary tumor (n = ", sum(sample_meta$Group == "Tumor"),
      ") versus normal tissue (n = ", sum(sample_meta$Group == "Normal"), ")"
    )
  ) +
  theme_classic(base_family = "Helvetica", base_size = 7.5) +
  theme(
    axis.line = element_line(linewidth = 0.38, color = "#333333"),
    axis.ticks = element_line(linewidth = 0.35, color = "#333333"),
    axis.title.y = element_text(size = 8, margin = margin(r = 5)),
    axis.text.y = element_text(size = 6.8, color = "#333333"),
    axis.text.x = element_text(size = 6.3, angle = 45, hjust = 1, vjust = 1, color = "#222222"),
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 7, color = "#444444", hjust = 0),
    plot.margin = margin(7, 7, 5, 7),
    legend.position = "right",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(4, "mm")
  )

# ------------------------------- 6. 导出 ------------------------------------
pdf_file <- file.path(plot_dir, "09_significant_methylation_genes_violin_boxplot.pdf")
tiff_file <- file.path(plot_dir, "09_significant_methylation_genes_violin_boxplot.tiff")

grDevices::pdf(
  pdf_file,
  width = 183 / 25.4,
  height = 112 / 25.4,
  family = "Helvetica",
  useDingbats = FALSE
)
print(p_box)
grDevices::dev.off()

ragg::agg_tiff(
  tiff_file,
  width = 183 / 25.4,
  height = 112 / 25.4,
  units = "in",
  res = 600,
  compression = "lzw"
)
print(p_box)
grDevices::dev.off()

# 源数据包含每个分布观测对应的样本、患者、分组和β值，以及基因层面的统计结果。
write.csv(
  plot_data %>% mutate(Gene = as.character(Gene), Group = as.character(Group)),
  file.path(table_dir, "significant_methylation_genes_violin_boxplot_source_data.csv"),
  row.names = FALSE
)

# ---------------------- 7. 全部90基因三行小提琴箱线图 -----------------------
# 90个基因若挤在单行会导致名称不可读，因此按Delta beta由高到低排序后分成
# 每行30个基因。四个甲基化缺失基因保留在末尾并以“NA”标记。
all_gene_summary <- data.frame(Gene = gene_90, stringsAsFactors = FALSE) %>%
  left_join(
    diff_result %>% select(Gene, MeanBeta_Normal, MeanBeta_Tumor, DeltaBeta, PValue, FDR),
    by = "Gene"
  ) %>%
  arrange(is.na(DeltaBeta), desc(DeltaBeta), Gene) %>%
  mutate(
    GeneOrder = row_number(),
    Panel = factor(
      ceiling(GeneOrder / 30),
      levels = 1:3,
      labels = c("Genes 1-30", "Genes 31-60", "Genes 61-90")
    ),
    Significance = fdr_to_star(FDR)
  )
all_gene_order <- all_gene_summary$Gene

plot_data_90 <- plot_data_all %>%
  left_join(select(all_gene_summary, Gene, GeneOrder, Panel), by = "Gene") %>%
  mutate(
    Gene = factor(Gene, levels = all_gene_order),
    Group = factor(Group, levels = c("Normal", "Tumor"))
  ) %>%
  filter(is.finite(Beta))

annotation_90 <- all_gene_summary %>%
  transmute(
    Gene = factor(Gene, levels = all_gene_order),
    Panel,
    Label = Significance,
    LabelY = 1.025
  )

missing_90 <- all_gene_summary %>%
  filter(is.na(DeltaBeta)) %>%
  transmute(
    Gene = factor(Gene, levels = all_gene_order),
    Panel,
    Label = "NA",
    LabelY = 0.50
  )

p_all_90 <- ggplot(plot_data_90, aes(x = Gene, y = Beta, fill = Group, color = Group)) +
  geom_violin(
    position = position_dodge(width = 0.78),
    width = 0.88, scale = "width", trim = TRUE,
    linewidth = 0.34, alpha = 0.60
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.78),
    width = 0.12, outlier.shape = NA,
    linewidth = 0.34, alpha = 0.90
  ) +
  geom_text(
    data = annotation_90,
    aes(x = Gene, y = LabelY, label = Label),
    inherit.aes = FALSE,
    size = 1.85, fontface = "bold", vjust = 0
  ) +
  geom_text(
    data = missing_90,
    aes(x = Gene, y = LabelY, label = Label),
    inherit.aes = FALSE,
    size = 2.0, color = "#8C8C8C", fontface = "bold"
  ) +
  facet_wrap(~ Panel, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = group_colors, name = "Sample type") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, 1.075),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "DNA methylation beta value",
    title = "DNA methylation distributions of the 90-gene panel in TCGA-LIHC",
    subtitle = paste0(
      "Primary tumor (n = ", sum(sample_meta$Group == "Tumor"),
      ") versus normal tissue (n = ", sum(sample_meta$Group == "Normal"),
      "); NA denotes genes absent from the methylation matrix"
    )
  ) +
  theme_classic(base_family = "Helvetica", base_size = 7.2) +
  theme(
    axis.line = element_line(linewidth = 0.36, color = "#333333"),
    axis.ticks = element_line(linewidth = 0.32, color = "#333333"),
    axis.title.y = element_text(size = 8, margin = margin(r = 5)),
    axis.text.y = element_text(size = 6.5, color = "#333333"),
    axis.text.x = element_text(size = 5.0, angle = 65, hjust = 1, vjust = 1, color = "#222222"),
    strip.background = element_rect(fill = "#F2F2F2", color = "#BDBDBD", linewidth = 0.3),
    strip.text = element_text(size = 6.8, face = "bold", margin = margin(2, 2, 2, 2)),
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 7, color = "#444444", hjust = 0),
    plot.margin = margin(7, 7, 5, 7),
    panel.spacing.y = unit(4.5, "mm"),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(4, "mm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

pdf_file_90 <- file.path(plot_dir, "10_all_90_genes_methylation_violin_boxplot.pdf")
tiff_file_90 <- file.path(plot_dir, "10_all_90_genes_methylation_violin_boxplot.tiff")

grDevices::pdf(
  pdf_file_90,
  width = 183 / 25.4,
  height = 235 / 25.4,
  family = "Helvetica",
  useDingbats = FALSE
)
print(p_all_90)
grDevices::dev.off()

ragg::agg_tiff(
  tiff_file_90,
  width = 183 / 25.4,
  height = 235 / 25.4,
  units = "in",
  res = 600,
  compression = "lzw"
)
print(p_all_90)
grDevices::dev.off()

write.csv(
  plot_data_all %>% mutate(Gene = as.character(Gene), Group = as.character(Group)),
  file.path(table_dir, "all_90_genes_methylation_violin_boxplot_source_data.csv"),
  row.names = FALSE
)
write.csv(
  all_gene_summary,
  file.path(table_dir, "all_90_genes_methylation_violin_boxplot_gene_statistics.csv"),
  row.names = FALSE
)

# --------------------- 8. 全部90基因三行散点箱线图 --------------------------
# 该版本复现用户参考图的视觉语法：全部样本散点位于箱线图后方，箱体突出
# 中位数和IQR。仍使用与90基因小提琴图完全相同的排序、分行和缺失占位。
p_all_90_box <- ggplot(plot_data_90, aes(x = Gene, y = Beta, fill = Group, color = Group)) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.14,
      dodge.width = 0.72,
      seed = 20260920
    ),
    shape = 16, size = 0.34, alpha = 0.28, stroke = 0
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.72),
    width = 0.58, outlier.shape = NA,
    linewidth = 0.36, alpha = 0.90
  ) +
  geom_text(
    data = annotation_90,
    aes(x = Gene, y = LabelY, label = Label),
    inherit.aes = FALSE,
    size = 1.85, fontface = "bold", vjust = 0
  ) +
  geom_text(
    data = missing_90,
    aes(x = Gene, y = LabelY, label = Label),
    inherit.aes = FALSE,
    size = 2.0, color = "#8C8C8C", fontface = "bold"
  ) +
  facet_wrap(~ Panel, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = group_colors, name = "Sample type") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, 1.075),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "DNA methylation beta value",
    title = "DNA methylation levels of the 90-gene panel in TCGA-LIHC",
    subtitle = paste0(
      "Primary tumor (n = ", sum(sample_meta$Group == "Tumor"),
      ") versus normal tissue (n = ", sum(sample_meta$Group == "Normal"),
      "); points denote individual samples; NA denotes genes absent from the methylation matrix"
    )
  ) +
  theme_classic(base_family = "Helvetica", base_size = 7.2) +
  theme(
    axis.line = element_line(linewidth = 0.36, color = "#333333"),
    axis.ticks = element_line(linewidth = 0.32, color = "#333333"),
    axis.title.y = element_text(size = 8, margin = margin(r = 5)),
    axis.text.y = element_text(size = 6.5, color = "#333333"),
    axis.text.x = element_text(size = 5.0, angle = 65, hjust = 1, vjust = 1, color = "#222222"),
    strip.background = element_rect(fill = "#F2F2F2", color = "#BDBDBD", linewidth = 0.3),
    strip.text = element_text(size = 6.8, face = "bold", margin = margin(2, 2, 2, 2)),
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 6.8, color = "#444444", hjust = 0),
    plot.margin = margin(7, 7, 5, 7),
    panel.spacing.y = unit(4.5, "mm"),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(4, "mm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

pdf_file_90_box <- file.path(plot_dir, "11_all_90_genes_methylation_boxplot_with_points.pdf")
tiff_file_90_box <- file.path(plot_dir, "11_all_90_genes_methylation_boxplot_with_points.tiff")

grDevices::pdf(
  pdf_file_90_box,
  width = 183 / 25.4,
  height = 235 / 25.4,
  family = "Helvetica",
  useDingbats = FALSE
)
print(p_all_90_box)
grDevices::dev.off()

ragg::agg_tiff(
  tiff_file_90_box,
  width = 183 / 25.4,
  height = 235 / 25.4,
  units = "in",
  res = 600,
  compression = "lzw"
)
print(p_all_90_box)
grDevices::dev.off()

write.csv(
  plot_data_all %>% mutate(Gene = as.character(Gene), Group = as.character(Group)),
  file.path(table_dir, "all_90_genes_methylation_boxplot_with_points_source_data.csv"),
  row.names = FALSE
)

qa_summary <- c(
  paste0("显著差异甲基化基因数：", length(significant_genes)),
  paste0("基因顺序：", paste(significant_genes, collapse = ", ")),
  paste0("Normal样本数：", sum(sample_meta$Group == "Normal")),
  paste0("Tumor样本数：", sum(sample_meta$Group == "Tumor")),
  paste0("作图有效观测数：", nrow(plot_data)),
  paste0("筛选阈值：FDR < ", fdr_cutoff, " 且 |Delta beta| >= ", delta_beta_cutoff),
  "小提琴：组内β值核密度且各组宽度独立归一化；内部箱体：中位数、四分位距和1.5×IQR须线。",
  "图中不叠加样本散点；所有有效观测仍完整用于密度和箱体计算并保存在源数据表。",
  "星号：* FDR<0.05，** FDR<0.01，*** FDR<0.001；FDR来自M值limma模型。",
  "解释边界：输入为基因级甲基化β值，不能定位到启动子或具体CpG位点。"
)
writeLines(qa_summary, file.path(qa_dir, "09_significant_methylation_violin_boxplot_summary.txt"), useBytes = TRUE)

qa_summary_90 <- c(
  paste0("目标基因数：", length(gene_90)),
  paste0("甲基化数据覆盖：", sum(!is.na(all_gene_summary$DeltaBeta)), "/90"),
  paste0("缺失基因：", paste(all_gene_summary$Gene[is.na(all_gene_summary$DeltaBeta)], collapse = ", ")),
  paste0("Normal样本数：", sum(sample_meta$Group == "Normal")),
  paste0("Tumor样本数：", sum(sample_meta$Group == "Tumor")),
  "版式：按Delta beta由高到低分为3行，每行30个基因；缺失基因保留并标注NA。",
  "小提琴：组内β值核密度且各组宽度独立归一化；内部箱体：中位数、四分位距和1.5×IQR须线。",
  "图中不叠加样本散点；所有有效观测完整用于密度和箱体计算并保存在源数据表。",
  "星号：* FDR<0.05，** FDR<0.01，*** FDR<0.001；ns表示FDR>=0.05。"
)
writeLines(qa_summary_90, file.path(qa_dir, "10_all_90_genes_methylation_violin_boxplot_summary.txt"), useBytes = TRUE)

qa_summary_90_box <- c(
  paste0("目标基因数：", length(gene_90)),
  paste0("甲基化数据覆盖：", sum(!is.na(all_gene_summary$DeltaBeta)), "/90"),
  paste0("缺失基因：", paste(all_gene_summary$Gene[is.na(all_gene_summary$DeltaBeta)], collapse = ", ")),
  paste0("Normal样本数：", sum(sample_meta$Group == "Normal")),
  paste0("Tumor样本数：", sum(sample_meta$Group == "Tumor")),
  paste0("全部有效基因-样本观测数：", sum(is.finite(plot_data_all$Beta))),
  "版式：按Delta beta由高到低分为3行，每行30个基因；缺失基因保留并标注NA。",
  "箱体：中位数、四分位距和1.5×IQR须线；半透明散点：全部有效样本，未抽样。",
  "星号：* FDR<0.05，** FDR<0.01，*** FDR<0.001；ns表示FDR>=0.05。"
)
writeLines(qa_summary_90_box, file.path(qa_dir, "11_all_90_genes_methylation_boxplot_with_points_summary.txt"), useBytes = TRUE)

cat(paste(qa_summary, collapse = "\n"), "\n")
cat("小提琴箱线图已输出：", pdf_file, "\n")
cat(paste(qa_summary_90, collapse = "\n"), "\n")
cat("90基因小提琴箱线图已输出：", pdf_file_90, "\n")
cat(paste(qa_summary_90_box, collapse = "\n"), "\n")
cat("90基因散点箱线图已输出：", pdf_file_90_box, "\n")
