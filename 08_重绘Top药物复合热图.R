# ============================================================================
# 仅重绘 08_Figure_AB_DrugTarget_Heatmap
# 用途：复用已完成的全部药物相关矩阵，不重复 GSVA 与相关性计算。
# 规则：全部药物参加排序；至少 2 条通路显著；按显著通路数、最小 FDR、
#       最大 |R| 依次排序，最多展示 20 个药物。
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ragg)
})

project_root <- "D:/codexworkplace/Project_02_肝细胞癌通路串扰相关分析"
gdsc_dir <- "C:/Users/LOGIN/Desktop/研究生学习/串扰信号通路聚焦肝癌（正在发表）/HCC-crosstalk数据整理/肝癌耐药数据/GDSC肝癌药物数据"
input_dir <- file.path(project_root, "output", "2.6_药物敏感性分析", "final_4_results")
out_dir <- input_dir
table_dir <- file.path(input_dir, "supporting_tables")

# 相关性热图统一显著性阈值；星号同时受 |R| 与 FDR 约束。
CORR_ABS_CUTOFF <- 0.3
FDR_CUTOFF_ONE_STAR <- 0.05
FDR_CUTOFF_TWO_STAR <- 0.01
FDR_CUTOFF_THREE_STAR <- 0.001

corr_mat <- as.matrix(read.csv(
  file.path(table_dir, "04_16Hallmark_GDSC_Drug_Correlation.csv"),
  row.names = 1, check.names = FALSE
))
fdr_mat <- as.matrix(read.csv(
  file.path(table_dir, "04_16Hallmark_GDSC_Drug_FDR.csv"),
  row.names = 1, check.names = FALSE
))

mark_mat <- matrix("", nrow(corr_mat), ncol(corr_mat), dimnames = dimnames(corr_mat))
mark_mat[abs(corr_mat) > CORR_ABS_CUTOFF & fdr_mat < FDR_CUTOFF_ONE_STAR] <- "*"
mark_mat[abs(corr_mat) > CORR_ABS_CUTOFF & fdr_mat < FDR_CUTOFF_TWO_STAR] <- "**"
mark_mat[abs(corr_mat) > CORR_ABS_CUTOFF & fdr_mat < FDR_CUTOFF_THREE_STAR] <- "***"

safe_min <- function(x) if (all(is.na(x))) Inf else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
drug_rank <- tibble(
  Drug = colnames(corr_mat),
  Significant_Pathway_n = colSums(mark_mat != "", na.rm = TRUE),
  Min_FDR = apply(fdr_mat, 2, safe_min),
  Max_abs_R = apply(abs(corr_mat), 2, safe_max)
) %>%
  filter(Significant_Pathway_n >= 2) %>%
  arrange(desc(Significant_Pathway_n), Min_FDR, desc(Max_abs_R)) %>%
  slice_head(n = 20)
if (nrow(drug_rank) == 0) stop("没有药物在至少两条指定通路中达到显著阈值")

# 取综合排名靠前的药物，再按 16 条通路的平均 Pearson r 从低到高排序。
# 这一严格方向排序用于形成左蓝—中白—右红的连续梯度；通路行保持指定顺序。
corr_plot <- corr_mat[, drug_rank$Drug, drop = FALSE]
mark_plot <- mark_mat[, drug_rank$Drug, drop = FALSE]
drug_mean_r <- colMeans(corr_plot, na.rm = TRUE)
drug_order <- names(sort(drug_mean_r, decreasing = FALSE))
corr_plot <- corr_plot[, drug_order, drop = FALSE]
mark_plot <- mark_plot[, drug_order, drop = FALSE]
drug_rank$Display_Order <- match(drug_rank$Drug, drug_order)
drug_rank <- drug_rank %>% arrange(Display_Order)
write.csv(drug_rank, file.path(table_dir, "04_Heatmap_TopDrug_Ranking.csv"), row.names = FALSE)

# 柱状图显示每种药物的全部已知靶点数；GENE.csv 重叠数另存表格。
genes <- read.csv(file.path(project_root, "data", "GENE.csv"), check.names = FALSE)$Gene %>%
  toupper() %>% trimws() %>% unique()
target_long <- read.csv(file.path(gdsc_dir, "screened_compounds_rel_8.5.csv"), check.names = FALSE) %>%
  select(DRUG_NAME, TARGET) %>%
  separate_rows(TARGET, sep = ",\\s*") %>%
  mutate(TARGET = toupper(trimws(TARGET))) %>%
  filter(!is.na(TARGET), TARGET != "") %>%
  distinct(DRUG_NAME, TARGET)
all_count <- target_long %>% count(DRUG_NAME, name = "All_Known_Target_Count")
gene_count <- target_long %>% filter(TARGET %in% genes) %>%
  count(DRUG_NAME, name = "GENE_Target_Count")
count_table <- tibble(Drug = drug_order) %>%
  left_join(all_count, by = c("Drug" = "DRUG_NAME")) %>%
  left_join(gene_count, by = c("Drug" = "DRUG_NAME")) %>%
  mutate(across(ends_with("Count"), ~ replace_na(.x, 0L)))
write.csv(count_table, file.path(table_dir, "04_Heatmap_Drug_Target_Count.csv"), row.names = FALSE)
target_count <- setNames(count_table$All_Known_Target_Count, count_table$Drug)

max_r <- max(abs(corr_plot), na.rm = TRUE)
col_fun <- colorRamp2(c(-max_r, 0, max_r), c("#2B6CB0", "#F7F7F7", "#C5303E"))
bottom_anno <- HeatmapAnnotation(
  `Known target count` = anno_barplot(
    target_count, bar_width = 0.72,
    gp = gpar(fill = "#5B9BD5", col = "white"),
    axis = TRUE, height = unit(24, "mm")
  ),
  which = "column",
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
)

ht <- Heatmap(
  corr_plot,
  name = "Pearson r",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "right",
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 45,
  row_names_gp = gpar(fontsize = 7.5),
  column_names_gp = gpar(fontsize = 7.5),
  rect_gp = gpar(col = "#D0D0D0", lwd = 0.35),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (mark_plot[i, j] != "") {
      grid.text(mark_plot[i, j], x, y, gp = gpar(fontsize = 9, fontface = "bold"))
    }
  },
  bottom_annotation = bottom_anno,
  column_title = "GDSC Liver Cancer: Top Drug-Hallmark LN(IC50) Correlations",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  heatmap_legend_param = list(at = c(-max_r, 0, max_r),
                              labels = round(c(-max_r, 0, max_r), 2)),
  width = unit(max(130, 7.5 * ncol(corr_plot)), "mm"),
  height = unit(104, "mm")
)
sig_legend <- Legend(
  title = "Significance",
  labels = c("*  |R|>0.3 & FDR<0.05", "** |R|>0.3 & FDR<0.01", "*** |R|>0.3 & FDR<0.001"),
  type = "points", pch = 42, size = unit(4, "mm")
)

pdf(file.path(out_dir, "08_Figure_AB_DrugTarget_Heatmap.pdf"),
    width = 13, height = 8.5, family = "Helvetica", useDingbats = FALSE)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
     annotation_legend_list = list(sig_legend))
dev.off()

ragg::agg_tiff(file.path(out_dir, "08_Figure_AB_DrugTarget_Heatmap.tiff"),
               width = 13, height = 8.5, units = "in", res = 600, compression = "lzw")
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
     annotation_legend_list = list(sig_legend))
dev.off()

cat("重绘完成：", ncol(corr_plot), "个优选药物；",
    sum(target_count > 0), "个药物匹配到已知靶点。\n")
