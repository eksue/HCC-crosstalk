# ============================================================================
# GDSC 全药物热图输出
# 1. 主图：展示至少有 1 条显著通路的全部药物；
# 2. 补充图：展示全部具有有效相关系数的药物，按每页 40 个药物分页。
# 上游矩阵已包含所有 GDSC 药物，本脚本不重复计算相关性。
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
gmt_file <- file.path(gdsc_dir, "h.all.v2026.1.Hs.symbols.gmt")

# -------------------------- 全局显著性阈值 --------------------------
# 所有通路—药物相关性热图统一使用这一组参数。星号必须同时满足
# 绝对相关系数阈值和对应的 FDR 阈值；集中定义可避免计算与图例不一致。
CORR_ABS_CUTOFF <- 0.3
FDR_CUTOFF_ONE_STAR <- 0.05
FDR_CUTOFF_TWO_STAR <- 0.01
FDR_CUTOFF_THREE_STAR <- 0.001

corr_all <- as.matrix(read.csv(file.path(table_dir, "04_16Hallmark_GDSC_Drug_Correlation.csv"),
                               row.names = 1, check.names = FALSE))
fdr_all <- as.matrix(read.csv(file.path(table_dir, "04_16Hallmark_GDSC_Drug_FDR.csv"),
                              row.names = 1, check.names = FALSE))
mark_all <- matrix("", nrow(corr_all), ncol(corr_all), dimnames = dimnames(corr_all))
mark_all[abs(corr_all) > CORR_ABS_CUTOFF & fdr_all < FDR_CUTOFF_ONE_STAR] <- "*"
mark_all[abs(corr_all) > CORR_ABS_CUTOFF & fdr_all < FDR_CUTOFF_TWO_STAR] <- "**"
mark_all[abs(corr_all) > CORR_ABS_CUTOFF & fdr_all < FDR_CUTOFF_THREE_STAR] <- "***"

# 图中去掉 HALLMARK_ 前缀，普通单词使用小写，仅保留公认的
# 基因/信号缩写大小写。原始通路名仍保留在数据矩阵和支撑表中。
pathway_display <- c(
  HALLMARK_ADIPOGENESIS = "adipogenesis",
  HALLMARK_ANGIOGENESIS = "angiogenesis",
  HALLMARK_APOPTOSIS = "apoptosis",
  HALLMARK_FATTY_ACID_METABOLISM = "fatty acid metabolism",
  HALLMARK_DNA_REPAIR = "DNA repair",
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "epithelial-mesenchymal transition",
  HALLMARK_G2M_CHECKPOINT = "G2M checkpoint",
  HALLMARK_MTORC1_SIGNALING = "mTORC1 signaling",
  HALLMARK_INFLAMMATORY_RESPONSE = "inflammatory response",
  HALLMARK_NOTCH_SIGNALING = "Notch signaling",
  HALLMARK_P53_PATHWAY = "p53 pathway",
  HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K-AKT-mTOR signaling",
  HALLMARK_INTERFERON_GAMMA_RESPONSE = "interferon gamma response",
  HALLMARK_WNT_BETA_CATENIN_SIGNALING = "WNT-\u03B2-catenin signaling",
  HALLMARK_IL2_STAT5_SIGNALING = "IL2-STAT5 signaling",
  HALLMARK_TGF_BETA_SIGNALING = "TGF-\u03B2 signaling"
)
format_pathway <- function(x) {
  shown <- unname(pathway_display[x])
  fallback <- str_to_lower(str_replace_all(str_remove(x, "^HALLMARK_"), "_", " "))
  ifelse(is.na(shown), fallback, shown)
}

safe_min <- function(x) if (all(is.na(x))) Inf else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
drug_summary <- tibble(
  Drug = colnames(corr_all),
  Valid_Pathway_n = colSums(!is.na(corr_all)),
  Significant_Pathway_n = colSums(mark_all != "", na.rm = TRUE),
  Min_FDR = apply(fdr_all, 2, safe_min),
  Max_abs_R = apply(abs(corr_all), 2, safe_max)
) %>%
  arrange(desc(Significant_Pathway_n), Min_FDR, desc(Max_abs_R))
write.csv(drug_summary, file.path(table_dir, "04_All_Drug_Analysis_Summary.csv"), row.names = FALSE)

# 药物靶点注释：底部柱显示全部已知靶点数，GENE.csv 交集另列保存。
genes <- read.csv(file.path(project_root, "data", "GENE.csv"), check.names = FALSE)$Gene %>%
  toupper() %>% trimws() %>% unique()
target_long <- read.csv(file.path(gdsc_dir, "screened_compounds_rel_8.5.csv"), check.names = FALSE) %>%
  select(DRUG_NAME, TARGET) %>%
  separate_rows(TARGET, sep = ",\\s*") %>%
  mutate(TARGET = toupper(trimws(TARGET))) %>%
  filter(!is.na(TARGET), TARGET != "") %>%
  distinct(DRUG_NAME, TARGET)
all_target_count <- target_long %>% count(DRUG_NAME, name = "All_Known_Target_Count")
gene_target_count <- target_long %>% filter(TARGET %in% genes) %>%
  count(DRUG_NAME, name = "GENE_Target_Count")

target_counts_for <- function(drugs) {
  tibble(Drug = drugs) %>%
    left_join(all_target_count, by = c("Drug" = "DRUG_NAME")) %>%
    left_join(gene_target_count, by = c("Drug" = "DRUG_NAME")) %>%
    mutate(across(ends_with("Count"), ~ replace_na(.x, 0L)))
}

sig_legend <- Legend(
  title = "Significance",
  labels = c("*  |R|>0.3 & FDR<0.05", "** |R|>0.3 & FDR<0.01", "*** |R|>0.3 & FDR<0.001"),
  type = "points", pch = NA, size = unit(4, "mm")
)

make_heatmap <- function(corr, marks, target_count, title_text,
                         body_width_mm, body_height_mm = 104,
                         col_font = 7, show_legend = TRUE,
                         right_annotation = NULL,
                         show_row_names = TRUE) {
  max_r <- max(abs(corr), na.rm = TRUE)
  star_font <- if (ncol(corr) >= 35) 5.2 else 7
  col_fun <- colorRamp2(c(-max_r, 0, max_r), c("#2B6CB0", "#F7F7F7", "#C5303E"))
  bottom_anno <- HeatmapAnnotation(
    `Known target count` = anno_barplot(
      target_count, bar_width = 0.72,
      gp = gpar(fill = "#5B9BD5", col = "white"),
      axis = TRUE, height = unit(23, "mm")
    ),
    which = "column",
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
  )
  Heatmap(
    corr, name = "Pearson r", col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_names_side = "right", show_row_names = show_row_names, show_column_names = TRUE,
    row_labels = format_pathway(rownames(corr)),
    # 38–40 个药物同时展示时，竖排避免长药名之间互相覆盖。
    column_names_rot = 90,
    row_names_gp = gpar(fontsize = 7.2),
    column_names_gp = gpar(fontsize = col_font),
    # 不绘制单元格边框，避免边界线穿过显著性星号。
    rect_gp = gpar(col = NA),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (marks[i, j] != "") grid.text(marks[i, j], x, y,
        gp = gpar(fontsize = star_font, fontface = "bold"))
    },
    bottom_annotation = bottom_anno,
    right_annotation = right_annotation,
    column_title = title_text,
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    heatmap_legend_param = list(at = c(-max_r, 0, max_r),
                                labels = round(c(-max_r, 0, max_r), 2)),
    width = unit(body_width_mm, "mm"), height = unit(body_height_mm, "mm"),
    show_heatmap_legend = show_legend
  )
}

# ------------------ A. 主图：全部至少一条显著关联的药物 ------------------
sig_drugs <- drug_summary %>% filter(Significant_Pathway_n >= 1) %>% pull(Drug)
sig_corr <- corr_all[, sig_drugs, drop = FALSE]
sig_mark <- mark_all[, sig_drugs, drop = FALSE]

# 参考图采用严格的方向排序，而不是组内聚类：按每种药物在 16 条通路中的
# 平均 Pearson r 从小到大排列，形成左蓝—中白—右红的连续结构。
# 通路保持用户指定的固定顺序，便于不同版本之间逐行比较。
drug_mean_r <- colMeans(sig_corr, na.rm = TRUE)
sig_order <- names(sort(drug_mean_r, decreasing = FALSE))
sig_corr <- sig_corr[, sig_order, drop = FALSE]
sig_mark <- sig_mark[, sig_order, drop = FALSE]
write.csv(data.frame(Order = seq_along(sig_order), Drug = sig_order,
                     Mean_r = drug_mean_r[sig_order]),
          file.path(table_dir, "04_AllSignificantDrug_Directional_Order.csv"), row.names = FALSE)
write.csv(data.frame(Order = seq_len(nrow(sig_corr)), Pathway = rownames(sig_corr)),
          file.path(table_dir, "04_Pathway_Fixed_Order.csv"), row.names = FALSE)
sig_count_table <- target_counts_for(sig_order)
write.csv(sig_count_table, file.path(table_dir, "04_AllSignificantDrug_Target_Count.csv"), row.names = FALSE)
sig_target_vec <- setNames(sig_count_table$All_Known_Target_Count, sig_count_table$Drug)

ht_sig <- make_heatmap(
  sig_corr, sig_mark, sig_target_vec,
  paste0("GDSC Liver Cancer: Pathway-Drug LN(IC50) Correlation (n=", length(sig_order), ")"),
  # 主图收紧为近方形的论文面板，同时保留38个药物列的辨识度。
  body_width_mm = 140, body_height_mm = 112, col_font = 5.8
)

pdf(file.path(out_dir, "08_Figure_AB_DrugTarget_Heatmap.pdf"),
    width = 10.5, height = 8.5, family = "Helvetica", useDingbats = FALSE)
draw(ht_sig, heatmap_legend_side = "right", annotation_legend_side = "right",
     annotation_legend_list = list(sig_legend))
dev.off()
ragg::agg_tiff(file.path(out_dir, "08_Figure_AB_DrugTarget_Heatmap.tiff"),
               width = 10.5, height = 8.5, units = "in", res = 600, compression = "lzw")
draw(ht_sig, heatmap_legend_side = "right", annotation_legend_side = "right",
     annotation_legend_list = list(sig_legend))
dev.off()

# ---------------- B. 补充图：全部可分析药物，每页 40 个 ----------------
valid_drugs <- drug_summary %>% filter(Valid_Pathway_n > 0) %>% pull(Drug)
valid_mean_r <- colMeans(corr_all[, valid_drugs, drop = FALSE], na.rm = TRUE)
valid_drugs <- names(sort(valid_mean_r, decreasing = FALSE))
page_size <- 40
drug_pages <- split(valid_drugs, ceiling(seq_along(valid_drugs) / page_size))

pdf(file.path(out_dir, "08_Figure_AB_DrugTarget_Heatmap_AllAnalyzableDrugs.pdf"),
    width = 20, height = 9.5, family = "Helvetica", useDingbats = FALSE,
    onefile = TRUE)
for (page_id in seq_along(drug_pages)) {
  drugs <- drug_pages[[page_id]]
  corr_page <- corr_all[, drugs, drop = FALSE]
  mark_page <- mark_all[, drugs, drop = FALSE]
  count_page <- target_counts_for(drugs)
  target_vec <- setNames(count_page$All_Known_Target_Count, count_page$Drug)
  ht_page <- make_heatmap(
    corr_page, mark_page, target_vec,
    paste0("All analyzable GDSC drugs: page ", page_id, "/", length(drug_pages),
           " (", min((page_id - 1) * page_size + 1, length(valid_drugs)), "-",
           min(page_id * page_size, length(valid_drugs)), " of ", length(valid_drugs), ")"),
    body_width_mm = 260, body_height_mm = 104, col_font = 5.4
  )
  draw(ht_page, heatmap_legend_side = "right", annotation_legend_side = "right",
       annotation_legend_list = list(sig_legend), newpage = TRUE)
}
dev.off()

# ---------------- C. GENE.csv 与16条指定通路的基因交集极坐标图 ----------------
# GMT 第二列是 MSigDB 说明链接，不能误当成基因。
gmt_parts <- strsplit(readLines(gmt_file, warn = FALSE), "\t", fixed = TRUE)
hallmark_sets <- setNames(
  lapply(gmt_parts, function(x) unique(toupper(trimws(x[-c(1, 2)])))),
  vapply(gmt_parts, `[[`, character(1), 1)
)
selected_pathways <- rownames(corr_all)
missing_sets <- setdiff(selected_pathways, names(hallmark_sets))
if (length(missing_sets) > 0) {
  stop("GMT missing selected pathways: ", paste(missing_sets, collapse = ", "))
}

overlap_table <- tibble(
  Pathway = selected_pathways,
  Display = format_pathway(selected_pathways),
  Pathway_Gene_Count = lengths(hallmark_sets[selected_pathways]),
  Overlap_Genes = map_chr(hallmark_sets[selected_pathways], ~ paste(intersect(genes, .x), collapse = ";")),
  Overlap_Count = map_int(hallmark_sets[selected_pathways], ~ length(intersect(genes, .x)))
) %>%
  arrange(desc(Overlap_Count), match(Pathway, selected_pathways))
write.csv(overlap_table, file.path(table_dir, "05_16Pathway_GENE_Overlap.csv"), row.names = FALSE)

# 图9B：原通路—候选基因交集结果的排序水平柱形图。
gene_overlap_plot <- overlap_table %>%
  filter(Overlap_Count > 0) %>%
  arrange(Overlap_Count, match(Pathway, selected_pathways)) %>%
  mutate(
    Display_Label = str_wrap(Display, width = 34),
    Display_Label = factor(Display_Label, levels = unique(Display_Label)),
    Label_X = Overlap_Count + 0.16
  )

max_overlap <- max(gene_overlap_plot$Overlap_Count)
p_gene_overlap <- ggplot(
  gene_overlap_plot,
  aes(x = Overlap_Count, y = Display_Label, fill = Overlap_Count)
) +
  geom_col(width = 0.70, color = "#29485A", linewidth = 0.32) +
  geom_text(
    aes(x = Label_X, label = Overlap_Count), hjust = 0,
    size = 3.3, fontface = "bold", family = "sans", color = "#1A1A1A"
  ) +
  scale_fill_gradient(low = "#DDEAF3", high = "#2C6F9E", guide = "none") +
  scale_x_continuous(
    breaks = pretty(c(0, max_overlap), n = 5),
    limits = c(0, max_overlap + max(2.0, 0.12 * max_overlap)),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Candidate gene overlap across selected pathways",
    subtitle = paste0(nrow(gene_overlap_plot),
                      " pathways with at least one overlapping GENE.csv gene"),
    x = "Number of overlapping genes", y = NULL
  ) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0,
                              margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8.5, hjust = 0, color = "#4D4D4D",
                                 margin = margin(b = 8)),
    axis.title.x = element_text(face = "bold", size = 9, margin = margin(t = 7)),
    axis.text.x = element_text(size = 8, color = "#333333"),
    axis.text.y = element_text(size = 8.5, color = "#222222", hjust = 1),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.x = element_line(color = "#D9D9D9", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    plot.margin = margin(9, 14, 9, 9)
  )

for (stem in c("09_Figure_B_16Pathway_GeneOverlap_Bar",
               "09_16Pathway_GeneOverlap_Bar",
               "09_16Pathway_GeneOverlap_Polar")) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p_gene_overlap,
         width = 8.2, height = 7.6, device = grDevices::pdf,
         family = "Helvetica", useDingbats = FALSE)
  ggsave(file.path(out_dir, paste0(stem, ".tiff")), p_gene_overlap,
         width = 8.2, height = 7.6, dpi = 600, device = ragg::agg_tiff,
         compression = "lzw")
}

# 图9C：与图9A完全同源的通路—药物方向计数。
# 负相关（蓝）表示通路活性越高时 LN(IC50) 越低，即更敏感；
# 正相关（红）表示 LN(IC50) 越高，即更耐药。
pathway_direction_counts <- tibble(
  Pathway = rownames(sig_corr),
  Display = format_pathway(rownames(sig_corr)),
  Sensitive = rowSums(sig_mark != "" & sig_corr < 0, na.rm = TRUE),
  Resistant = rowSums(sig_mark != "" & sig_corr > 0, na.rm = TRUE)
) %>%
  mutate(
    Total = Sensitive + Resistant,
    Display_Label = str_wrap(Display, width = 31),
    # 先用红蓝数量的大小确定优势方向，避免按总数排序时红蓝通路彼此穿插。
    # 红色更多的通路进入上半区，蓝色更多的通路进入下半区；相等者放在交界处。
    Dominant_Direction = case_when(
      Resistant > Sensitive ~ "Resistant",
      Sensitive > Resistant ~ "Sensitive",
      TRUE ~ "Tie"
    )
  )
write.csv(pathway_direction_counts,
          file.path(table_dir, "05_16Pathway_Fig9A_DrugDirection_Counts.csv"),
          row.names = FALSE)

# 构建从图顶端到底端的显示顺序：
# 1）红色优势组按红色数量递减；2）红蓝相等组置于中间；
# 3）蓝色优势组在“图顶端到底端”的顺序中按蓝色数量递增，
#    因而读图时从最下方向上正好按蓝色数量递减。次级排序用于固定并列结果。
direction_order <- bind_rows(
  pathway_direction_counts %>%
    filter(Total > 0, Dominant_Direction == "Resistant") %>%
    # 红色数量并列时，蓝色更少（方向更纯）的通路优先靠上。
    arrange(desc(Resistant), Sensitive, match(Pathway, rownames(sig_corr))),
  pathway_direction_counts %>%
    filter(Total > 0, Dominant_Direction == "Tie") %>%
    arrange(desc(Resistant), match(Pathway, rownames(sig_corr))),
  pathway_direction_counts %>%
    filter(Total > 0, Dominant_Direction == "Sensitive") %>%
    arrange(Sensitive, Resistant, desc(match(Pathway, rownames(sig_corr))))
) %>%
  pull(Display_Label)

direction_long <- pathway_direction_counts %>%
  filter(Total > 0) %>%
  mutate(Display_Label = factor(Display_Label, levels = rev(direction_order))) %>%
  select(Pathway, Display_Label, Sensitive, Resistant) %>%
  pivot_longer(c(Sensitive, Resistant), names_to = "Direction", values_to = "Count") %>%
  filter(Count > 0) %>%
  mutate(
    Plot_Count = if_else(Direction == "Sensitive", -Count, Count),
    Direction = factor(Direction, levels = c("Sensitive", "Resistant")),
    Label_X = case_when(
      Direction == "Sensitive" & Count > 0 ~ Plot_Count - 0.25,
      Direction == "Sensitive" ~ -0.25,
      Count > 0 ~ Plot_Count + 0.25,
      TRUE ~ 0.25
    ),
    Label_Hjust = if_else(Direction == "Sensitive", 1, 0)
  )

max_count <- max(direction_long$Count)
axis_limit <- max_count + 1.5
axis_breaks <- seq(-max_count, max_count, by = 2)

p_direction <- ggplot(direction_long,
                    aes(x = Plot_Count, y = Display_Label, fill = Direction)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#333333", linewidth = 0.45) +
  geom_text(
    aes(x = Label_X, label = Count, hjust = Label_Hjust),
    size = 3.1, fontface = "bold", family = "sans", color = "#1A1A1A"
  ) +
  scale_fill_manual(
    values = c(Sensitive = "#2B6CB0", Resistant = "#C5303E"),
    labels = c(Sensitive = "Sensitive (r < -0.3)", Resistant = "Resistant (r > 0.3)")
  ) +
  scale_x_continuous(
    breaks = axis_breaks,
    labels = abs(axis_breaks),
    limits = c(-axis_limit, axis_limit),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Significant drug associations by pathway",
    subtitle = paste0(ncol(sig_corr),
                      " Fig. 9A drugs; red ranked top-down, blue ranked bottom-up ",
                      "(|r| > 0.3; FDR < 0.05)"),
    x = "Number of significant drug associations", y = NULL, fill = NULL
  ) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0,
                              margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8.5, hjust = 0, color = "#4D4D4D",
                                 margin = margin(b = 8)),
    axis.title.x = element_text(face = "bold", size = 9, margin = margin(t = 7)),
    axis.text.x = element_text(size = 8, color = "#333333"),
    axis.text.y = element_text(size = 8.5, color = "#222222", hjust = 1),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.x = element_line(color = "#D9D9D9", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 8.5),
    plot.margin = margin(9, 14, 9, 9)
  )

for (stem in c("09_Figure_C_Pathway_DrugDirection_Bar",
               "09_Pathway_DrugDirection_Bar")) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p_direction,
         width = 7.2, height = 7.6, device = grDevices::pdf,
         family = "Helvetica", useDingbats = FALSE)
  ggsave(file.path(out_dir, paste0(stem, ".tiff")), p_direction,
         width = 7.2, height = 7.6, dpi = 600, device = ragg::agg_tiff,
         compression = "lzw")
}

# 图9AC：把图9C旋转为横向堆叠柱，并作为图9A的右侧行注释。
# 热图与柱形图共用同一套通路名称和同一行索引；正式组合图按照用户指定顺序，
# 并同步去掉红蓝计数均为0的 p53 与 WNT-β-catenin 两条通路。
integrated_pathway_order <- c(
  "HALLMARK_ADIPOGENESIS",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_NOTCH_SIGNALING",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_DNA_REPAIR"
)
integrated_corr <- sig_corr[integrated_pathway_order, , drop = FALSE]
integrated_mark <- sig_mark[integrated_pathway_order, , drop = FALSE]
direction_rows <- pathway_direction_counts[
  match(integrated_pathway_order, pathway_direction_counts$Pathway),
]
direction_matrix <- as.matrix(direction_rows[, c("Sensitive", "Resistant")])
rownames(direction_matrix) <- direction_rows$Pathway
max_total <- max(rowSums(direction_matrix), na.rm = TRUE)

direction_annotation <- rowAnnotation(
  # 横向堆叠柱放在左侧，并保持完整矩形边框。
  `Significant associations` = anno_barplot(
    direction_matrix,
    which = "row",
    beside = FALSE,
    # 为整个横向柱形统计区增加完整矩形边框，与底部靶点柱形图保持一致。
    border = TRUE,
    bar_width = 0.68,
    gp = gpar(fill = c("#2B6CB0", "#C5303E"), col = "white", lwd = 0.5),
    ylim = c(0, max_total + 0.8),
    axis = TRUE,
    axis_param = list(
      side = "bottom",
      at = seq(0, max_total, by = 2),
      labels = seq(0, max_total, by = 2),
      gp = gpar(fontsize = 7)
    ),
    width = unit(49, "mm")
  ),
  # 通路名放在柱形图右侧并左对齐，使文字紧贴柱形框。
  Pathway = anno_text(
    format_pathway(rownames(integrated_corr)),
    which = "row",
    just = "left",
    location = unit(0, "npc"),
    gp = gpar(fontsize = 7.2),
    width = unit(44, "mm")
  ),
  gap = unit(1, "mm"),
  show_annotation_name = FALSE
)

direction_legend <- Legend(
  title = "Drug association",
  labels = c("Sensitive", "Resistant"),
  legend_gp = gpar(fill = c("#2B6CB0", "#C5303E"), col = NA),
  nrow = 1,
  title_gp = gpar(fontsize = 8, fontface = "bold"),
  labels_gp = gpar(fontsize = 7.5)
)

ht_integrated <- make_heatmap(
  integrated_corr, integrated_mark, sig_target_vec,
  paste0("GDSC Liver Cancer: Pathway-Drug LN(IC50) Correlation (n=",
         length(sig_order), ")"),
  body_width_mm = 140,
  body_height_mm = 112,
  col_font = 5.8,
  right_annotation = direction_annotation,
  show_row_names = FALSE
)

# 在每段堆叠柱中心标注对应的药物数量；白色数字只在计数大于0时绘制。
draw_integrated_9ac <- function() {
  draw(
    ht_integrated,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    annotation_legend_list = list(sig_legend, direction_legend)
  )
  decorate_annotation("Significant associations", {
    n_pathway <- nrow(direction_matrix)
    for (i in seq_len(n_pathway)) {
      y_pos <- unit(n_pathway - i + 1, "native")
      sensitive_n <- direction_matrix[i, "Sensitive"]
      resistant_n <- direction_matrix[i, "Resistant"]
      if (sensitive_n > 0) {
        grid.text(
          sensitive_n,
          x = unit(sensitive_n / 2, "native"), y = y_pos,
          gp = gpar(col = "white", fontsize = 6.5, fontface = "bold")
        )
      }
      if (resistant_n > 0) {
        grid.text(
          resistant_n,
          x = unit(sensitive_n + resistant_n / 2, "native"), y = y_pos,
          gp = gpar(col = "white", fontsize = 6.5, fontface = "bold")
        )
      }
    }
  })
}

pdf(
  file.path(out_dir, "09_Figure_AC_DrugTarget_Heatmap_StackedBar.pdf"),
  width = 13.3, height = 8.5, family = "Helvetica", useDingbats = FALSE
)
draw_integrated_9ac()
dev.off()

ragg::agg_tiff(
  file.path(out_dir, "09_Figure_AC_DrugTarget_Heatmap_StackedBar.tiff"),
  width = 13.3, height = 8.5, units = "in", res = 600, compression = "lzw"
)
draw_integrated_9ac()
dev.off()

# 对齐说明：热图、通路名称和横向柱使用同一个 ComplexHeatmap 行索引，
# 因此无需跨面板匹配；两条零计数通路已从热图和柱形统计中同步删除。
jsonlite::write_json(
  list(
    status = "intrinsic_alignment",
    method = "ComplexHeatmap row annotation",
    description = paste(
      "The heatmap, shared pathway labels, and horizontal stacked bars use",
      "the same row index and are rendered in one ComplexHeatmap object."
    ),
    pathway_rows = nrow(direction_matrix),
    zero_count_rows = "removed synchronously from the heatmap and bar annotation"
  ),
  file.path(out_dir, "09_Figure_AC_alignment_note.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

cat("矩阵药物总数：", ncol(corr_all), "\n")
cat("有效可分析药物：", length(valid_drugs), "\n")
cat("至少一条显著关联的药物：", length(sig_drugs), "\n")
cat("全药物分页数：", length(drug_pages), "\n")
