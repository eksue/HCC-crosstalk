# =============================================================================
# TCGA-LIHC：全部90个文献基因的差异分析及多Hallmark通路桑基热图
# =============================================================================
# 核心分析链：
#   1. 对全部90个文献基因进行Tumor-Normal差异分析；
#   2. BH-FDR在完整90基因检验家族内校正；
#   3. 在全部50条Hallmark通路中统计每个基因的通路归属数；
#   4. 仅保留FDR < 0.05、|log2FC| >= 1且归属于至少2条Hallmark通路的基因；
#   5. 左侧桑基连线和右侧表达热图严格使用同一筛选基因集合。
#
# 统计边界：
#   - 输入为TPM，因此在log2(TPM + 1)上使用limma；
#   - 对同一患者的Tumor/Normal样本使用duplicateCorrelation进行患者阻断；
#   - 行Z-score仅反映同一基因在样本之间的相对表达，不能比较基因间绝对表达；
#   - “至少2条通路”按全部50条Hallmark基因集计算，而不是只按预选9条计算。
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(limma)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ragg)
})

# ------------------------------ 1. 路径与输入 -------------------------------
# 使用工作区ASCII联接路径，避免Windows R图形设备处理中文深层路径时失败。
project_dir <- "D:/codexworkplace/P02_HCC_link"
gene_file <- file.path(project_dir, "data", "geneBrowser90.txt")
hallmark_file <- file.path(project_dir, "data", "hallmark_msigdbr_25.1.1.rds")
tcga_file <- "D:/TCGA_20220305/TCGA/mRNA_exp_TPM_only_TCGA/TCGA-LIHC.gene_expression_TPM.tsv"

analysis_dir <- file.path(project_dir, "output", "2.9_selected9_90gene_DEG")
table_dir <- file.path(analysis_dir, "tables")
plot_dir <- file.path(analysis_dir, "plots")
qa_dir <- file.path(analysis_dir, "qa", "all90_multihallmark")
ascii_temp_dir <- "D:/codexworkplace/tmp_all90_multihallmark_heatmap"

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ascii_temp_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(gene_file, hallmark_file, tcga_file)
if (any(!file.exists(required_files))) {
  stop("缺少必要输入文件：", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

clean_symbol <- function(x) {
  x <- gsub("\u00A0", " ", as.character(x), fixed = TRUE)
  toupper(trimws(x))
}

# 生成适合图中显示的Hallmark通路名称；特殊缩写进行显式修正。
display_pathway <- function(pathway) {
  label <- pathway %>%
    str_remove("^HALLMARK_") %>%
    str_replace_all("_", " ") %>%
    str_to_lower() %>%
    str_to_title()

  replacements <- c(
    "Tnfa Signaling Via Nfkb" = "TNF-alpha/NF-kB",
    "Tgf Beta Signaling" = "TGF-beta signaling",
    "Wnt Beta Catenin Signaling" = "WNT-beta-catenin",
    "Pi3k Akt Mtor Signaling" = "PI3K-AKT-mTOR",
    "Mtorc1 Signaling" = "mTORC1 signaling",
    "E2f Targets" = "E2F targets",
    "G2m Checkpoint" = "G2M checkpoint",
    "P53 Pathway" = "p53 pathway",
    "Uv Response Up" = "UV response up",
    "Uv Response Dn" = "UV response down",
    "Il2 Stat5 Signaling" = "IL2-STAT5 signaling",
    "Il6 Jak Stat3 Signaling" = "IL6-JAK-STAT3 signaling"
  )
  matched <- match(label, names(replacements))
  label[!is.na(matched)] <- unname(replacements[matched[!is.na(matched)]])
  label
}

# ------------------------ 2. 90基因与50条Hallmark ---------------------------
gene_lines <- readLines(gene_file, encoding = "UTF-8", warn = FALSE)
gene_90_original <- unique(clean_symbol(gene_lines[-1]))
gene_90_original <- gene_90_original[nzchar(gene_90_original)]
if (length(gene_90_original) != 90L) {
  stop("文献基因文件去重后应为90个基因，实际为", length(gene_90_original), "个。")
}

# 文献常用蛋白/异构体名称显式映射到HGNC标准基因符号，
# 以便与TCGA表达矩阵和MSigDB Hallmark基因集一致。
symbol_alias_map <- c(PKM2 = "PKM", ADAR1 = "ADAR")
gene_90 <- gene_90_original
alias_hit <- match(gene_90, names(symbol_alias_map))
gene_90[!is.na(alias_hit)] <- unname(symbol_alias_map[alias_hit[!is.na(alias_hit)]])
gene_90 <- unique(gene_90)
if (length(gene_90) != 90L) {
  stop("别名标准化后90基因发生重复，实际独立标准符号为", length(gene_90), "个。")
}

alias_audit <- data.frame(
  OriginalSymbol = gene_90_original,
  StandardSymbol = ifelse(
    gene_90_original %in% names(symbol_alias_map),
    unname(symbol_alias_map[gene_90_original]),
    gene_90_original
  ),
  WasMapped = gene_90_original %in% names(symbol_alias_map),
  stringsAsFactors = FALSE
)
write.csv(
  alias_audit,
  file.path(table_dir, "07_All90_gene_symbol_alias_audit.csv"),
  row.names = FALSE
)

hallmark_tbl <- readRDS(hallmark_file)
if (!all(c("gs_name", "gene_symbol") %in% colnames(hallmark_tbl))) {
  stop("Hallmark RDS缺少gs_name或gene_symbol列。")
}

all_hallmark_pathways <- sort(unique(as.character(hallmark_tbl$gs_name)))
if (length(all_hallmark_pathways) != 50L) {
  stop("固定Hallmark版本应包含50条通路，实际为", length(all_hallmark_pathways), "条。")
}

membership_all <- hallmark_tbl %>%
  transmute(
    Pathway = as.character(gs_name),
    PathwayLabel = display_pathway(as.character(gs_name)),
    Gene = clean_symbol(gene_symbol)
  ) %>%
  filter(Gene %in% gene_90) %>%
  distinct(Pathway, PathwayLabel, Gene) %>%
  arrange(Pathway, Gene)

gene_membership_summary <- membership_all %>%
  group_by(Gene) %>%
  summarise(
    HallmarkPathwayCount = n_distinct(Pathway),
    HallmarkPathways = paste(PathwayLabel, collapse = "; "),
    .groups = "drop"
  )

# 没有进入任何Hallmark基因集的90基因也保留在差异分析中，其通路数记为0。
gene_membership_summary <- tibble(Gene = gene_90) %>%
  left_join(gene_membership_summary, by = "Gene") %>%
  mutate(
    HallmarkPathwayCount = replace_na(HallmarkPathwayCount, 0L),
    HallmarkPathways = replace_na(HallmarkPathways, "")
  )

write.csv(
  membership_all,
  file.path(table_dir, "08_All50_Hallmark_90gene_membership.csv"),
  row.names = FALSE
)
write.csv(
  gene_membership_summary,
  file.path(table_dir, "09_All90_Hallmark_membership_summary.csv"),
  row.names = FALSE
)

# ---------------------------- 3. TCGA表达矩阵 -------------------------------
expr_dt <- data.table::fread(
  tcga_file,
  data.table = TRUE,
  check.names = FALSE,
  showProgress = TRUE
)
if (!"ID" %in% colnames(expr_dt)) stop("TCGA表达矩阵缺少ID列。")

sample_columns <- setdiff(colnames(expr_dt), "ID")
sample_hyphen <- gsub("\\.", "-", sample_columns)
sample_manifest <- data.frame(
  Sample = sample_columns,
  Patient = substr(sample_hyphen, 1, 12),
  SampleTypeCode = substr(sample_hyphen, 14, 15),
  Group = ifelse(
    substr(sample_hyphen, 14, 15) == "01", "Tumor",
    ifelse(substr(sample_hyphen, 14, 15) == "11", "Normal", NA_character_)
  ),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(Group)) %>%
  arrange(Patient, Group, Sample) %>%
  distinct(Patient, Group, .keep_all = TRUE)

sample_manifest$Group <- factor(sample_manifest$Group, levels = c("Normal", "Tumor"))
if (sum(sample_manifest$Group == "Tumor") != 371L ||
    sum(sample_manifest$Group == "Normal") != 50L) {
  stop("TCGA-LIHC样本数不符合预期：Tumor应为371，Normal应为50。")
}

expr_dt[, ID := clean_symbol(ID)]
expr_dt <- expr_dt[ID %in% gene_90]
expr_dt <- expr_dt[, lapply(.SD, mean, na.rm = TRUE), by = ID, .SDcols = sample_manifest$Sample]

missing_genes <- setdiff(gene_90, expr_dt$ID)
if (length(missing_genes) > 0L) {
  stop("TCGA表达矩阵缺少90基因中的：", paste(missing_genes, collapse = ", "))
}

expr_tpm <- as.matrix(expr_dt[, -1, with = FALSE])
storage.mode(expr_tpm) <- "double"
rownames(expr_tpm) <- expr_dt$ID
colnames(expr_tpm) <- sample_manifest$Sample
expr_tpm <- expr_tpm[gene_90, sample_manifest$Sample, drop = FALSE]
expr_log <- log2(expr_tpm + 1)

# ----------------------- 4. 全部90基因的limma差异分析 -----------------------
design <- model.matrix(~ Group, data = sample_manifest)
cor_fit <- limma::duplicateCorrelation(
  expr_log,
  design = design,
  block = sample_manifest$Patient
)

fit <- limma::lmFit(
  expr_log,
  design = design,
  block = sample_manifest$Patient,
  correlation = cor_fit$consensus.correlation
)
fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)

deg_all90 <- limma::topTable(
  fit,
  coef = "GroupTumor",
  number = Inf,
  sort.by = "none",
  adjust.method = "BH"
) %>%
  rownames_to_column("Gene") %>%
  transmute(
    Gene,
    log2FC = logFC,
    AverageLog2TPMplus1 = AveExpr,
    t = t,
    PValue = P.Value,
    FDR = adj.P.Val,
    B = B,
    MeanNormal = rowMeans(
      expr_log[Gene, sample_manifest$Sample[sample_manifest$Group == "Normal"], drop = FALSE]
    ),
    MeanTumor = rowMeans(
      expr_log[Gene, sample_manifest$Sample[sample_manifest$Group == "Tumor"], drop = FALSE]
    )
  ) %>%
  left_join(gene_membership_summary, by = "Gene") %>%
  mutate(
    DEStatus = case_when(
      FDR < 0.05 & log2FC >= 1 ~ "Higher in tumor",
      FDR < 0.05 & log2FC <= -1 ~ "Lower in tumor",
      TRUE ~ "Not significant"
    ),
    MeetsDEThreshold = FDR < 0.05 & abs(log2FC) >= 1,
    MeetsMultiHallmarkThreshold = HallmarkPathwayCount >= 2,
    SelectedForFigure = MeetsDEThreshold & MeetsMultiHallmarkThreshold
  ) %>%
  arrange(desc(abs(log2FC)), FDR, Gene)

write.csv(
  deg_all90,
  file.path(table_dir, "10_All90_limma_Hallmark_statistics.csv"),
  row.names = FALSE
)

selected_table <- deg_all90 %>%
  filter(SelectedForFigure) %>%
  arrange(desc(HallmarkPathwayCount), desc(abs(log2FC)), Gene)

if (nrow(selected_table) < 2L) {
  stop("按预设规则筛得基因不足2个，不能生成有意义的多通路热图。")
}

selected_genes <- selected_table$Gene
membership_selected <- membership_all %>%
  filter(Gene %in% selected_genes) %>%
  distinct(Pathway, PathwayLabel, Gene)

# 完整性断言：图中每个基因必须在全部50条Hallmark中至少归属于2条通路。
membership_check <- membership_selected %>%
  count(Gene, name = "ObservedPathwayCount")
if (!setequal(membership_check$Gene, selected_genes) ||
    any(membership_check$ObservedPathwayCount < 2L)) {
  stop("筛选后基因的Hallmark通路归属数完整性检查失败。")
}

write.csv(
  selected_table,
  file.path(table_dir, "11_All90_DEG_multihallmark_selected_genes.csv"),
  row.names = FALSE
)

# ------------------------ 5. 热图矩阵与固定排序 -----------------------------
expr_selected <- expr_log[selected_genes, , drop = FALSE]
expr_z <- t(scale(t(expr_selected)))
expr_z[!is.finite(expr_z)] <- 0

order_within_group <- function(group_name) {
  group_samples <- sample_manifest$Sample[sample_manifest$Group == group_name]
  if (length(group_samples) <= 1L) return(group_samples)
  group_samples[hclust(dist(t(expr_z[, group_samples, drop = FALSE])), method = "complete")$order]
}

ordered_samples <- c(order_within_group("Normal"), order_within_group("Tumor"))
expr_z <- expr_z[, ordered_samples, drop = FALSE]

# 行顺序兼顾多通路共享程度与表达模式：先按归属通路数分层，再在层内聚类。
gene_count <- setNames(selected_table$HallmarkPathwayCount, selected_table$Gene)
count_levels <- sort(unique(gene_count), decreasing = TRUE)
cluster_genes <- function(count_value) {
  genes <- names(gene_count)[gene_count == count_value]
  if (length(genes) <= 1L) return(genes)
  genes[hclust(dist(expr_z[genes, , drop = FALSE]), method = "complete")$order]
}
gene_order <- unlist(lapply(count_levels, cluster_genes), use.names = FALSE)
expr_z <- expr_z[gene_order, , drop = FALSE]

ordered_group <- factor(
  as.character(sample_manifest$Group[match(ordered_samples, sample_manifest$Sample)]),
  levels = c("Normal", "Tumor")
)

write.csv(
  data.frame(Gene = gene_order, expr_selected[gene_order, ordered_samples, drop = FALSE], check.names = FALSE),
  file.path(table_dir, "12_All90_DEG_multihallmark_log2TPMplus1_matrix.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(Gene = gene_order, expr_z, check.names = FALSE),
  file.path(table_dir, "13_All90_DEG_multihallmark_row_Zscore_matrix.csv"),
  row.names = FALSE
)

# 通路按其靶基因在热图中的中位行位置排列，减少不必要的交叉。
pathway_layout <- membership_selected %>%
  mutate(GeneRow = match(Gene, gene_order)) %>%
  group_by(Pathway, PathwayLabel) %>%
  summarise(
    MedianGeneRow = median(GeneRow),
    GeneCount = n_distinct(Gene),
    .groups = "drop"
  ) %>%
  arrange(MedianGeneRow, desc(GeneCount), PathwayLabel)

pathway_order <- pathway_layout$Pathway
pathway_labels <- setNames(pathway_layout$PathwayLabel, pathway_layout$Pathway)
pathway_colors <- setNames(
  grDevices::hcl.colors(length(pathway_order), palette = "Dark 3"),
  pathway_order
)

sankey_links <- membership_selected %>%
  mutate(
    GeneRow = match(Gene, gene_order),
    PathwayOrder = match(Pathway, pathway_order)
  ) %>%
  arrange(PathwayOrder, GeneRow) %>%
  select(Pathway, PathwayLabel, Gene, GeneRow, PathwayOrder)

write.csv(
  sankey_links,
  file.path(table_dir, "14_All90_DEG_multihallmark_sankey_links.csv"),
  row.names = FALSE
)

row_order_audit <- data.frame(
  RowOrder = seq_along(gene_order),
  Gene = gene_order,
  HallmarkPathwayCount = unname(gene_count[gene_order]),
  log2FC = deg_all90$log2FC[match(gene_order, deg_all90$Gene)],
  FDR = deg_all90$FDR[match(gene_order, deg_all90$Gene)],
  stringsAsFactors = FALSE
)
write.csv(
  row_order_audit,
  file.path(table_dir, "15_All90_DEG_multihallmark_heatmap_row_order.csv"),
  row.names = FALSE
)

# ---------------------------- 6. 桑基式行注释 -------------------------------
sankey_fun <- function(index, k = 1, n = 1) {
  genes_here <- gene_order[index]
  row_n <- length(genes_here)
  path_n <- length(pathway_order)
  gene_y <- setNames(1 - (seq_len(row_n) - 0.5) / row_n, genes_here)
  pathway_y <- setNames(1 - (seq_len(path_n) - 0.5) / path_n, pathway_order)

  # 先绘制全部多对多连线；较低透明度避免大量交叉线遮挡节点文字。
  for (pathway_name in pathway_order) {
    target_genes <- sankey_links$Gene[sankey_links$Pathway == pathway_name]
    target_genes <- target_genes[target_genes %in% genes_here]
    target_genes <- target_genes[order(gene_y[target_genes], decreasing = TRUE)]

    if (length(target_genes) == 0L) next
    start_spread <- min(0.018, 0.32 / max(path_n, 1L))
    start_y <- pathway_y[[pathway_name]] +
      seq(-start_spread, start_spread, length.out = length(target_genes))

    for (i in seq_along(target_genes)) {
      gene_name <- target_genes[[i]]
      grid.bezier(
        x = unit(c(0.63, 0.75, 0.89, 0.995), "npc"),
        y = unit(c(start_y[[i]], start_y[[i]], gene_y[[gene_name]], gene_y[[gene_name]]), "npc"),
        gp = gpar(
          col = grDevices::adjustcolor(pathway_colors[[pathway_name]], alpha.f = 0.32),
          lwd = 0.62,
          lineend = "round"
        )
      )
    }
  }

  node_height <- min(0.020, 0.62 / max(path_n, 1L))
  for (pathway_name in pathway_order) {
    grid.roundrect(
      x = unit(0.61, "npc"),
      y = unit(pathway_y[[pathway_name]], "npc"),
      width = unit(0.017, "npc"),
      height = unit(node_height, "npc"),
      r = unit(0.6, "mm"),
      gp = gpar(fill = pathway_colors[[pathway_name]], col = NA)
    )
    grid.text(
      pathway_labels[[pathway_name]],
      x = unit(0.585, "npc"),
      y = unit(pathway_y[[pathway_name]], "npc"),
      just = "right",
      gp = gpar(fontsize = 5.2, col = "#252525")
    )
  }
}

sankey_annotation <- AnnotationFunction(
  fun = sankey_fun,
  which = "row",
  width = unit(76, "mm")
)

gene_annotation <- anno_text(
  gene_order,
  which = "row",
  just = "right",
  location = unit(0.98, "npc"),
  gp = gpar(fontsize = 6.2, col = "#222222"),
  width = max_text_width(gene_order, gp = gpar(fontsize = 6.2)) + unit(2, "mm")
)

left_annotation <- rowAnnotation(
  `Hallmark pathway` = sankey_annotation,
  Gene = gene_annotation,
  show_annotation_name = FALSE,
  gap = unit(1.2, "mm")
)

# ------------------------------ 7. 热图主体 ---------------------------------
group_colors <- c(Normal = "#67B7C5", Tumor = "#D97066")
status_colors <- c(
  "Higher in tumor" = "#C43C4A",
  "Lower in tumor" = "#2F6FA3"
)

deg_status <- deg_all90$DEStatus[match(gene_order, deg_all90$Gene)]
names(deg_status) <- gene_order

top_annotation <- HeatmapAnnotation(
  Group = ordered_group,
  col = list(Group = group_colors),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  annotation_height = unit(3, "mm"),
  simple_anno_size = unit(3, "mm")
)

right_annotation <- rowAnnotation(
  DE = factor(deg_status, levels = names(status_colors)),
  col = list(DE = status_colors),
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    DE = list(
      title = "Differential expression",
      title_gp = gpar(fontsize = 7, fontface = "bold"),
      labels_gp = gpar(fontsize = 6.5)
    )
  ),
  width = unit(3, "mm"),
  simple_anno_size = unit(3, "mm")
)

heatmap_colors <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#2B6CB0", "#F7F7F7", "#C43C4A")
)

expression_heatmap <- Heatmap(
  expr_z,
  name = "Row Z-score",
  col = heatmap_colors,
  top_annotation = top_annotation,
  column_split = ordered_group,
  cluster_columns = FALSE,
  cluster_column_slices = FALSE,
  cluster_rows = FALSE,
  show_column_names = FALSE,
  show_row_names = FALSE,
  column_title = c("Normal (n = 50)", "Tumor (n = 371)"),
  column_title_gp = gpar(fontsize = 7.5, fontface = "bold"),
  column_title_rot = 0,
  border = TRUE,
  rect_gp = gpar(col = NA),
  use_raster = TRUE,
  raster_quality = 2,
  heatmap_legend_param = list(
    title = "Row Z-score",
    title_gp = gpar(fontsize = 7, fontface = "bold"),
    labels_gp = gpar(fontsize = 6.5),
    at = c(-2, 0, 2)
  )
)

combined_heatmap <- left_annotation + expression_heatmap + right_annotation

# ------------------------------- 8. 导出 ------------------------------------
final_stem <- file.path(plot_dir, "03_All90_DEG_multihallmark_sankey_TCGA_heatmap")
final_pdf <- paste0(final_stem, ".pdf")
final_tiff <- paste0(final_stem, ".tiff")
temp_pdf <- file.path(ascii_temp_dir, "all90_multihallmark_sankey_heatmap.pdf")
temp_tiff <- file.path(ascii_temp_dir, "all90_multihallmark_sankey_heatmap.tiff")
temp_preview <- file.path(ascii_temp_dir, "all90_multihallmark_sankey_heatmap_preview.png")

# 高度同时受通路标签数和基因行数约束，保证5 pt以上文字在最终尺寸可读。
height_mm <- max(125, min(235, 32 + 4.3 * max(nrow(pathway_layout), length(gene_order))))
width_mm <- 220
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

draw_heatmap <- function() {
  draw(
    combined_heatmap,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    merge_legends = FALSE,
    padding = unit(c(4, 4, 4, 4), "mm")
  )
}

grDevices::cairo_pdf(
  filename = temp_pdf,
  width = width_in,
  height = height_in,
  family = "Helvetica"
)
draw_heatmap()
dev.off()

ragg::agg_tiff(
  temp_tiff,
  width = width_in,
  height = height_in,
  units = "in",
  res = 600,
  compression = "lzw"
)
draw_heatmap()
dev.off()

ragg::agg_png(
  temp_preview,
  width = width_in,
  height = height_in,
  units = "in",
  res = 300
)
draw_heatmap()
dev.off()

if (!file.copy(temp_pdf, final_pdf, overwrite = TRUE)) stop("复制PDF到正式目录失败。")
if (!file.copy(temp_tiff, final_tiff, overwrite = TRUE)) stop("复制TIFF到正式目录失败。")

# ----------------------------- 9. 图注与QA ----------------------------------
figure_legend <- paste0(
  "Tumor-normal expression patterns of literature-derived genes shared by multiple ",
  "Hallmark pathways. Differential expression was evaluated for all 90 literature-mined ",
  "genes in TCGA-LIHC using limma on log2(TPM + 1) values with patient blocking. Genes ",
  "were retained when they showed BH-FDR < 0.05, absolute log2 fold change >= 1 and ",
  "membership in at least two of the 50 Hallmark pathways. The left Sankey-style ",
  "annotation shows all retained Hallmark pathway-gene memberships, whereas the heatmap ",
  "shows row-standardized expression across 50 normal and 371 tumor samples. The right ",
  "annotation indicates the direction of differential expression."
)
writeLines(
  figure_legend,
  file.path(analysis_dir, "Figure2C_All90_multihallmark_heatmap_legend.txt"),
  useBytes = TRUE
)

qa_notes <- c(
  "All-90-gene multi-Hallmark Sankey heatmap QA",
  "============================================",
  "Analysis universe: all 90 literature-derived genes.",
  paste0("Hallmark collection size: ", length(all_hallmark_pathways), " pathways."),
  "DE threshold: BH-FDR < 0.05 and absolute log2FC >= 1.",
  "Pathway-sharing threshold: membership in at least 2 of all 50 Hallmark pathways.",
  paste0("Genes passing DE threshold: ", sum(deg_all90$MeetsDEThreshold), "."),
  paste0("Genes passing both DE and pathway-sharing thresholds: ", length(gene_order), "."),
  paste0("Hallmark pathways represented in Sankey links: ", nrow(pathway_layout), "."),
  paste0("Pathway-gene links retained: ", nrow(sankey_links), "."),
  paste0("Higher/lower in tumor among displayed genes: ",
         sum(deg_status == "Higher in tumor"), "/",
         sum(deg_status == "Lower in tumor"), "."),
  paste0("Patient-block duplicate correlation: ", sprintf("%.4f", cor_fit$consensus.correlation), "."),
  "Column ordering: Normal and Tumor were separated, then hierarchically clustered within group.",
  "Row ordering: descending Hallmark membership count, then expression-profile clustering within each count stratum.",
  "Heatmap values: per-gene row Z-scores from log2(TPM + 1).",
  paste0("Export dimensions: ", width_mm, " x ", sprintf("%.1f", height_mm), " mm."),
  "Formal outputs: PDF and 600-dpi TIFF; PNG is R-generated QA preview only."
)
writeLines(
  qa_notes,
  file.path(qa_dir, "ALL90_MULTIHALLMARK_QA_NOTES.txt"),
  useBytes = TRUE
)

message("全部90基因多Hallmark桑基热图完成：", final_pdf)
message("展示基因/通路/连线：", length(gene_order), "/", nrow(pathway_layout), "/", nrow(sankey_links))
